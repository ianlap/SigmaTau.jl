# Streaming live stability output (JSON lines) from simulator, TCP, or device path.

const LIVE_GRID_N = 1 << 17 # default grid cap when --count is unset (m up to 2^16)

simulator(opts::Options, tau0::Float64) =
    SimulatedSource(white_pm=1e-11, white_fm=2e-12, rw_fm=3e-16, tau0=tau0, rng=Xoshiro(opts.seed))

function run_live(out::IO, opts::Options)::Int
    for dev in opts.devs
        haskey(SigmaTau._STREAMING_LAG, dev) || throw(usage_error("live streams adev, mdev, hdev and mhdev, not " * String(dev)))
    end
    tau0 = isnan(opts.tau0) ? 1.0 : opts.tau0
    ms = isempty(opts.m) ? tau_values(tau_mode(opts.grid), opts.count > 0 ? max(opts.count, 4) : LIVE_GRID_N, :adev) : opts.m
    quantity = opts.hz ? :hz : opts.freq ? :frequency : :phase
    live = LiveStability(opts.devs, tau0, ms; quantity=quantity, nominal=opts.nominal)
    src = opts.input
    if src == "sim"
        quantity === :phase || throw(usage_error("the simulator reads phase; drop --freq and --hz"))
        return live_loop(out, opts, live, simulator(opts, tau0), !opts.fast)
    elseif startswith(src, "tcp://")
        Sys.iswindows() && throw(usage_error("tcp:// sources need macOS or Linux; on Windows use a serial port"))
        host, port = host_port(src)
        sock = tcp_connect(host, port)
        try
            return live_loop(out, opts, live, InstrumentSource(sock, opts.query == "\0" ? "READ?" : opts.query), false)
        finally
            close(sock)
        end
    end
    query = opts.query == "\0" ? "" : opts.query
    ispath(src) || throw(CLIError(EXIT_INPUT, "no such source: " * src))
    io = isempty(query) ? open(src, "r") : Duplex(open(src, "r"), open(src; write=true, create=false, truncate=false))
    try
        return live_loop(out, opts, live, InstrumentSource(io, query), false)
    finally
        close(io)
    end
end

function host_port(src::String)
    parts = rsplit(src[7:end], ':'; limit=2)
    port = length(parts) == 2 ? tryparse(Int, parts[2]) : nothing
    (port === nothing || !(0 < port < 65536) || isempty(parts[1])) &&
        throw(usage_error("give the source as tcp://HOST:PORT, got " * src))
    return String(parts[1]), port
end

struct Duplex <: IO # separate read/write IOStreams to avoid read-buffer echo on writes
    reader::IOStream
    writer::IOStream
end
Base.eof(d::Duplex) = eof(d.reader)
Base.readline(d::Duplex; keep::Bool=false) = readline(d.reader; keep=keep)
Base.write(d::Duplex, byte::UInt8) = write(d.writer, byte)
Base.unsafe_write(d::Duplex, ptr::Ptr{UInt8}, n::UInt) = unsafe_write(d.writer, ptr, n)
Base.flush(d::Duplex) = flush(d.writer)
function Base.close(d::Duplex)
    close(d.reader)
    close(d.writer)
end

function tcp_connect(host::String, port::Int)::Duplex # IPv4 via libc (Sockets/libuv is not trim-safe)
    fail(why::String) = CLIError(EXIT_INPUT, "could not connect to " * host * ":" * string(port) * ": " * why)
    hostent = ccall(:gethostbyname, Ptr{UInt8}, (Cstring,), host)
    hostent == C_NULL && throw(fail("unknown host"))
    addr = unsafe_load(unsafe_load(Ptr{Ptr{Ptr{UInt8}}}(hostent + 24))) # hostent.h_addr_list[0]
    addr == C_NULL && throw(fail("no IPv4 address"))
    sockaddr = zeros(UInt8, 16) # sockaddr_in, AF_INET = 2
    if Sys.isapple() || Sys.isbsd()
        sockaddr[1] = 16
        sockaddr[2] = 2
    else
        sockaddr[1] = 2
    end
    sockaddr[3] = UInt8(port >> 8)
    sockaddr[4] = UInt8(port & 0xff)
    for k in 1:4
        sockaddr[4 + k] = unsafe_load(addr, k)
    end
    fd = ccall(:socket, Cint, (Cint, Cint, Cint), 2, 1, 0) # SOCK_STREAM = 1
    fd < 0 && throw(fail("no socket"))
    if ccall(:connect, Cint, (Cint, Ptr{UInt8}, UInt32), fd, sockaddr, 16) != 0
        ccall(:close, Cint, (Cint,), fd)
        throw(fail("connection refused or unreachable"))
    end
    return Duplex(fdio(fd, true), fdio(ccall(:dup, Cint, (Cint,), fd), true))
end

function live_loop(out::IO, opts::Options, live::LiveStability, src, paced::Bool)::Int
    t_start = time_ns()
    batch = Float64[]
    while opts.count == 0 || nsamples(live) < opts.count
        if paced
            wait_s = nsamples(live) * live.tau0 - (time_ns() - t_start) / 1e9
            wait_s > 0 && Libc.systemsleep(wait_s)
        end
        reading = read_reading(src)
        isnan(reading) && break
        push!(live, reading)
        push!(batch, reading)
        if length(batch) >= opts.every && nsamples(live) != opts.count
            live_line(out, opts, live, batch, t_start, false) || return EXIT_OK
            empty!(batch)
        end
    end
    live_line(out, opts, live, batch, t_start, true)
    return EXIT_OK
end

function live_line(out::IO, opts::Options, live::LiveStability, batch::Vector{Float64},
                   t_start::UInt64, done::Bool)::Bool
    io = IOBuffer()
    json_head(io, opts, opts.input)
    json_kv(io, "quantity", String(live.quantity))
    json_kv(io, "tau0", live.tau0)
    json_kv(io, "nominal", live.nominal)
    json_kv(io, "n", nsamples(live))
    json_kv(io, "readings", batch)
    results = snapshot(live)
    json_kv(io, "tau", results[1].tau)
    json_key(io, "results")
    print(io, '[')
    for (k, result) in enumerate(results)
        k > 1 && print(io, ',')
        print(io, '{')
        json_kv(io, "deviation", String(result.deviation_type), true)
        json_kv(io, "dev", result.dev)
        json_kv(io, "neff", result.neff)
        print(io, '}')
    end
    print(io, ']')
    json_kv(io, "done", done)
    json_kv(io, "elapsed_ms", (time_ns() - t_start) / 1e6)
    print(io, "}\n")
    try
        write(out, take!(io))
        flush(out)
    catch e
        e isa Base.IOError && return false
        rethrow()
    end
    return true
end
