# Command-line interface for SigmaTau (type-stable for `juliac --trim=safe`).
module SigmaTauCLI

# 1.12 trim cannot spawn tasks
VERSION < v"1.13" && Base.generating_output() && error("SigmaTauCLI needs Julia 1.13 or later")

using SigmaTau
using Printf
using Random

const SIGMATAU_VERSION = string(pkgversion(SigmaTau)) # baked at compile time
const SCHEMA_VERSION = 1

const EXIT_OK = 0
const EXIT_USAGE = 1
const EXIT_INPUT = 2
const EXIT_ANALYSIS = 3
const EXIT_OUTPUT = 4

struct CLIError <: Exception
    code::Int
    msg::String
end
usage_error(msg::String) = CLIError(EXIT_USAGE, msg)

include("options.jl")
include("record.jl")
include("output.jl")
include("commands.jl")
include("commands_model.jl")
include("commands_ensemble.jl")
include("report.jl")
include("live.jl")
include("completion.jl")

const LIBRARY_PREFIXES = (
    "read: " => "", "read_data: " => "", "read_phase: " => "", "read_frequency: " => "",
    "detect_format: " => "", "powerlaw_fit: " => "noise fit: ", "tau_values: " => "",
    "simulate_ensemble: " => "", "InstrumentSource: " => "", "acf: " => "",
    "drift_fit: " => "drift fit: ",
)
const CLI_WORDS = (
    "pass column= one of" => "pass --column with one of", "column=" => "column ",
    "pass tau0" => "pass --tau0", "fill them with fillgaps first" => "fill them with --fill-gaps",
    "pass fewer `alphas` or a longer record" => "use a longer record", "method :" => "--method ",
)

function cli_wording(msg::String)
    for (prefix, replacement) in LIBRARY_PREFIXES
        if startswith(msg, prefix)
            msg = replacement * msg[length(prefix) + 1:end]
            break
        end
    end
    for pair in CLI_WORDS
        msg = replace(msg, pair)
    end
    return msg
end

@inline function error_message(err) # inlined, no showerror (trim-safe)
    if err isa CompositeException && !isempty(err.exceptions)
        err = err.exceptions[1]
        err isa TaskFailedException && (err = err.task.result)
    end
    err isa CLIError && return err.msg
    if err isa ArgumentError
        msg = err.msg
        return msg isa String ? cli_wording(msg) : "invalid argument"
    end
    err isa DomainError && return "domain error in the analysis"
    err isa BoundsError && return "index out of range in the analysis"
    return "failed (" * string(nameof(typeof(err))) * ")"
end

function system_message(err::SystemError)
    prefix = err.prefix
    return (prefix isa String ? prefix : "a system call") * ": " * Libc.strerror(err.errnum)
end

function write_file(path::String, bytes::Vector{UInt8}) # plain open/close avoids closure boxing
    io = open(path, "w")
    try
        write(io, bytes)
    finally
        close(io)
    end
end

function report_error(out::IO, err::IO, opts::Options, code::Int, msg::String)
    print(err, "sigmatau: ", msg, '\n')
    if opts.format == "json"
        buf = IOBuffer()
        write_error_json(buf, opts, code, msg)
        write(out, take!(buf))
    end
    return code
end

"""
    sigmatau(args; out=stdout, err=stderr, tty=false) -> Int

Run one `sigmatau` command and return its exit code (0 ok, 1 usage, 2 input, 3 analysis, 4 output).
Never calls `exit`; when `tty=true` and neither `--format` nor `--out` is set, formats output as a table.
"""
function sigmatau(args::Vector{String}; out::IO=stdout, err::IO=stderr, tty::Bool=false)::Int
    if isempty(args) || args[1] in ("help", "-h", "--help")
        if length(args) >= 2 && args[2] != "completion" && !(args[2] in COMMANDS)
            print(err, "sigmatau: no help for \"", args[2], "\"; commands: ",
                  join(COMMANDS, ", "), did_you_mean(args[2], subcommands()), "\n")
            return EXIT_USAGE
        end
        help_buf = IOBuffer()
        length(args) >= 2 ? print_command_help(help_buf, args[2]) : print_help(help_buf)
        write(out, take!(help_buf))
        return EXIT_OK
    end
    cmd = args[1]
    if cmd in ("version", "--version", "-V")
        print(out, "sigmatau ", SIGMATAU_VERSION, '\n')
        return EXIT_OK
    elseif cmd == "completion"
        return run_completion(args, out, err)
    elseif !(cmd in COMMANDS)
        print(err, startswith(cmd, "-") ? "sigmatau: unknown option " : "sigmatau: unknown command ", cmd)
        startswith(cmd, "-") || print(err, did_you_mean(cmd, subcommands()))
        print(err, "\nRun 'sigmatau help' for usage.\n")
        return EXIT_USAGE
    end

    opts = Options()
    opts.command = cmd
    (cmd == "live" || cmd == "model") && (opts.format = "json") # JSON-only commands
    cmd == "holdover" && (opts.confidence = 0.95)
    cmd == "hat" && (opts.devs = [:adev])
    for arg in args
        arg == "--format=json" && (opts.format = "json") # allow usage errors in JSON
    end
    for i in 2:length(args)
        args[i] == "--format" && i < length(args) && args[i + 1] == "json" && (opts.format = "json")
    end
    try
        parse_args!(opts, args)
    catch e
        return report_error(out, err, opts, EXIT_USAGE, error_message(e))
    end
    isempty(opts.format) && (opts.format = tty && isempty(opts.out) ? "table" : "csv")
    if opts.help
        cmd_buf = IOBuffer()
        print_command_help(cmd_buf, cmd)
        write(out, take!(cmd_buf))
        return EXIT_OK
    end

    if cmd == "live"
        try
            return run_live(out, opts)
        catch e
            return report_error(out, err, opts, e isa CLIError ? e.code : EXIT_INPUT, error_message(e))
        end
    end

    buf = IOBuffer()
    t_start = time_ns()
    if cmd == "model" || cmd == "phasenoise"
        try
            cmd == "model" ? run_model(buf, opts) : run_phasenoise(buf, opts, t_start)
        catch e
            return report_error(out, err, opts, e isa CLIError ? e.code : EXIT_ANALYSIS, error_message(e))
        end
    else
        data = try
            require_value_cols(opts)
            load_record(opts)
        catch e
            return report_error(out, err, opts, e isa CLIError ? e.code : EXIT_INPUT, error_message(e))
        end
        try
            run_command(buf, err, opts, data, t_start, args)
        catch e
            return report_error(out, err, opts, e isa CLIError ? e.code : EXIT_ANALYSIS, error_message(e))
        end
    end
    bytes = take!(buf)
    if opts.format == "table" && opts.command != "report"
        tab = IOBuffer()
        write_table(tab, String(bytes))
        bytes = take!(tab)
    end
    try
        if isempty(opts.out)
            write(out, bytes)
        else
            write_file(opts.out, bytes)
            opts.quiet || print(err, "sigmatau: wrote ", opts.out, '\n')
        end
        opts.quiet || isempty(opts.note) || print(err, "sigmatau: ", opts.note, '\n')
    catch e
        e isa Base.IOError && isempty(opts.out) && return EXIT_OK # closed pipe (e.g. | head)
        return report_error(out, err, opts, EXIT_OUTPUT, "could not write the output: " *
                            (e isa SystemError ? system_message(e) : error_message(e)))
    end
    return EXIT_OK
end

struct FdOut <: IO # direct fd 1 write so broken pipe throws IOError instead of libuv stderr noise
    fd::Cint
end

function Base.unsafe_write(io::FdOut, ptr::Ptr{UInt8}, n::UInt)
    done = 0
    while done < n
        written = ccall(:write, Cssize_t, (Cint, Ptr{UInt8}, Csize_t), io.fd, ptr + done, n - done)
        if written >= 0
            done += written
            continue
        end
        errno = Libc.errno()
        errno == Libc.EINTR && continue
        if errno == Libc.EAGAIN # non-blocking pipe: wait briefly for room
            Libc.systemsleep(0.001)
            continue
        end
        throw(Base.IOError("write", -errno))
    end
    return Int(n)
end

function Base.write(io::FdOut, byte::UInt8)
    ref = Ref(byte)
    GC.@preserve ref unsafe_write(io, Base.unsafe_convert(Ptr{UInt8}, ref), UInt(1))
    return 1
end

Base.flush(::FdOut) = nothing

function (@main)(args::Vector{String})::Cint
    tty = ccall(:uv_guess_handle, Cint, (Cint,), 1) == Base.UV_TTY
    Sys.iswindows() && return Cint(sigmatau(args; out=Core.stdout, err=Core.stderr, tty=tty)) # no write(2) on Windows
    return Cint(sigmatau(args; out=FdOut(Cint(1)), err=Core.stderr, tty=tty))
end

end # module
