# Benchmark SigmaTau deviation kernels and write input + JSON timing results to bench/results/.

using SigmaTau
using Random
using Printf

function parse_args(args)
    opts = Dict{String,String}()
    pos = String[]
    i = 1
    while i <= length(args)
        arg = args[i]
        if arg in ("--input", "--tau0", "--tag")
            i < length(args) || error("$arg needs a value")
            opts[arg[3:end]] = args[i + 1]
            i += 2
        elseif startswith(arg, "--")
            error("unknown option $arg")
        else
            push!(pos, arg)
            i += 1
        end
    end
    return opts, pos
end

function read_last_column(path)
    x = Float64[]
    for line in eachline(path)
        s = strip(line)
        (isempty(s) || startswith(s, '#') || startswith(s, '%')) && continue
        push!(x, parse(Float64, last(split(s))))
    end
    return x
end

const OPTS, POS = parse_args(ARGS)
const FROM_FILE = haskey(OPTS, "input")
const OUT = joinpath(@__DIR__, "results")
mkpath(OUT)

if FROM_FILE
    x = read_last_column(OPTS["input"])
    tau0 = parse(Float64, get(OPTS, "tau0", "1.0"))
    key = get(OPTS, "tag", "measured")
    M_MAX = length(POS) >= 1 ? parse(Int, POS[1]) : 512
    source = "file"
else
    N0 = length(POS) >= 1 ? parse(Int, POS[1]) : 25_000
    M_MAX = length(POS) >= 2 ? parse(Int, POS[2]) : 512
    tau0 = parse(Float64, get(OPTS, "tau0", "1.0"))
    x = randn(Xoshiro(20260601), N0) .* 1e-9 # white PM [s]
    key = string(N0)
    source = "synthetic white PM, seed 20260601"
end
const N = length(x)

m_values = [2^k for k in 0:floor(Int, log2(M_MAX))]
open(joinpath(OUT, "input_$key.txt"), "w") do io
    for v in x
        @printf(io, "%.17e\n", v)
    end
end
pd = PhaseData(x, tau0)

kernels = (
    (:adev, adev), (:mdev, mdev), (:hdev, hdev), (:tdev, tdev),
    (:totdev, totdev), (:mtotdev, mtotdev), (:htotdev, htotdev),
)
call_raw(f, data, m) = f in (totdev, mtotdev, htotdev) ? f(data, m; ci=false, correct_bias=false) : f(data, m; ci=false)

function best_of(g, reps)
    best = Inf
    for _ in 1:reps
        t = @elapsed g()
        best = min(best, t)
    end
    return best
end

cpu = Sys.cpu_info()[1].model
println("SigmaTau $(pkgversion(SigmaTau)), Julia $VERSION, $(Threads.nthreads()) threads, ",
        "$cpu ($(Sys.CPU_THREADS) logical CPUs)")
println("$source, N = $N, τ₀ = $tau0 s, m ≤ $M_MAX")
results = Dict{String,Float64}()
defaults = Dict{String,Float64}()
reps_used = Dict{String,Int}()
for (name, f) in kernels
    call_raw(f, pd, m_values) # warm up
    reps = FROM_FILE ? 1 : (name in (:mtotdev, :htotdev) ? 3 : 20)
    t = best_of(() -> call_raw(f, pd, m_values), reps)
    results[string(name)] = t
    reps_used[string(name)] = reps
    f(pd, m_values) # warm up default path
    d = @elapsed f(pd, m_values) # default call: ci=true, bias-corrected totals
    defaults[string(name)] = d
    @printf("  %-8s kernel %10.3f ms (min of %2d)   default call %10.3f ms\n",
            name, 1e3 * t, reps, 1e3 * d)
end

function write_seconds(io, label, times, is_last)
    println(io, "  \"$label\": {")
    for (i, (k, _)) in enumerate(kernels)
        @printf(io, "    \"%s\": %.6e%s\n", k, times[string(k)], i < length(kernels) ? "," : "")
    end
    println(io, is_last ? "  }" : "  },")
end

open(joinpath(OUT, "sigmatau_$key.json"), "w") do io
    println(io, "{")
    println(io, "  \"library\": \"SigmaTau.jl $(pkgversion(SigmaTau))\",")
    println(io, "  \"julia\": \"$VERSION\", \"threads\": $(Threads.nthreads()),")
    println(io, "  \"cpu\": \"$cpu\", \"logical_cpus\": $(Sys.CPU_THREADS),")
    println(io, "  \"source\": \"$source\",")
    println(io, "  \"N\": $N, \"tau0\": $tau0, \"m_values\": $(m_values),")
    println(io, "  \"reps\": {", join(["\"$k\": $(reps_used[string(k)])" for (k, _) in kernels], ", "), "},")
    write_seconds(io, "seconds", results, false)
    write_seconds(io, "seconds_default_call", defaults, true)
    println(io, "}")
end
println("wrote ", joinpath(OUT, "sigmatau_$key.json"))
