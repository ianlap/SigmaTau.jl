# Regenerate AllanDeviations.jl reference CSV for the validation cross-check suite.

using AllanDeviations, Printf

const FIX = normpath(joinpath(@__DIR__, "..", "..", "test", "fixtures", "validation"))
const OUT = isempty(ARGS) ? joinpath(FIX, "allandeviations") : ARGS[1]
const ESTIMATORS = (
    ("adev",   (x, t) -> allandev(x, 1.0; taus=t, overlapping=false)),
    ("oadev",  (x, t) -> allandev(x, 1.0; taus=t)),
    ("mdev",   (x, t) -> mallandev(x, 1.0; taus=t)),
    ("tdev",   (x, t) -> timedev(x, 1.0; taus=t)),
    ("hdev",   (x, t) -> hadamarddev(x, 1.0; taus=t, overlapping=false)),
    ("ohdev",  (x, t) -> hadamarddev(x, 1.0; taus=t)),
    ("totdev", (x, t) -> totaldev(x, 1.0; taus=t)),
    ("mtie",   (x, t) -> mtie(x, 1.0; taus=t)),
)

readrec(path) = [parse(Float64, line) for line in eachline(path) if !isempty(strip(line)) && !startswith(line, '#')]

mkpath(OUT)
open(joinpath(OUT, "devs.csv"), "w") do io
    println(io, "dataset,estimator,m,tau,n,dev")
    for alpha in (2, 1, 0, -1, -2, -3, -4)
        name = alpha > 0 ? "alpha_p$alpha" : alpha == 0 ? "alpha_0" : "alpha_m$(-alpha)"
        x = readrec(joinpath(FIX, "noise", name * ".txt"))
        taus = [2.0^k for k in 0:floor(Int, log2(length(x) ÷ 4))]
        for (est, fn) in ESTIMATORS
            res = fn(x, taus)
            for (t, n, d) in zip(res.tau, res.count, res.deviation)
                @printf(io, "alpha_%+d,%s,%d,%.17e,%d,%.17e\n", alpha, est, round(Int, t), t, n, d)
            end
        end
    end
end
open(joinpath(OUT, "VERSION"), "w") do io
    println(io, "AllanDeviations ", pkgversion(AllanDeviations))
end
