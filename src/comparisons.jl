# Multi-clock phase comparison records, ensemble simulation, and per-clock model fitting.

"""
Simultaneous phase readings `x` `(N, K)` [s] of `K >= 2` clocks against one reference at interval `tau0` [s].
`cc[i]` returns `PhaseData` for clock `i`; `cc[i, j]` returns difference `clock i - clock j`.
"""
struct ClockComparisons
    x::Matrix{Float64}    # phase readings (N, K) [s], NaN for missing
    tau0::Float64         # sample interval [s]
    names::Vector{String} # unique clock names
    reference::String     # reference label
    function ClockComparisons(x::AbstractMatrix{<:Real}, tau0::Real;
                              names::AbstractVector{<:AbstractString}=["clock $i" for i in 1:size(x, 2)],
                              reference::AbstractString="")
        tau0 > 0 || throw(ArgumentError("ClockComparisons: tau0 must be positive, got $tau0"))
        size(x, 2) >= 2 || throw(ArgumentError("ClockComparisons: needs two or more clocks"))
        length(names) == size(x, 2) || throw(ArgumentError("ClockComparisons: one name per clock"))
        allunique(names) || throw(ArgumentError("ClockComparisons: clock names must differ"))
        return new(Float64.(x), Float64(tau0), String.(names), String(reference))
    end
end

function ClockComparisons(records::AbstractVector{<:PhaseData};
                          names::AbstractVector{<:AbstractString}=["clock $i" for i in eachindex(records)],
                          reference::AbstractString="")
    isempty(records) && throw(ArgumentError("ClockComparisons: no records"))
    tau0 = records[1].tau0
    all(r -> isapprox(r.tau0, tau0; rtol=1e-9), records) ||
        throw(ArgumentError("ClockComparisons: the records must share one τ₀"))
    allequal(length(r.x) for r in records) ||
        throw(ArgumentError("ClockComparisons: the records must have the same length"))
    return ClockComparisons(reduce(hcat, (r.x for r in records)), tau0; names, reference)
end

Base.size(c::ClockComparisons) = size(c.x)
Base.getindex(c::ClockComparisons, i::Integer) = PhaseData(c.x[:, i], c.tau0; source=c.names[i])
Base.getindex(c::ClockComparisons, i::Integer, j::Integer) =
    PhaseData(c.x[:, i] .- c.x[:, j], c.tau0; source=c.names[i] * " − " * c.names[j])

function Base.show(io::IO, c::ClockComparisons)
    n, k = size(c.x)
    print(io, "ClockComparisons(", k, " clocks × ", n, " samples, τ₀ = ", c.tau0, " s")
    isempty(c.reference) || print(io, ", against ", c.reference)
    print(io, ")")
end

function Base.show(io::IO, ::MIME"text/plain", c::ClockComparisons)
    n, k = size(c.x)
    print(io, "ClockComparisons: ", k, " clocks × ", n, " samples at τ₀ = ", c.tau0, " s")
    isempty(c.reference) || print(io, ", against ", c.reference)
    print(io, "\n  ", join(c.names, ", "))
end

"""
Simulate `N` samples of an ensemble of `ClockModel`s against clock `reference` (`0` = ideal) -> `(ClockComparisons, truth (N, 3, K))`.
"""
function simulate_ensemble(models::AbstractVector{ClockModel}, N::Int; reference::Int=1, rng=nothing)
    k = length(models)
    k >= 2 || throw(ArgumentError("simulate_ensemble: needs two or more clocks"))
    0 <= reference <= k || throw(ArgumentError("simulate_ensemble: reference must be 0 or a clock index"))
    tau0 = models[1].tau0
    all(m -> m.tau0 == tau0, models) || throw(ArgumentError("simulate_ensemble: the models must share one τ₀"))
    truth, pm = zeros(N, 3, k), zeros(N, k)
    noise(m) = sqrt(_reading_var(m)) .* (rng === nothing ? randn(N) : randn(rng, N))
    for (i, m) in enumerate(models)
        _, X = simulate_clock(m, N; rng)
        np = _npoly(m)
        truth[:, 1:np, i] = X[:, 1:np]
        nf = np + length(_fm_taus(m))
        for j in np+1:size(X, 2)
            j <= nf ? (truth[:, 2, i] .+= X[:, j]) : (pm[:, i] .+= X[:, j])
        end
    end
    ref = reference == 0 ? zeros(N) : truth[:, 1, reference]
    x = reduce(hcat, (i == reference ? zeros(N) : truth[:, 1, i] .- ref .+ pm[:, i] .+ noise(models[i]) for i in 1:k))
    names = ["clock $i" for i in 1:k]
    return ClockComparisons(x, tau0; names, reference=reference == 0 ? "ideal reference" : names[reference]), truth
end

"""
Fit one [`ClockModel`](@ref) per clock from `cc::ClockComparisons` (`K >= 3`) via weighted Groslambert covariance + `powerlaw_fit`.
"""
function clock_models(cc::ClockComparisons; alphas=[2, 1, 0, -2], flicker::Bool=false)
    k = size(cc.x, 2)
    k >= 3 || throw(ArgumentError("clock_models: needs three or more clocks, got $k"))
    pair = Matrix{PhaseData{Float64}}(undef, k, k)
    for i in 1:k, j in (i + 1):k
        pair[i, j] = cc[i, j]
    end
    flicker && (alphas = union(alphas, [1, -1]))
    N = size(cc.x, 1)
    steps = unique([_start(view(cc.x, :, i:i))[2] for i in 1:k if any(isfinite, view(cc.x, :, i))])
    ms = sort!(unique!(reduce(vcat, [c .* _default_m_values(cld(N, c), :adev) for c in steps if N > 3c]; init=Int[])))
    curves = groslambert(pair, ms; weighted=true)
    for (name, r) in zip(cc.names, curves)
        n = count(>(0), r.dev)
        n >= length(alphas) || throw(ArgumentError(
            "clock_models: $name has $n usable τ points for $(length(alphas)) components: " *
            "too few samples where it is read with two other clocks, or they do not resolve it"))
    end
    return ClockModel[clock_model(powerlaw_fit(r; alphas); flicker) for r in curves]
end
