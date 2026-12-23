# Multi-clock phase comparison records, ensemble simulation, and per-clock model fitting.

"""
    ClockComparisons(x, tau0; names=..., reference="") -> ClockComparisons
    ClockComparisons(records; names=..., reference="") -> ClockComparisons

Simultaneous phase readings `x` `(N, K)` in s of `K >= 2` clocks against one reference at `tau0` in s.
`cc[i]` returns `PhaseData` for clock `i`; `cc[i, j]` returns difference `clock i - clock j`.

- `names`: unique clock names (default `["clock 1", ...]`).
- `reference=""`: optional label for the common reference.
"""
struct ClockComparisons
    "Phase readings `(N, K)` in seconds (`NaN` marks missing samples)."
    x::Matrix{Float64}
    "Sample interval `τ₀` in seconds."
    tau0::Float64
    "Unique clock names."
    names::Vector{String}
    "Common reference label."
    reference::String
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
    simulate_ensemble(models, N; reference=1, rng=nothing) -> Tuple{ClockComparisons, Array{Float64,3}}

Simulate `N` samples of an ensemble of `ClockModel`s against clock `reference`; returns `(cc, truth)`.

- `reference=1`: index of the reference clock (`0` = ideal noiseless reference).
- `rng=nothing`: optional random number generator.
"""
function simulate_ensemble(models::AbstractVector{ClockModel}, N::Int; reference::Int=1, rng=nothing)
    k = length(models)
    k >= 2 || throw(ArgumentError("simulate_ensemble: needs two or more clocks"))
    0 <= reference <= k || throw(ArgumentError("simulate_ensemble: reference must be 0 or a clock index"))
    tau0 = models[1].tau0
    all(m -> m.tau0 == tau0, models) || throw(ArgumentError("simulate_ensemble: the models must share one τ₀"))
    truth, pm = zeros(N, 3, k), zeros(N, k)
    function noise(m)
        rv = _reading_var(m)
        return rv == 0 ? zeros(N) : sqrt(rv) .* (rng === nothing ? randn(N) : randn(rng, N))
    end
    for (i, m) in enumerate(models)
        _, X = simulate_clock(m, N; rng)
        np = _npoly(m)
        truth[:, 1:np, i] = X[:, 1:np]
        nf = np + length(_fm_taus(m))
        for j in np+1:size(X, 2)
            j <= nf ? (truth[:, 2, i] .+= X[:, j]) : (pm[:, i] .+= X[:, j])
        end
    end
    meas = [truth[:, 1, i] .+ pm[:, i] .+ noise(models[i]) for i in 1:k]
    ref = reference == 0 ? zeros(N) : meas[reference]
    x = reduce(hcat, (i == reference ? zeros(N) : meas[i] .- ref for i in 1:k))
    names = ["clock $i" for i in 1:k]
    return ClockComparisons(x, tau0; names, reference=reference == 0 ? "ideal reference" : names[reference]), truth
end

function _sample_step(v::AbstractVector{Float64})
    rows = findall(isfinite, v)
    head = rows[1:min(length(rows), max(16, length(rows) ÷ 10))]
    return length(head) < 2 ? 1 : round(Int, _middle(Float64.(diff(head))))
end

"""
    clock_models(cc::ClockComparisons; alphas=[2, 1, 0, -2], flicker=false) -> Vector{ClockModel}

Fit one [`ClockModel`](@ref) per clock from `cc` (`K >= 3`) via weighted Groslambert covariance
and [`powerlaw_fit`](@ref).

- `alphas=[2, 1, 0, -2]`: integer power-law exponents `α` to fit.
- `flicker=false`: include Markov flicker states (`α = 1, -1`) in the fitted models.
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
    steps = unique([_sample_step(view(cc.x, :, i)) for i in 1:k if any(isfinite, view(cc.x, :, i))])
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
