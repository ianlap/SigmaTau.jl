# Averaging-factor grids (TauMode, tau_values) and PhaseData <-> FrequencyData conversion.

"""
Averaging-factor grid spacing: `AllTaus`, `Octave` (2×), `HalfOctave` (√2×),
`QuarterOctave` (2^(1/4)×), `Decade` (10×), `HalfDecade` (√10×).
"""
@enum TauMode AllTaus Octave HalfOctave QuarterOctave Decade HalfDecade

function _kernel_m_max(N::Int, kernel::Symbol)
    m_max = if kernel === :adev || kernel === :pdev
        (N - 2) ÷ 2
    elseif kernel === :totdev
        (N - 1) ÷ 2
    elseif kernel === :mdev || kernel === :tdev || kernel === :htotdev
        (N - 1) ÷ 3
    elseif kernel === :mtotdev || kernel === :ttotdev
        N ÷ 3
    elseif kernel === :hdev
        (N - 2) ÷ 3
    elseif kernel === :mhdev || kernel === :htdev
        (N - 1) ÷ 4
    elseif kernel === :mhtotdev
        N ÷ 4
    elseif kernel === :mtie || kernel === :tierms
        N - 1
    elseif kernel === :theo1
        2 * ((N - 1) ÷ 2) # largest even m <= N-1
    elseif kernel === :theoh
        floor(Int, 0.75 * (2 * ((N - 1) ÷ 2))) # in τ = m·τ0 grid units
    else
        throw(ArgumentError("tau_values: unknown kernel symbol :$kernel"))
    end
    m_max < 1 && throw(ArgumentError("tau_values: a record of $N samples is too short for $kernel"))
    return m_max
end

function _grid(mode::TauMode, m_max::Int)
    mode === AllTaus && return collect(1:m_max)
    mode === Octave  && return [2^k for k in 0:floor(Int, log2(m_max))]
    f = mode === HalfOctave ? sqrt(2.0) : mode === QuarterOctave ? 2.0^0.25 :
        mode === Decade ? 10.0 : sqrt(10.0) # HalfDecade
    ms, k = Int[], 0
    while (m = max(1, round(Int, f^k))) <= m_max
        push!(ms, m)
        k += 1
    end
    return unique(ms)
end

"""
    tau_values(mode::TauMode, N::Int, kernel::Symbol) -> Vector{Int}

Averaging factors `m` (where `τ = m * tau0`) for `mode`, `N` phase samples, and `kernel`.
Rounds odd factors up to even for `:theo1`; throws `ArgumentError` if `N` is too short or `kernel` is unknown.
"""
function tau_values(mode::TauMode, N::Int, kernel::Symbol)
    m_max = _kernel_m_max(N, kernel)
    ms = _grid(mode, m_max)
    kernel === :theo1 && return unique!([min(2 * ((m + 1) ÷ 2), m_max) for m in ms])
    return ms
end

_f64(v::Vector{Float64}) = v
_f64(v::AbstractVector{<:Real}) = Vector{Float64}(v)

function _freq_to_phase(data::FrequencyData)
    y = data.y
    x = Vector{Float64}(undef, length(y) + 1)
    x[1], acc = 0.0, 0.0
    @inbounds for k in eachindex(y)
        acc += y[k]
        x[k + 1] = acc * data.tau0
    end
    return PhaseData(x, data.tau0)
end

"""
    FrequencyData(p::PhaseData) -> FrequencyData
    PhaseData(f::FrequencyData) -> PhaseData

Convert between `PhaseData` (`x` in s, length `N`) and `FrequencyData` (`y`, length `N-1`).
`y[k] = (x[k+1] - x[k])/tau0`; `x[k+1] = x[k] + tau0*y[k]` from `x[1] = 0` (throws if `y` has `NaN`).
"""
FrequencyData(p::PhaseData) = FrequencyData(diff(p.x) ./ p.tau0, p.tau0; source=p.source, start=p.start)

function PhaseData(f::FrequencyData)
    any(isnan, f.y) && throw(ArgumentError(
        "PhaseData: a missing frequency sample leaves the phase after it unknown; fill the gaps first (fillgaps)"))
    return PhaseData(_freq_to_phase(f).x, f.tau0; source=f.source, start=f.start)
end

_as_phase(d::PhaseData) = d
_as_phase(d::FrequencyData) = _freq_to_phase(d)
_as_freq(d::FrequencyData) = d
_as_freq(d::PhaseData) = FrequencyData(d)
_samples(d::PhaseData) = d.x
_samples(d::FrequencyData) = d.y
_default_m_values(N::Int, kernel::Symbol) = tau_values(Octave, N, kernel)
