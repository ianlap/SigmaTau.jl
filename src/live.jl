# Live measurement sources (SimulatedSource, InstrumentSource) and multi-deviation LiveStability wrapper.

"""
Read the next scalar sample from a live source -> `Float64` (`NaN` at end of stream).
"""
function read_reading end

"""
Simulated live phase source (`white_pm` [s], `white_fm`, `rw_fm` at interval `tau0` [s]) for `read_reading`.
"""
mutable struct SimulatedSource{R}
    const white_pm::Float64 # phase noise std [s]
    const white_fm::Float64 # white FM std
    const rw_fm::Float64    # random-walk FM step std
    const tau0::Float64     # sample interval [s]
    const rng::R            # RNG or nothing (default RNG)
    x::Float64              # integrated phase [s]
    y_rw::Float64           # random-walk frequency
end

function SimulatedSource(; white_pm::Real=0.0, white_fm::Real=1e-12, rw_fm::Real=0.0,
                         tau0::Real=1.0, rng=nothing)
    tau0 > 0 || throw(ArgumentError("SimulatedSource: tau0 must be positive"))
    min(white_pm, white_fm, rw_fm) >= 0 || throw(ArgumentError("SimulatedSource: noise levels must be non-negative"))
    return SimulatedSource(Float64(white_pm), Float64(white_fm), Float64(rw_fm), Float64(tau0), rng, 0.0, 0.0)
end

_draw(::Nothing) = randn()
_draw(rng) = randn(rng)

function read_reading(s::SimulatedSource)
    pm = s.white_pm * _draw(s.rng)
    s.y_rw += s.rw_fm * _draw(s.rng)
    s.x += (s.white_fm * _draw(s.rng) + s.y_rw) * s.tau0
    return s.x + pm
end

"""
Line-oriented instrument reader over any `IO` (optional SCPI `query`); throws on non-numeric tokens or SCPI `9.91E+37`.
"""
struct InstrumentSource{T<:IO}
    io::T         # instrument stream (serial, TCP, pipe)
    query::String # optional SCPI query sent before each read
end
InstrumentSource(io::IO; query::AbstractString="") = InstrumentSource(io, String(query))

function read_reading(s::InstrumentSource)
    if !isempty(s.query)
        write(s.io, s.query, '\n')
        flush(s.io)
    end
    while !eof(s.io)
        fields = split(readline(s.io), (',', ';', ' ', '\t', '\r'); keepempty=false)
        isempty(fields) && continue
        v = tryparse(Float64, fields[1])
        v === nothing && throw(ArgumentError("InstrumentSource: not a reading: \"" * fields[1] * "\""))
        isnan(_scpi_nan(v)) && throw(ArgumentError(
            "InstrumentSource: the instrument returned no reading (9.91E+37, a missed gate)"))
        return v
    end
    return NaN
end

"""
Multi-estimator live accumulator (`devs` ⊆ `:adev`, `:mdev`, `:hdev`, `:mhdev`) accepting `:phase`, `:frequency`, or `:hz` readings.
"""
mutable struct LiveStability
    const accs::Vector{StreamingStability} # per-deviation streaming accumulators
    const quantity::Symbol # :phase, :frequency, or :hz
    const tau0::Float64    # sample interval [s]
    nominal::Float64       # nominal frequency [Hz] for :hz
    x::Float64             # integrated phase [s]
    readings::Int          # reading count
end

function LiveStability(devs::AbstractVector{Symbol}, tau0::Real, m_values::AbstractVector{<:Integer};
                       quantity::Symbol=:phase, nominal::Real=NaN)
    quantity in (:phase, :frequency, :hz) || throw(ArgumentError("LiveStability: quantity must be :phase, :frequency or :hz"))
    isempty(devs) && throw(ArgumentError("LiveStability: devs must be non-empty"))
    accs = StreamingStability[StreamingStability(d, tau0, m_values) for d in devs]
    return LiveStability(accs, quantity, Float64(tau0), Float64(nominal), 0.0, 0)
end

function Base.push!(live::LiveStability, reading::Real)
    r = Float64(reading)
    isfinite(r) || throw(ArgumentError("LiveStability: readings must be finite"))
    if live.quantity === :phase
        _push_phase!(live, r)
    else
        if live.quantity === :hz
            isnan(live.nominal) && (live.nominal = round(r; sigdigits=4))
            r = r / live.nominal - 1.0
        end
        live.readings == 0 && _push_phase!(live, 0.0)
        live.x += r * live.tau0
        _push_phase!(live, live.x)
    end
    live.readings += 1
    return live
end

function _push_phase!(live::LiveStability, x::Float64)
    for acc in live.accs
        push!(acc, x)
    end
end

snapshot(live::LiveStability) = StabilityResult[snapshot(acc) for acc in live.accs]
nsamples(live::LiveStability) = live.readings
