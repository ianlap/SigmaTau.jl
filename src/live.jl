# Live measurement sources (SimulatedSource, InstrumentSource) and multi-deviation LiveStability wrapper.

"""
    read_reading(src) -> Float64

Read the next scalar reading from a live source (`SimulatedSource`, `InstrumentSource`, or custom
source), returning `NaN` once the stream has ended.
"""
function read_reading end

"""
    SimulatedSource(; white_pm=0.0, white_fm=1e-12, rw_fm=0.0, tau0=1.0, rng=nothing)

Simulated live phase source returning phase samples in s via [`read_reading`](@ref).

- `white_pm=0.0`: white PM standard deviation per sample in s.
- `white_fm=1e-12`: white FM standard deviation (fractional frequency per sample).
- `rw_fm=0.0`: random-walk FM frequency step standard deviation per sample.
- `tau0=1.0`: sample interval in s.
- `rng=nothing`: optional `AbstractRNG` for a reproducible stream.
"""
mutable struct SimulatedSource{R}
    "White PM standard deviation in s."
    const white_pm::Float64
    "White FM standard deviation (fractional frequency)."
    const white_fm::Float64
    "Random-walk FM step standard deviation."
    const rw_fm::Float64
    "Sample interval in s."
    const tau0::Float64
    "Random number generator, or `nothing` for the default RNG."
    const rng::R
    "Integrated phase in s."
    x::Float64
    "Random-walk fractional frequency."
    y_rw::Float64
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
    InstrumentSource(io::IO; query="")

Line-oriented instrument reader over any `IO` (network socket, serial port, pipe, or file) for
[`read_reading`](@ref); throws on non-numeric tokens or SCPI `9.91E+37` (missed gate).

- `query=""`: optional SCPI query written before each line is read.
"""
struct InstrumentSource{T<:IO}
    "Instrument stream (serial, TCP socket, pipe, or file)."
    io::T
    "Optional SCPI query sent before each read."
    query::String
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
    LiveStability(devs, tau0, m_values; quantity=:phase, nominal=NaN)

Multi-estimator live accumulator running one [`StreamingStability`](@ref) per name in `devs`
(subset of `:adev`, `:mdev`, `:hdev`, `:mhdev`), fed via `push!(live, reading)`.

- `quantity=:phase`: input units — `:phase` (time error in s), `:frequency` (fractional frequency,
  integrated to phase), or `:hz` (frequency in Hz, converted against `nominal`).
- `nominal=NaN`: nominal frequency in Hz for `:hz`; defaults to the first reading rounded to 4
  significant digits.
"""
mutable struct LiveStability
    "Per-deviation streaming accumulators."
    const accs::Vector{StreamingStability}
    "Reading quantity (`:phase`, `:frequency`, or `:hz`)."
    const quantity::Symbol
    "Sample interval in s."
    const tau0::Float64
    "Nominal frequency in Hz for `:hz`."
    nominal::Float64
    "Integrated phase in s."
    x::Float64
    "Number of readings received."
    readings::Int
end

function LiveStability(devs::AbstractVector{Symbol}, tau0::Real, m_values::AbstractVector{<:Integer};
                       quantity::Symbol=:phase, nominal::Real=NaN)
    quantity in (:phase, :frequency, :hz) ||
        throw(ArgumentError("LiveStability: quantity must be :phase, :frequency or :hz"))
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
