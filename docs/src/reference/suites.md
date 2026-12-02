# Suites, grids and streaming

## Several estimators at once

[`stability`](@ref) runs several estimators on one record with one set of
keywords and returns a [`StabilitySuite`](@ref), which is indexed by the
name of the estimator.

```@docs
stability
DEFAULT_DEVIATIONS
```

## Estimators by name

[`deviation`](@ref) runs the estimator of a given name, for a choice that
is made at run time. [`estimators`](@ref) lists the names with the label,
the family, and the unit of each. The CLI and Explorer list the same
estimators.

```@docs
estimators
deviation
```

## τ grids

An estimator takes its averaging factors as a vector, a range, or a
grid. The six grids are the instances of [`TauMode`](@ref): `AllTaus`,
`Octave`, `HalfOctave`, `QuarterOctave`, `Decade`, and `HalfDecade`.
[Averaging times](../guide/choosing.md#Averaging-times) describes when
to use each grid.

```@docs
TauMode
tau_mode
tau_values
```

## Streaming

[`StreamingStability`](@ref) maintains running sums for ADEV, MDEV, HDEV, or
MHDEV and updates them with each phase sample. Because the accumulator
updates incrementally, the deviation is available while the measurement
runs without storing the full record.

```julia
acc = StreamingStability(:adev, 1.0, [1, 10, 100])
push!(acc, x_next)        # one phase sample
append!(acc, xs)          # several, in order
snapshot(acc)             # the StabilityResult of the samples so far
nsamples(acc)             # their number
```

```@docs
StreamingStability
Base.push!(::StreamingStability, ::Real)
Base.append!(::StreamingStability, ::AbstractVector{<:Real})
snapshot
nsamples
```

## Live measurement

[`LiveStability`](@ref) maintains one accumulator per deviation and accepts
raw instrument readings: phase, fractional frequency, or counter
frequency in hertz. [`read_reading`](@ref) returns the next reading from a
source, or `NaN` once the stream ends:

```julia
using Sockets

counter = InstrumentSource(connect("192.168.1.20", 5025); query="READ?")
live = LiveStability([:adev, :mdev], 1.0, [1, 2, 4, 8, 16];
                     quantity=:hz, nominal=10e6)
while true
    reading = read_reading(counter)
    isnan(reading) && break
    push!(live, reading)
end
snapshot(live)            # one StabilityResult for each deviation
```

[`SimulatedSource`](@ref) simulates an instrument stream for testing a
measurement loop. The CLI tracks live measurements with
[`sigmatau live`](cli.md), and Explorer displays live updates on the
[Live](../explorer/live.md) page.

```@docs
LiveStability
SimulatedSource
InstrumentSource
read_reading
```
