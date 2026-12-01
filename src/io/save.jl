# Read and write the text formats for records, results and suites.

"""
    save(path, data::PhaseData) → path
    save(path, data::FrequencyData) → path
    save(path, r::StabilityResult) → path
    save(path, s::StabilitySuite; source_file="") → path

Write a record, result or suite to a text file and return `path`.
[`load`](@ref) reads each form back. Records use seconds and sample
values in two columns, with commas for `.csv` and tabs otherwise.
Results and suites use tab-separated tables. A suite can include a
`source_file` label. See [Saved Records](@ref) and [Saved Results](@ref).

# Examples

```jldoctest
julia> using SigmaTau

julia> x = PhaseData([0.0, 1.5e-9, 1.0e-9, 2.5e-9], 10.0);

julia> y = read_phase(save(joinpath(mktempdir(), "x.txt"), x));

julia> y.x == x.x && y.tau0 == x.tau0
true

julia> r = adev(x, [1]; ci=false);

julia> load(save(joinpath(mktempdir(), "r.tsv"), r)).dev == r.dev
true
```
"""
save(path::AbstractString, data::PhaseData) =
    _save_data(path, data.x, data.tau0, data.source, data.start, "phase")
save(path::AbstractString, data::FrequencyData) =
    _save_data(path, data.y, data.tau0, data.source, data.start, "frequency")
save(path::AbstractString, r::StabilityResult) = _save_result(path, r)
save(path::AbstractString, s::StabilitySuite; source_file::AbstractString="") =
    _save_suite(path, s; source_file=source_file)

"""
    load(path) → StabilityResult, StabilitySuite, PhaseData or FrequencyData

Read a file written by [`save`](@ref). Its first line says what the file
holds: a result, a suite, or a phase or frequency record. Other data files
are read with [`read_phase`](@ref), [`read_frequency`](@ref) or
[`read_data`](@ref).

A result file written by version 0.4 carries no ``τ_0``, number of samples,
confidence level or `neff`. It loads with `tau0 = NaN`, `n = 0`,
`confidence = NaN` and `neff` zero.
"""
function load(path::AbstractString)
    first = open(readline, path)
    occursin("StabilitySuite", first) && return _load_suite(path)
    startswith(first, "# SigmaTau phase data") && return read_phase(path)
    startswith(first, "# SigmaTau frequency data") && return read_frequency(path)
    startswith(first, "# SigmaTau") || throw(ArgumentError(
        "load: $path was not written by save; read a data file with read_phase, read_frequency or read_data"))
    return _load_result(path)
end

function _save_data(path::AbstractString, v::AbstractVector{<:Real},
                    tau0::Float64, source::String, start::Float64, kind::String)
    d = lowercase(splitext(path)[2]) == ".csv" ? ',' : '\t'
    open(path, "w") do io
        println(io, "# SigmaTau ", kind, " data")
        println(io, "# source: ", source)
        println(io, "# tau0: ", tau0)
        isnan(start) || println(io, "# start: ", _iso_text(start))
        for (i, val) in enumerate(v)
            println(io, (i - 1) * tau0, d, val)
        end
    end
    return path
end
