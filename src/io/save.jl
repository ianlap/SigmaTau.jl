# Unified save/load for PhaseData, FrequencyData, StabilityResult, and StabilitySuite.

"""
    save(path, data) -> AbstractString
    save(path, r::StabilityResult) -> AbstractString
    save(path, s::StabilitySuite; source_file="") -> AbstractString

Write `PhaseData`, `FrequencyData`, `StabilityResult`, or `StabilitySuite` to `path` and return `path`.
Records write 2-column CSV (`.csv`) or TSV with `#` metadata header; results write TSV.

- `source_file=""`: optional source-file label recorded in a `StabilitySuite` header.
"""
save(path::AbstractString, data::PhaseData) = _save_data(path, data.x, data.tau0, data.source, data.start, "phase")
save(path::AbstractString, data::FrequencyData) =
    _save_data(path, data.y, data.tau0, data.source, data.start, "frequency")
save(path::AbstractString, r::StabilityResult) = _save_result(path, r)
save(path::AbstractString, s::StabilitySuite; source_file::AbstractString="") =
    _save_suite(path, s; source_file=source_file)

"""
    load(path) -> Union{StabilityResult, StabilitySuite, PhaseData, FrequencyData}

Read a file written by [`save`](@ref); throws `ArgumentError` if `path` lacks a `# SigmaTau` header.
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
