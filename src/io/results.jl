# Tab-separated serialization for StabilityResult (v1) and StabilitySuite (v2).

const _IO_VERSION = "2" # StabilitySuite file format version

function _write_result_table(io::IO, r::StabilityResult)
    has_ci = !isempty(r.ci)
    println(io, "# calc_ci=", has_ci) # v1/v2 on-disk key; keep unchanged for compat
    println(io, "tau\tdev\tnoise_type\tci_lower\tci_upper\tedf\tneff")
    for k in eachindex(r.tau)
        noise_str = has_ci && !isempty(r.noise_type) ? string(r.noise_type[k]) : ""
        lo = has_ci ? string(r.ci[k].lo) : "NaN"
        hi = has_ci ? string(r.ci[k].hi) : "NaN"
        edf_str = has_ci ? string(r.edf[k]) : "NaN"
        println(io, r.tau[k], '\t', r.dev[k], '\t', noise_str, '\t', lo, '\t', hi, '\t', edf_str, '\t', r.neff[k])
    end
end

function _load_noise(s::AbstractString)
    n = Symbol(s)
    return haskey(_NOISE_ALPHA, n) ? _noise_symbol(n) : n
end

function _parse_result_rows(dev_type::Symbol, has_ci::Bool,
                            lines::AbstractVector{<:AbstractString},
                            tau0::Float64=NaN, n::Int=0, confidence::Float64=NaN)
    N = length(lines)
    tau, dev = Vector{Float64}(undef, N), Vector{Float64}(undef, N)
    noise_s = Vector{String}(undef, N)
    lo, hi, edf = Vector{Float64}(undef, N), Vector{Float64}(undef, N), Vector{Float64}(undef, N)
    neff = zeros(Int, N)
    for (k, line) in enumerate(lines)
        p = split(line, '\t')
        length(p) in (6, 7) || error("malformed row $k (expected 6 or 7 columns, got $(length(p)))") # 6 cols = v0.4
        tau[k], dev[k], noise_s[k] = parse(Float64, p[1]), parse(Float64, p[2]), p[3]
        lo[k], hi[k], edf[k] = parse(Float64, p[4]), parse(Float64, p[5]), parse(Float64, p[6])
        length(p) == 7 && (neff[k] = parse(Int, p[7]))
    end
    has_ci || return StabilityResult(dev_type, tau, dev, Symbol[], _CIBound[], Float64[], neff, tau0, n, NaN)
    nt = all(isempty, noise_s) ? Symbol[] : _load_noise.(noise_s)
    return StabilityResult(dev_type, tau, dev, nt, _zip_ci(lo, hi), edf, neff, tau0, n, confidence)
end

function _save_result(path::AbstractString, r::StabilityResult)
    open(path, "w") do io
        println(io, "# SigmaTau StabilityResult v1")
        println(io, "# deviation_type=", r.deviation_type)
        println(io, "# tau0=", r.tau0)
        println(io, "# n=", r.n)
        println(io, "# confidence=", r.confidence)
        _write_result_table(io, r)
    end
    return path
end

function _load_result(path::AbstractString)
    lines = readlines(path)
    (!isempty(lines) && occursin("StabilitySuite", lines[1])) && error("load: \"$path\" is a StabilitySuite file")
    dev_type, has_ci = :unknown, true # v1 compat: assume CI if header absent
    tau0, n, confidence = NaN, 0, NaN # absent in v0.4 files
    for line in lines
        if startswith(line, "# deviation_type=")
            dev_type = Symbol(chopprefix(line, "# deviation_type="))
        elseif startswith(line, "# calc_ci=")
            has_ci = strip(chopprefix(line, "# calc_ci=")) == "true"
        elseif startswith(line, "# tau0=")
            tau0 = parse(Float64, strip(chopprefix(line, "# tau0=")))
        elseif startswith(line, "# n=")
            n = parse(Int, strip(chopprefix(line, "# n=")))
        elseif startswith(line, "# confidence=")
            confidence = parse(Float64, strip(chopprefix(line, "# confidence=")))
        end
    end
    data = filter(l -> !startswith(l, '#') && !startswith(l, "tau"), lines)
    isempty(data) && error("load: no data rows found in \"$path\"")
    return _parse_result_rows(dev_type, has_ci, data, tau0, n, confidence)
end

function _save_suite(path::AbstractString, suite::StabilitySuite; source_file::AbstractString="")
    open(path, "w") do io
        println(io, "# SigmaTau StabilitySuite v", _IO_VERSION)
        println(io, "# package_version=", pkgversion(@__MODULE__))
        println(io, "# timestamp=", Dates.now())
        println(io, "# source_file=", source_file)
        println(io, "# data_kind=", suite.data_kind)
        println(io, "# tau0=", suite.tau0)
        println(io, "# n=", suite.n)
        println(io, "# confidence=", suite.confidence)
        println(io, "# tau_mode=", suite.tau_mode)
        println(io, "# deviations=", join((string(r.deviation_type) for r in suite.results), ","))
        for r in suite.results
            println(io, "# --- result ", r.deviation_type, " ---")
            _write_result_table(io, r)
        end
    end
    return path
end

function _load_suite(path::AbstractString)
    lines = readlines(path)
    (!isempty(lines) && occursin("StabilitySuite", lines[1])) || error("load: \"$path\" is not a StabilitySuite file")
    meta = Dict{String,String}()
    delims = Int[]
    for (i, ln) in enumerate(lines)
        if startswith(ln, "# --- result ")
            push!(delims, i)
        elseif isempty(delims)
            m = match(r"^# (\w+)=(.*)$", ln)
            m === nothing || (meta[m.captures[1]] = String(strip(m.captures[2])))
        end
    end
    isempty(delims) && error("load: no result blocks found in \"$path\"")
    tau0 = parse(Float64, get(meta, "tau0", "NaN"))
    n = parse(Int, get(meta, "n", "0"))
    conf = parse(Float64, get(meta, "confidence", "NaN"))
    results = StabilityResult[]
    for (b, start_idx) in enumerate(delims)
        stop_idx = b < length(delims) ? delims[b + 1] - 1 : length(lines)
        block = @view lines[start_idx:stop_idx]
        dev_type = Symbol(match(r"^# --- result (\S+) ---", block[1]).captures[1])
        ci_lines = filter(l -> startswith(l, "# calc_ci="), block)
        has_ci = !isempty(ci_lines) && strip(split(ci_lines[1], "=")[2]) == "true"
        data = filter(l -> !startswith(l, '#') && !startswith(l, "tau") && !isempty(strip(l)), block)
        push!(results, _parse_result_rows(dev_type, has_ci, data, tau0, n, conf))
    end
    return StabilitySuite(results, Symbol(get(meta, "data_kind", "phase")),
                          tau0, n, conf, Symbol(get(meta, "tau_mode", "explicit")))
end
