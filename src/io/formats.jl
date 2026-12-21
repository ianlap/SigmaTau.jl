# Format detection and readers for TimeLab, Stable32, SCPI counter, CSV table, BIPM UTC, and RINEX clock files.

"""
Supported measurement file formats returned by [`detect_format`](@ref) and accepted by [`read_data`](@ref).
"""
const INPUT_FORMATS = (:columns, :stable32, :timelab, :counter, :table, :bipm_utc, :rinex_clk)

const _SCPI_REAL     = r"^[+-]\d\.\d+E[+-]\d+$"                                  # SCPI real reading
const _BIPM_UTC_HEAD = r"^\s*#?\s*MJD\s+\[UTCr?-UTC\(.+\)\]\s*/\s*ns"i           # BIPM UTC/UTCr header
const _TIMELAB_FIELD = r"^(STR|DBL|S32|BLN|S64|U32) 0x[0-9A-Fa-f]+ \"([^\"]*)\"\s?(.*)$"
const _RINEX_CLK_HEAD = r"^\s*\d+\.\d+\s+C\b.*RINEX VERSION / TYPE"
const _PHASE_NAMES   = r"phase|time ?err|\btie\b|pps|time ?offset|time ?diff|\bx\b"i
const _FREQ_NAMES    = r"freq|\bffe\b|osc|fractional|ratio|\by\b"i
const _TIME_NAMES    = r"^(t|mjd|time|timestamp|date|datetime|utc|epoch|elapsed|sec|seconds)\s*([(\[].*)?$"i
const _UNITS         = [(Regex("(^|[\\s(\\[_/-])" * u * "([\\s)\\]]|\$)"), f, k) # (regex, SI scale, +1 phase / -1 freq)
                        for (u, f, k) in (("ps/s", 1e-12, -1), ("ns/s", 1e-9, -1), ("us/s", 1e-6, -1),
                                          ("µs/s", 1e-6, -1), ("μs/s", 1e-6, -1), ("ms/s", 1e-3, -1),
                                          ("s/s", 1.0, -1), ("ps", 1e-12, 1), ("ns", 1e-9, 1), ("us", 1e-6, 1),
                                          ("µs", 1e-6, 1), ("μs", 1e-6, 1), ("ms", 1e-3, 1), ("ppt", 1e-12, -1),
                                          ("ppb", 1e-9, -1), ("ppm", 1e-6, -1), ("ghz", NaN, -1), ("mhz", NaN, -1),
                                          ("khz", NaN, -1), ("hz", NaN, -1), ("s", 1.0, 1))]

struct _Record
    v::Vector{Float64} # phase [s] or fractional frequency samples
    tau0::Float64      # sample interval [s]
    phase::Bool        # true = phase, false = fractional frequency
    filled::BitVector  # true where fillgaps filled a slot; empty when unfilled
    start::Float64     # epoch [s] since 2000-01-01T00:00Z, or NaN
end
_Record(vf::Tuple{Vector{Float64},BitVector}, tau0::Float64, phase::Bool, start::Float64) =
    _Record(vf[1], tau0, phase, vf[2], start)

_split_fields(line::AbstractString, d::Union{Char,Nothing}) =
    d === nothing ? split(line; keepempty=false) : map(strip, split(line, d))
_isnumfield(f::AbstractString) = tryparse(Float64, f) !== nothing
_scpi_nan(v::Float64) = v == 9.91e37 ? NaN : v # SCPI IEEE-488.2 NaN sentinel

function _head_lines(path::AbstractString, n::Int)
    out = String[]
    io = open(path, "r")
    try
        for line in eachline(io)
            push!(out, rstrip(line, '\r'))
            length(out) >= n && break
        end
    finally
        close(io)
    end
    return out
end

function _delim_for(line::AbstractString, delim::Char)
    delim == '\0' || return delim
    occursin(',', line) && return ','
    occursin('\t', line) && return '\t'
    return nothing
end

"""
    detect_format(path; delim=nothing) -> Symbol

Detect measurement file format from extension and first 200 lines; returns a `Symbol` in [`INPUT_FORMATS`](@ref).

- `delim=nothing`: optional column delimiter `Char` hint.
"""
function detect_format(path::AbstractString; delim::Union{AbstractChar,Nothing}=nothing)
    try
        return _detect_format(path, delim === nothing ? '\0' : Char(delim))
    catch e
        e isa ArgumentError || rethrow()
        throw(_reader_error(e, "detect_format"))
    end
end

function _detect_format(path::AbstractString, delim::Char)
    _check_file(path)
    lines = _head_lines(path, 200)
    any(l -> startswith(l, "TIC "), lines) &&
        any(l -> match(_TIMELAB_FIELD, l) !== nothing, lines) && return :timelab
    lowercase(splitext(path)[2]) in (".phd", ".frd") && return :stable32
    any(l -> occursin(_BIPM_UTC_HEAD, l), first(lines, 5)) && return :bipm_utc
    any(l -> occursin(_RINEX_CLK_HEAD, l), first(lines, 5)) && return :rinex_clk
    any(l -> strip(l) == "# Header End", lines) && return :columns
    data = String[]
    for l in lines
        s = strip(l)
        (isempty(s) || startswith(s, '#')) && continue
        push!(data, String(s))
        length(data) >= 8 && break
    end
    isempty(data) && return :columns
    d = _delim_for(data[1], delim)
    all(data) do l
        f = _split_fields(l, d)
        1 <= length(f) <= 2 && occursin(_SCPI_REAL, f[end]) &&
            (length(f) == 1 || _isnumfield(f[1]) || !isnan(_iso_seconds(f[1])))
    end && return :counter
    first_fields = _split_fields(data[1], d)
    if length(data) >= 2 && !all(_isnumfield, first_fields)
        next_fields = _split_fields(data[2], d)
        length(next_fields) == length(first_fields) && any(_isnumfield, next_fields) && return :table
    end
    return :columns
end

function _check_tau0(tau0::Float64, header::Float64, t::Vector{Float64}, what::String, which::String="")
    (!isnan(tau0) || !isnan(header) || length(t) >= 2) && return nothing
    throw(ArgumentError("read_data: " * what * " has no sample interval; pass tau0" * which))
end

function _resolve_tau0(tau0::Float64, header::Float64, t::Vector{Float64}, what::String, which::String="")
    isnan(tau0) || return tau0
    isnan(header) || return header
    length(t) >= 2 && return _column_step(t)
    throw(ArgumentError("read_data: " * what * " has no sample interval; pass tau0" * which))
end

function _read_timelab(path::AbstractString, tau0::Float64)
    fields, v, block = Dict{String,String}(), Float64[], false
    l = _Lines(path)
    try
        while true
            r = _nextline!(l)
            r === nothing && break
            r = _strip(l.buf, r)
            (isempty(r) || l.buf[first(r)] == UInt8(';')) && continue
            if block
                x = _parse_f64(l.buf, r)
                x === nothing && throw(ArgumentError("read_data: non-numeric TimeLab sample \"" *
                                                     _field_string(l.buf, r) * "\" in " * String(path)))
                push!(v, x)
                continue
            end
            line = _field_string(l.buf, r)
            m = match(_TIMELAB_FIELD, line)
            if m !== nothing
                k, val = m.captures[2], m.captures[3]
                (k === nothing || val === nothing) || (fields[String(k)] = String(strip(val)))
                continue
            end
            name = String(first(split(line)))
            name == "TIC" || throw(ArgumentError(
                "read_data: TimeLab block \"" * name * "\" is not supported (only TIC phase blocks)"))
            block = true
        end
    finally
        close(l)
    end
    block || throw(ArgumentError("read_data: no TIC data block in " * String(path)))
    scale = tryparse(Float64, get(fields, "Scale Factor", "1"))
    scale === nothing || scale == 1 || (v .*= scale)
    si = tryparse(Float64, get(fields, "Sample Interval", ""))
    t0 = _resolve_tau0(tau0, si === nothing ? NaN : si, Float64[], "this TimeLab file")
    return _Record(v, t0, true, falses(0), NaN)
end

function _read_stable32(path::AbstractString, tau0::Float64, hint::Int, do_fill::Bool, keep_zeros::Bool)
    nskip, htau, hstart = _scan_comment_header(path)
    phase = lowercase(splitext(path)[2]) != ".frd"
    for l in _head_lines(path, nskip)
        m = match(r"^Type:\s*(phase|freq)"i, strip(l))
        m === nothing || (phase = lowercase(something(m.captures[1], "phase")) == "phase")
    end
    hint == 0 || (phase = hint > 0)
    (t, v), ncols, _ = _read_cols(path, nskip, nothing, [1, 0])
    length(v) >= 2 || throw(ArgumentError("read_data: fewer than 2 samples in " * String(path)))
    ncols >= 2 || (t = Float64[])
    if !keep_zeros # Stable32 encodes gaps as 0 (except phase endpoints)
        @inbounds for i in eachindex(v)
            v[i] == 0 && !(phase && (i == 1 || i == length(v))) && (v[i] = NaN)
        end
    end
    start = hstart
    if length(t) >= 2 && _MJD_RANGE[1] < t[1] && t[end] < _MJD_RANGE[2] && _median_step(t) <= 1
        isnan(start) && (start = _mjd_seconds(t[1]))
        t .*= _SEC_DAY
    end
    _check_tau0(tau0, htau, t, "this Stable32 file")
    vf, t0 = _gridded_step(t, v, do_fill, phase, isnan(tau0) ? htau : tau0)
    return _Record(vf, t0, phase, start)
end

function _nominal(f::Vector{Float64}, nominal::Float64)
    isnan(nominal) || return nominal
    s, n = 0.0, 0
    for x in f
        if isfinite(x)
            s += x
            n += 1
        end
    end
    n > 0 || throw(ArgumentError("read_data: no finite counter readings"))
    return round(s / n; sigdigits=4)
end

function _time_field(buf::Vector{UInt8}, r::UnitRange{Int}, iso::Base.RefValue{Bool})
    x = _parse_f64(buf, r)
    x === nothing || return x
    iso[] = true
    return _iso_seconds(buf, r)
end

function _read_counter(path::AbstractString, tau0::Float64, nominal::Float64, hint::Int,
                       delim::Char, do_fill::Bool, scaling::Float64)
    t, v, iso = Float64[], Float64[], Ref(false)
    d, first_line, fields = '\0', true, UnitRange{Int}[]
    l = _Lines(path)
    try
        while true
            r = _nextline!(l)
            r === nothing && break
            _blank_or_comment(l.buf, r) && continue
            if first_line
                dd = _delim_for(_field_string(l.buf, _strip(l.buf, r)), delim)
                d, first_line = (dd === nothing ? '\0' : dd), false
            end
            _fields!(fields, l.buf, r, d)
            x = _parse_f64(l.buf, fields[end])
            x === nothing && throw(ArgumentError("read_data: non-numeric counter reading \"" *
                                                 _field_string(l.buf, _strip(l.buf, r)) * "\" in " * String(path)))
            push!(v, _scpi_nan(x))
            length(fields) >= 2 && push!(t, _time_field(l.buf, fields[1], iso))
        end
    finally
        close(l)
    end
    length(v) >= 2 || throw(ArgumentError("read_data: fewer than 2 readings in " * String(path)))
    (length(t) == length(v) && !any(isnan, t)) || empty!(t)
    start = iso[] && !isempty(t) ? t[1] : NaN
    _check_tau0(tau0, NaN, t, "this counter log, without timestamps,", ", the gate time")
    scaling == 1 || (v .*= scaling)
    finite = filter(isfinite, v)
    isempty(finite) && throw(ArgumentError("read_data: no finite counter readings in " * String(path)))
    phase = hint == 0 ? _median_nonan(abs.(finite)) < 1 : hint > 0 # < 1 s = time interval, >= 1 = Hz
    if !phase
        f0 = _nominal(v, nominal)
        v = (v .- f0) ./ f0
    end
    vf, t0 = _gridded_step(t, v, do_fill, phase, tau0)
    return _Record(vf, t0, phase, start)
end

function _unit(name::AbstractString)
    n = lowercase(name)
    for (re, f, k) in _UNITS
        occursin(re, n) && return f, k
    end
    return 1.0, 0
end

function _pick_column(names::Vector{String}, col::Int, col_name::String, time::Int)
    if col > 0
        col <= length(names) || throw(ArgumentError(
            "read_data: column=" * string(col) * " exceeds " * string(length(names)) * " columns"))
        return col
    end
    if !isempty(col_name)
        i = findfirst(n -> lowercase(n) == lowercase(col_name), names)
        i === nothing && throw(ArgumentError(
            "read_data: no column named \"" * col_name * "\"; columns: " * join(names, ", ")))
        return i
    end
    length(names) == 2 && time > 0 && return 3 - time
    for re in (_PHASE_NAMES, _FREQ_NAMES)
        hits = [i for i in eachindex(names) if i != time && occursin(re, names[i])]
        length(hits) == 1 && return hits[1]
    end
    throw(ArgumentError(
        "read_data: cannot tell which column holds the clock; pass column= one of " * join(names, ", ")))
end

function _read_table(path::AbstractString, tau0::Float64, col::Int, col_name::String,
                     nominal::Float64, hint::Int, delim::Char, do_fill::Bool)
    names, d, c, time, nrow = String[], '\0', 0, 0, 0
    v, t, iso, fields = Float64[], Float64[], Ref(false), UnitRange{Int}[]
    l = _Lines(path)
    try
        while true
            r = _nextline!(l)
            r === nothing && break
            _blank_or_comment(l.buf, r) && continue
            if isempty(names)
                dd = _delim_for(_field_string(l.buf, _strip(l.buf, r)), delim)
                d = dd === nothing ? '\0' : dd
                _fields!(fields, l.buf, r, d)
                names = String[_field_string(l.buf, f) for f in fields]
                continue
            end
            _fields!(fields, l.buf, r, d)
            nrow += 1
            length(fields) == length(names) || throw(ArgumentError(
                "read_data: row " * string(nrow) * " has " * string(length(fields)) *
                " fields, expected " * string(length(names))))
            if nrow == 1
                time = something(findfirst(n -> occursin(_TIME_NAMES, n), names),
                                 findfirst(f -> !isnan(_iso_seconds(l.buf, f)), fields), 0)
                c = _pick_column(names, col, col_name, time)
            end
            x = _parse_f64(l.buf, fields[c])
            push!(v, x === nothing ? NaN : x)
            time > 0 && push!(t, _time_field(l.buf, fields[time], iso))
        end
    finally
        close(l)
    end
    nrow >= 2 || throw(ArgumentError("read_data: fewer than 2 rows under the column names in " * String(path)))
    any(isnan, t) && empty!(t)
    if !isempty(t) && any(isnan, v) # drop NaN rows before gridding so sparse columns keep their step
        keep = .!isnan.(v)
        count(keep) >= 2 || throw(ArgumentError("read_data: fewer than 2 readings in column \"" * names[c] * "\""))
        t, v = t[keep], v[keep]
    end
    start = iso[] && !isempty(t) ? t[1] : NaN
    t_start = _time_seconds!(t, time > 0 ? names[time] : "", iso[])
    isnan(t_start) || (start = t_start)
    scale, unit_kind = _unit(names[c])
    phase = hint != 0 ? hint > 0 : unit_kind != 0 ? unit_kind > 0 :
            !occursin(_FREQ_NAMES, names[c]) || occursin(_PHASE_NAMES, names[c])
    (hint != 0 && unit_kind != 0 && hint != unit_kind) && throw(ArgumentError(
        "read_data: column \"" * names[c] * "\" is in " * (unit_kind > 0 ? "time" : "frequency") *
        " units and cannot be read as " * (hint > 0 ? "phase" : "frequency")))
    if isnan(scale) # Hz -> fractional frequency
        f0 = _nominal(v, nominal)
        v = (v .- f0) ./ f0
        phase = false
    elseif scale != 1
        v .*= scale
    end
    _check_tau0(tau0, NaN, t, "this table (no time column)")
    vf, t0 = _gridded_step(t, v, do_fill, phase, tau0)
    return _Record(vf, t0, phase, start)
end

function _read_bipm_utc(path::AbstractString, tau0::Float64, do_fill::Bool)
    t, v = Float64[], Float64[]
    io = open(path, "r")
    try
        for line in eachline(io)
            f = split(line; keepempty=false)
            length(f) >= 2 || continue
            mjd, x = tryparse(Int, f[1]), tryparse(Float64, f[2])
            (mjd === nothing || x === nothing) && continue
            push!(t, Float64(mjd))
            push!(v, x * 1e-9)
        end
    finally
        close(io)
    end
    length(t) >= 2 || throw(ArgumentError("read_data: no UTC - UTC(k) rows in " * String(path)))
    start = _mjd_seconds(t[1])
    t .*= _SEC_DAY
    _check_tau0(tau0, NaN, t, "this BIPM file")
    vf, t0 = _gridded_step(t, v, do_fill, true, tau0)
    return _Record(vf, t0, true, start)
end

function _read_rinex_clk(path::AbstractString, tau0::Float64, col::Int, col_name::String, do_fill::Bool)
    seen, t, v, target = Set{String}(), Float64[], Float64[], col_name
    io = open(path, "r")
    try
        body = false
        for line in eachline(io)
            if !body
                body = occursin("END OF HEADER", line)
                continue
            end
            startswith(line, "AS ") || startswith(line, "AR ") || continue
            f = split(line; keepempty=false)
            length(f) >= 10 || continue
            name = String(f[2])
            if !(name in seen)
                push!(seen, name)
                isempty(target) && length(seen) == max(col, 1) && (target = name)
            end
            (isempty(target) ? false : lowercase(name) == lowercase(target)) || continue
            y, mo, d = tryparse(Int, f[3]), tryparse(Int, f[4]), tryparse(Int, f[5])
            h, mi = tryparse(Int, f[6]), tryparse(Int, f[7])
            sec, x = tryparse(Float64, f[8]), tryparse(Float64, replace(f[10], 'D' => 'E', 'd' => 'e'))
            (y === nothing || mo === nothing || d === nothing || h === nothing || mi === nothing ||
             sec === nothing || x === nothing) && continue
            days = Dates.value(Date(y, mo, d) - Date(1858, 11, 17))
            push!(t, days + (3600h + 60mi + sec) / _SEC_DAY)
            push!(v, x)
        end
    finally
        close(io)
    end
    if length(t) < 2
        n = string(length(seen))
        throw(ArgumentError("read_data: " * (isempty(seen) ? "no clock records" :
            isempty(target) ? "column=" * string(col) * " exceeds the " * n * " clocks" :
            "no records for clock \"" * target * "\" among the " * n * " clocks") * " in " * String(path)))
    end
    start = _mjd_seconds(t[1])
    t .*= _SEC_DAY
    _check_tau0(tau0, NaN, t, "this RINEX clock file")
    vf, t0 = _gridded_step(t, v, do_fill, true, tau0)
    return _Record(vf, t0, true, start)
end

function _read_data(path::AbstractString, format::Symbol; tau0::Float64=NaN, column::Int=0,
                    column_name::String="", nominal::Float64=NaN, kind::Symbol=:auto,
                    scaling::Float64=1.0, delim::Char='\0', fillgaps::Bool=false, keep_zeros::Bool=false)
    _check_file(path)
    kind in (:auto, :phase, :frequency) ||
        throw(ArgumentError("read_data: kind must be :auto, :phase or :frequency, got :" * String(kind)))
    fmt = format === :auto ? _detect_format(path, delim) : format
    hint = kind === :phase ? 1 : kind === :frequency ? -1 : 0
    r = if fmt === :timelab
        _read_timelab(path, tau0)
    elseif fmt === :stable32
        _read_stable32(path, tau0, hint, fillgaps, keep_zeros)
    elseif fmt === :counter
        _read_counter(path, tau0, nominal, hint, delim, fillgaps, scaling)
    elseif fmt === :table
        _read_table(path, tau0, column, column_name, nominal, hint, delim, fillgaps)
    elseif fmt === :bipm_utc
        _read_bipm_utc(path, tau0, fillgaps)
    elseif fmt === :rinex_clk
        _read_rinex_clk(path, tau0, column, column_name, fillgaps)
    elseif fmt === :columns
        isempty(column_name) || throw(ArgumentError(
            "read_data: a :columns file has no column names; pass column= a number, " *
            "or format=:table for a file with a header"))
        v, t0, start, phase = _ingest(path; tau0=isnan(tau0) ? nothing : tau0, time_col=1,
                                      value_col=column > 0 ? column : 2, header=0,
                                      delim=delim == '\0' ? nothing : delim, scaling=1.0,
                                      detrend=:none, fillgaps=fillgaps, hint=hint)
        _Record(v, t0, phase, falses(0), start)
    else
        throw(ArgumentError(
            "read_data: unknown format :" * String(fmt) * "; use one of " *
            join(map(String, INPUT_FORMATS), ", ")))
    end
    (fmt === :counter || scaling == 1) || (r.v .*= scaling)
    phase = hint == 0 ? r.phase : hint > 0
    return _Record(r.v, r.tau0, phase, r.filled, r.start)
end

"""
    read_data(path; format=:auto, tau0=nothing, column=nothing, nominal=nothing,
              kind=:auto, scaling=1.0, delim=nothing, fillgaps=false,
              keep_zeros=false) -> Union{PhaseData, FrequencyData}

Read a measurement file in any [`INPUT_FORMATS`](@ref) format, auto-detecting format, units,
timestamps, and record kind unless overridden.

- `format=:auto`: format symbol from `INPUT_FORMATS`, or `:auto` to detect.
- `tau0=nothing`: sample interval in s (inferred when omitted).
- `column=nothing`: 1-based column index or column/clock name (for `:columns`, `:table`, `:rinex_clk`).
- `nominal=nothing`: nominal frequency in Hz for counter/Hz columns (default rounded mean).
- `kind=:auto`: `:auto`, `:phase`, or `:frequency`.
- `scaling=1.0`: multiplier applied to readings after format unit conversion.
- `delim=nothing`: column delimiter `Char` (auto-detected when `nothing`).
- `fillgaps=false`: fill missing samples via [`fillgaps`](@ref).
- `keep_zeros=false`: keep zero readings in Stable32 files as measured instead of gaps.
"""
function read_data(path::AbstractString; format::Symbol=:auto, tau0::Union{Real,Nothing}=nothing,
                   column::Union{Integer,AbstractString,Nothing}=nothing,
                   nominal::Union{Real,Nothing}=nothing, kind::Symbol=:auto,
                   scaling::Real=1.0, delim::Union{AbstractChar,Nothing}=nothing,
                   fillgaps::Bool=false, keep_zeros::Bool=false)
    r = try
        _read_data(path, format;
                   tau0=tau0 === nothing ? NaN : Float64(tau0),
                   column=column isa Integer ? Int(column) : 0,
                   column_name=column isa AbstractString ? String(column) : "",
                   nominal=nominal === nothing ? NaN : Float64(nominal),
                   kind=kind, scaling=Float64(scaling),
                   delim=delim === nothing ? '\0' : Char(delim),
                   fillgaps=fillgaps, keep_zeros=keep_zeros)
    catch e
        e isa ArgumentError || rethrow()
        throw(_reader_error(e, "read_data"))
    end
    return r.phase ? PhaseData(r.v, r.tau0; source=String(path), start=r.start) :
                     FrequencyData(r.v, r.tau0; source=String(path), start=r.start)
end
