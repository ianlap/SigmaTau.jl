# Columnar text readers (read_phase, read_frequency) and uniform timestamp gridding.

const _MJD_EPOCH = 51544.0   # MJD of 2000-01-01T00:00Z [days]
const _SEC_DAY = 86400.0     # seconds per day [s]
const _GRID_TOL = 0.25       # max fractional slot deviation for gridding
const _MJD_RANGE = (30000.0, 90000.0) # plausible MJD bounds (1941–2105)

function _auto_delim(path::AbstractString, buf::Vector{UInt8}, r::UnitRange{Int})
    lowercase(splitext(path)[2]) == ".tsv" && UInt8('\t') in view(buf, r) && return '\t'
    return UInt8(',') in view(buf, r) ? ',' : '\0'
end

function _check_file(path::AbstractString)
    isfile(path) || throw(ArgumentError("read: file not found: " * String(path)))
    io = open(path)
    magic = read(io, 2)
    close(io)
    magic == UInt8[0x1f, 0x8b] && throw(ArgumentError(
        "read: " * String(path) * " is compressed with gzip; unpack it first, as gunzip does"))
    return nothing
end

function _reader_error(e::ArgumentError, name::String)
    m = e.msg
    return m isa String && startswith(m, "read: ") ? ArgumentError(name * m[5:end]) : e
end

function _read_cols(path::AbstractString, header::Int, delim::Union{Char,Nothing}, cols::Vector{Int})
    _check_file(path)
    d = delim === nothing ? '\0' : delim
    out = [Float64[] for _ in cols]
    ncols, lineno = -1, 0
    fields, head = UnitRange{Int}[], UInt8[]
    l = _Lines(path)
    try
        while true
            r = _nextline!(l)
            r === nothing && break
            lineno += 1
            _blank_or_comment(l.buf, r) && continue
            if lineno <= header
                head = l.buf[r]
                continue
            end
            ncols < 0 && delim === nothing && (d = _auto_delim(path, l.buf, r))
            _fields!(fields, l.buf, r, d)
            if ncols < 0
                ncols = length(fields)
                for c in cols
                    c <= ncols || throw(ArgumentError("read: column " * string(c) * " exceeds the " *
                                                      string(ncols) * " columns of " * String(path)))
                end
            elseif length(fields) != ncols
                throw(ArgumentError("read: line " * string(lineno) * " of " * String(path) * " has " *
                                    string(length(fields)) * " columns, expected " * string(ncols)))
            end
            for (k, c) in enumerate(cols)
                f = fields[c == 0 ? ncols : c] # 0 selects last column
                v = _parse_f64(l.buf, f)
                v === nothing && throw(ArgumentError("read: non-numeric entry \"" * _field_string(l.buf, f) *
                                                     "\" on line " * string(lineno) * " of " * String(path)))
                push!(out[k], v)
            end
        end
    finally
        close(l)
    end
    ncols < 0 && throw(ArgumentError("read: " * String(path) * " holds no samples"))
    names = String[]
    if !isempty(head)
        _fields!(fields, head, 1:length(head), d)
        length(fields) == ncols && (names = String[_field_string(head, f) for f in fields])
    end
    return out, max(ncols, 0), names
end

function _ncols(path::AbstractString, header::Int, delim::Union{Char,Nothing})
    fields, lineno = UnitRange{Int}[], 0
    l = _Lines(path, 4096)
    try
        while true
            r = _nextline!(l)
            r === nothing && return 0
            lineno += 1
            (lineno <= header || _blank_or_comment(l.buf, r)) && continue
            _fields!(fields, l.buf, r, delim === nothing ? _auto_delim(path, l.buf, r) : delim)
            return length(fields)
        end
    finally
        close(l)
    end
end

function _median_nonan(v::AbstractVector{<:Real})
    s = sort!(Float64.(v)) # manual median for juliac --trim compatibility
    n = length(s)
    n == 0 && throw(ArgumentError("median of an empty collection"))
    return isodd(n) ? s[(n + 1) ÷ 2] : (s[n ÷ 2] + s[n ÷ 2 + 1]) / 2
end

function _median_step(t::AbstractVector{<:Real})
    dt = diff(t)
    any(isnan, dt) && throw(ArgumentError("read: time column contains NaN"))
    return _median_nonan(dt)
end

function _slots(dt::Vector{Float64}, step::Float64)
    slots = Vector{Int}(undef, length(dt) + 1)
    slots[1] = 1
    @inbounds for i in eachindex(dt)
        k = dt[i] / step
        k < 2.0^31 || throw(ArgumentError("read: a gap of " * string(k) * " samples in the time column"))
        abs(k - round(k)) <= _GRID_TOL || return Int[]
        slots[i + 1] = slots[i] + round(Int, k)
    end
    return slots
end

function _on_grid(t::AbstractVector{<:Real}, slots::Vector{Int}, step::Float64)
    Base.require_one_based_indexing(t)
    length(t) == length(slots) || throw(DimensionMismatch("length(t) != length(slots)"))
    @inbounds for i in eachindex(slots)
        abs(t[i] - t[1] - (slots[i] - 1) * step) <= _GRID_TOL * step || return false
    end
    return true
end

function _step_tolerance(t::AbstractVector{<:Real}, slots::Vector{Int})
    Base.require_one_based_indexing(t)
    n = length(slots)
    length(t) == n || throw(DimensionMismatch("length(t) != length(slots)"))
    xb, tb = sum(slots) / n, 0.0
    @inbounds @simd for i in 1:n
        tb += t[i] - t[1]
    end
    tb /= n
    sxx = sxy = sax = 0.0
    @inbounds @simd for i in 1:n
        dx = slots[i] - xb
        sxx += dx^2
        sax += abs(dx)
        sxy += dx * (t[i] - t[1] - tb)
    end
    b, r = sxy / sxx, 0.0
    @inbounds @simd for i in 1:n
        r = max(r, abs(t[i] - t[1] - tb - b * (slots[i] - xb)))
    end
    return b, max(2r * sax / sxx, 1e-9 * abs(b)) # (lsq_step, max_round_tol)
end

function _time_grid(t::AbstractVector{<:Real})
    Base.require_one_based_indexing(t)
    n, none = length(t), (Int[], NaN)
    n >= 2 || return none
    @inbounds for i in 2:n
        t[i] > t[i - 1] || return none
    end
    dt = diff(t)
    lo = minimum(dt)
    s, m = 0.0, 0
    for d in dt
        if d < 1.5 * lo
            s += d
            m += 1
        end
    end
    est = s / m
    for digits in 1:6 # prefer shortest round step consistent with timestamp scatter
        step = round(est; sigdigits=digits)
        slots = _slots(dt, step)
        isempty(slots) && continue
        fit, tol = _step_tolerance(t, slots)
        abs(step - fit) <= min(tol, 0.01 * fit) && _on_grid(t, slots, step) && return slots, step
    end
    slots = _slots(dt, est)
    isempty(slots) && return none
    slots[end] > 1 && (est = (t[end] - t[1]) / (slots[end] - 1))
    slots = _slots(dt, est)
    return isempty(slots) ? none : (slots, est)
end

function _column_step(t::AbstractVector{<:Real})
    s = _time_grid(t)[2]
    return isnan(s) ? _median_step(t) : s
end

function _gridded_slots(s::Vector{Int}, v::Vector{Float64}, do_fill::Bool, phase::Bool)
    g = v
    if !isempty(s) && s[end] != length(v)
        g = fill(NaN, s[end])
        g[s] .= v
    end
    do_fill || return g, falses(0)
    return _fillgaps(g, phase, :auto), isnan.(g)
end

function _gridded_step(t::Vector{Float64}, v::Vector{Float64}, do_fill::Bool, phase::Bool,
                       t0_given::Float64=NaN, have_t0::Bool=!isnan(t0_given))
    s, grid_step = _time_grid(t)
    t0 = have_t0 ? t0_given : (isnan(grid_step) ? _median_step(t) : grid_step)
    return _gridded_slots(s, v, do_fill, phase), t0
end

function _gridded(t::Vector{Float64}, v::Vector{Float64}, do_fill::Bool, phase::Bool)
    return _gridded_slots(_time_grid(t)[1], v, do_fill, phase)
end

_mjd_seconds(mjd::Float64) = (mjd - _MJD_EPOCH) * _SEC_DAY

function _is_mjd(t::Vector{Float64})
    (length(t) >= 2 && all(isfinite, t) && _MJD_RANGE[1] < t[1] && t[end] < _MJD_RANGE[2]) || return false
    _median_step(t) < 0.05 || return false
    return any(v -> abs(v * 1e4 - round(v * 1e4)) > 1e-2, t) # sub-day MJD carries >4 decimal places
end

function _time_seconds!(t::Vector{Float64}, name::AbstractString, iso::Bool)
    (isempty(t) || iso) && return NaN
    scale, kind = _unit(name)
    if occursin(r"mjd"i, name) || (kind <= 0 && !occursin(r"sec|elapsed"i, name) && _is_mjd(t))
        start = _mjd_seconds(t[1])
        t .*= _SEC_DAY
        return start
    end
    kind > 0 && scale != 1 && (t .*= scale)
    return NaN
end

function _scan_comment_header(path::AbstractString)
    ncomment, s32_end, bare, lineno = 0, 0, 0, 0
    tau0 = start = s32_tau = NaN
    leading = true
    io = open(path, "r") # open/close avoids closure boxing of reassigned locals
    try
        for line in eachline(io)
            lineno += 1
            if leading && startswith(line, '#')
                ncomment += 1
                m = match(r"^#\s*(tau0|start):\s*(\S+)", line)
                if m !== nothing
                    key, val = something(m.captures[1], ""), something(m.captures[2], "")
                    key == "tau0" ? (tau0 = something(tryparse(Float64, val), NaN)) : (start = _iso_seconds(val))
                end
                m = match(r"^#\s*(?:data|sample) interval:?\s+(\S+)\s*s\s*$"i, line)
                m === nothing || isnan(tau0) && (tau0 = something(tryparse(Float64, something(m.captures[1], "")), NaN))
                continue
            end
            leading = false
            lineno > 64 && break
            st = strip(line)
            if st == "# Header End"
                s32_end = lineno
                break
            end
            lineno == ncomment + bare + 1 && occursin(r"^(File|Date|Type|Points|Tau):"i, st) && (bare += 1)
            m = match(r"^Tau:\s*(\S+)"i, st)
            m === nothing || (s32_tau = something(tryparse(Float64, something(m.captures[1], "")), NaN))
        end
    finally
        close(io)
    end
    s32_end > 0 || bare == 0 || (s32_end = ncomment + bare)
    s32_end > 0 && return s32_end, (isnan(tau0) ? s32_tau : tau0), start
    return ncomment, tau0, start
end

function _unnamed_phase(v::Vector{Float64}, hint::Int)
    hint == 0 || return hint > 0
    f = filter(isfinite, v)
    return isempty(f) || _median_nonan(abs.(f)) >= 1e-11 # < 1e-11 heuristic -> fractional frequency
end

function _ingest(path::AbstractString; tau0::Union{Real,Nothing}, time_col::Int, value_col::Int,
                 header::Int, delim::Union{Char,Nothing}, scaling::Real, detrend::Symbol,
                 fillgaps::Bool, hint::Int)
    _check_file(path)
    nskip, header_tau0, start = _scan_comment_header(path)
    stable32 = nskip > 0 && !startswith(readline(path), '#')
    value_col >= 1 || throw(ArgumentError("read: value_col must be ≥ 1"))
    skip = stable32 ? max(header, nskip) : header + nskip
    time_col == value_col && (time_col = 0)
    if time_col == 1 && value_col == 2 && _ncols(path, skip, delim) == 1
        time_col, value_col = 0, 1
    end
    have_time = time_col >= 1
    cols, _, names = _read_cols(path, skip, delim, have_time ? [time_col, value_col] : [value_col])
    v = cols[end]
    t = have_time ? cols[1] : Float64[]
    t_start = _time_seconds!(t, stable32 || isempty(names) ? "" : names[time_col], false)
    isnan(start) && (start = t_start)
    scaling == 1 || (v .*= scaling)
    have_t0 = tau0 !== nothing || !isnan(header_tau0)
    t0_given = tau0 !== nothing ? Float64(tau0) : header_tau0
    (have_t0 || length(t) > 1) ||
        throw(ArgumentError("read: " * String(path) * " has no time column and no `# tau0:` header, " *
                            "so its sample interval is unknown; pass tau0"))
    phase = _unnamed_phase(v, hint)
    (v, _), t0 = _gridded_step(t, v, fillgaps, phase, t0_given, have_t0)
    detrend === :none || _detrend_core!(v, detrend)
    return v, t0, start, phase
end

"""
    read_phase(path; tau0=nothing, time_col=1, value_col=2, header=0, delim=nothing,
               scaling=1.0, detrend=:none, fillgaps=false) -> PhaseData

Read numeric text columns from `path` as phase in s (streaming, 2 columns kept).
Infers `tau0` from kwarg > `# tau0:` / Stable32 header > time column; missing timestamps become `NaN`.

- `tau0=nothing`: sample interval in s (inferred when omitted).
- `time_col=1`, `value_col=2`: 1-based column indices (`time_col=0` for single-column files).
- `header=0`: non-comment header lines to skip.
- `delim=nothing`: column delimiter `Char` (auto-detected when `nothing`).
- `scaling=1.0`: multiplier converting file readings to seconds.
- `detrend=:none`: trend removal (`:none`, `:mean`, `:endpoint`, `:linear`, `:quadratic`).
- `fillgaps=false`: fill missing samples via [`fillgaps`](@ref).
"""
function read_phase(path::AbstractString; tau0::Union{Real,Nothing}=nothing, time_col::Int=1,
                    value_col::Int=2, header::Int=0, delim::Union{Char,Nothing}=nothing,
                    scaling::Real=1.0, detrend::Symbol=:none, fillgaps::Bool=false)
    v, t0, start, _ = try
        _ingest(path; tau0=tau0, time_col=time_col, value_col=value_col, header=header,
                delim=delim, scaling=scaling, detrend=detrend, fillgaps=fillgaps, hint=1)
    catch e
        e isa ArgumentError || rethrow()
        throw(_reader_error(e, "read_phase"))
    end
    return PhaseData(v, t0; source=String(path), start=start)
end

"""
    read_frequency(path; tau0=nothing, time_col=1, value_col=2, header=0, delim=nothing,
                   scaling=1.0, detrend=:none, fillgaps=false) -> FrequencyData

Read numeric text columns from `path` as fractional frequency.
Uses the same header, timestamp gridding, scaling, detrending, and gap-filling keywords as [`read_phase`](@ref).
"""
function read_frequency(path::AbstractString; tau0::Union{Real,Nothing}=nothing, time_col::Int=1,
                        value_col::Int=2, header::Int=0, delim::Union{Char,Nothing}=nothing,
                        scaling::Real=1.0, detrend::Symbol=:none, fillgaps::Bool=false)
    v, t0, start, _ = try
        _ingest(path; tau0=tau0, time_col=time_col, value_col=value_col, header=header,
                delim=delim, scaling=scaling, detrend=detrend, fillgaps=fillgaps, hint=-1)
    catch e
        e isa ArgumentError || rethrow()
        throw(_reader_error(e, "read_frequency"))
    end
    return FrequencyData(v, t0; source=String(path), start=start)
end
