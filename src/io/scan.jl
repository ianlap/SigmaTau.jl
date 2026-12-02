# Chunked byte-level line scanner, field splitter, and ISO-8601/Float64 parser.

const _SCAN_BUF = 1 << 20 # 1 MiB read chunk [bytes]

mutable struct _Lines
    io::IOStream       # open file handle
    buf::Vector{UInt8} # buf[lo:hi] unread bytes
    lo::Int            # start index of unread slice in buf
    hi::Int            # end index of unread slice in buf
    done::Bool         # EOF reached
end

_Lines(path::AbstractString, bufsize::Int=_SCAN_BUF) =
    _Lines(open(path, "r"), Vector{UInt8}(undef, bufsize), 1, 0, false)

Base.close(l::_Lines) = close(l.io)

function _refill!(l::_Lines)
    rest = max(l.hi - l.lo + 1, 0)
    rest > 0 && copyto!(l.buf, 1, l.buf, l.lo, rest)
    length(l.buf) < 2 * rest && resize!(l.buf, max(2 * length(l.buf), 2 * rest))
    n = readbytes!(l.io, view(l.buf, rest+1:length(l.buf)))
    n == 0 && (l.done = true)
    l.lo, l.hi = 1, rest + n
    l.hi < length(l.buf) && (@inbounds l.buf[l.hi + 1] = 0x0a)
    return l
end

function _nextline!(l::_Lines)::Union{UnitRange{Int},Nothing}
    while true
        if l.lo <= l.hi
            nl = findnext(==(0x0a), l.buf, l.lo)
            if nl !== nothing && nl <= l.hi
                s, e = l.lo, nl - 1
                l.lo = nl + 1
                @inbounds (e >= s && l.buf[e] == 0x0d) && (e -= 1)
                return s:e
            elseif l.done
                s, e = l.lo, l.hi
                l.lo = e + 2
                @inbounds (e >= s && l.buf[e] == 0x0d) && (e -= 1)
                return s:e
            end
        end
        l.done && return nothing
        _refill!(l)
    end
end

_isblank(b::UInt8) = b == 0x20 || b == 0x09 || b == 0x0d

function _strip(buf::Vector{UInt8}, r::UnitRange{Int})
    s, e = first(r), last(r)
    @inbounds while s <= e && _isblank(buf[s])
        s += 1
    end
    @inbounds while e >= s && _isblank(buf[e])
        e -= 1
    end
    @inbounds if e - s >= 1 && buf[s] == 0x22 && buf[e] == 0x22 # strip double quotes
        s += 1
        e -= 1
    end
    return s:e
end

function _blank_or_comment(buf::Vector{UInt8}, r::UnitRange{Int})
    s = _strip(buf, r)
    return isempty(s) || @inbounds buf[first(s)] == UInt8('#')
end

function _fields!(out::Vector{UnitRange{Int}}, buf::Vector{UInt8}, r::UnitRange{Int}, delim::Char)
    empty!(out)
    lo, hi = first(r), last(r)
    if delim == '\0' # whitespace-delimited
        k = lo
        @inbounds while k <= hi
            while k <= hi && _isblank(buf[k])
                k += 1
            end
            k > hi && break
            s = k
            while k <= hi && !_isblank(buf[k])
                k += 1
            end
            push!(out, _strip(buf, s:k-1))
        end
        return out
    end
    d, s = UInt8(delim), lo
    @inbounds for k in lo:hi
        if buf[k] == d
            push!(out, _strip(buf, s:k-1))
            s = k + 1
        end
    end
    push!(out, _strip(buf, s:hi))
    return out
end

function _parse_f64(buf::Vector{UInt8}, r::UnitRange{Int})::Union{Float64,Nothing}
    isempty(r) && return nothing
    ok, v = GC.@preserve buf ccall(:jl_try_substrtod, Tuple{Bool,Float64},
                                   (Ptr{UInt8}, Csize_t, Csize_t), pointer(buf), first(r) - 1, length(r))
    return ok ? v : nothing
end

_field_string(buf::Vector{UInt8}, r::UnitRange{Int}) = String(buf[r])

Base.@propagate_inbounds function _digits(buf::Vector{UInt8}, s::Int, n::Int)
    v = 0
    for k in s:s+n-1
        b = buf[k]
        0x30 <= b <= 0x39 || return -1
        v = 10v + (b - 0x30)
    end
    return v
end

function _iso_seconds(buf::Vector{UInt8}, r::UnitRange{Int})
    s, n = first(r), length(r)
    n >= 19 || return NaN
    checkbounds(buf, r)
    @inbounds begin
        (buf[s+4] == UInt8('-') && buf[s+7] == UInt8('-') && buf[s+13] == UInt8(':') &&
         buf[s+16] == UInt8(':') && (buf[s+10] == UInt8('T') || buf[s+10] == UInt8(' '))) || return NaN
        y, mo, d = _digits(buf, s, 4), _digits(buf, s + 5, 2), _digits(buf, s + 8, 2)
        h, mi, se = _digits(buf, s + 11, 2), _digits(buf, s + 14, 2), _digits(buf, s + 17, 2)
        (min(y, mo, d, h, mi, se) < 0 || !(1 <= mo <= 12 && 1 <= d <= 31)) && return NaN
        k, frac = s + 19, 0.0
        if k <= last(r) && buf[k] == UInt8('.')
            e = k + 1
            while e <= last(r) && 0x30 <= buf[e] <= 0x39
                e += 1
            end
            f = _parse_f64(buf, k:e-1)
            f === nothing && return NaN
            frac, k = f, e
        end
        off = 0
        if k <= last(r)
            b = buf[k]
            if b == UInt8('Z')
                k += 1
            elseif b == UInt8('+') || b == UInt8('-')
                hh = k + 2 <= last(r) ? _digits(buf, k + 1, 2) : -1
                j = k + 3
                j <= last(r) && buf[j] == UInt8(':') && (j += 1)
                mm = j + 1 <= last(r) ? _digits(buf, j, 2) : -1
                min(hh, mm) < 0 && return NaN
                off = (b == UInt8('+') ? 1 : -1) * (hh * 3600 + mm * 60)
                k = j + 2
            end
        end
        k == last(r) + 1 || return NaN
    end
    days = Dates.value(Dates.Date(y, mo, d) - Dates.Date(2000, 1, 1))
    return days * 86400.0 + h * 3600 + mi * 60 + se + frac - off # UTC seconds since 2000-01-01
end

function _iso_seconds(s::AbstractString)
    b = Vector{UInt8}(codeunits(strip(s)))
    return _iso_seconds(b, 1:length(b))
end
