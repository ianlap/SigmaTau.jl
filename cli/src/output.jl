# Hand-written JSON, CSV, and terminal table serializers (trim-safe, zero deps).

const SPEC_TAUS = [1.0, 10.0, 100.0, 1000.0, 1.0e4, 86400.0] # round taus [s] for model ADEV summary
const MASK_TAUS = [10.0^(k / 20) for k in -20:120] # log grid [s] for ITU-T wander masks
const CSV_ANALYZE = "source,quantity,deviation,tau,dev,ci_lower,ci_upper,edf,neff,noise_type"

mutable struct JsonObject{T<:IO} # parametric IO avoids dynamic dispatch under --trim
    io::T
    first::Bool
end

function json_string(io::IO, s::AbstractString)
    print(io, '"')
    for c in s
        if c == '"'
            print(io, "\\\"")
        elseif c == '\\'
            print(io, "\\\\")
        elseif c == '\n'
            print(io, "\\n")
        elseif c == '\r'
            print(io, "\\r")
        elseif c == '\t'
            print(io, "\\t")
        elseif c < ' '
            print(io, "\\u00", string(UInt8(c); base=16, pad=2))
        else
            print(io, c)
        end
    end
    print(io, '"')
end

json_number(io::IO, x::Float64) = isfinite(x) ? print(io, x) : print(io, "null")
json_number(io::IO, x::Int) = print(io, x)
json_bool(io::IO, b::Bool) = print(io, b ? "true" : "false")

json_value(io::IO, val::AbstractString) = json_string(io, val)
json_value(io::IO, val::Float64) = json_number(io, val)
json_value(io::IO, val::Int) = print(io, val)
json_value(io::IO, val::Bool) = json_bool(io, val)
json_value(io::IO, ::Nothing) = print(io, "null")
json_value(io::IO, val::AbstractVector) = json_array(io, val)

function json_array(io::IO, v::AbstractVector)
    print(io, '[')
    for i in eachindex(v)
        i > firstindex(v) && print(io, ',')
        json_value(io, v[i])
    end
    print(io, ']')
end

function json_key(obj::JsonObject, key::String)
    obj.first || print(obj.io, ',')
    obj.first = false
    json_string(obj.io, key)
    print(obj.io, ':')
end

function (obj::JsonObject)(key::String, val)
    json_key(obj, key)
    json_value(obj.io, val)
end

function json_object(f::F, io::IO) where {F}
    print(io, '{')
    f(JsonObject(io, true))
    print(io, '}')
end

function json_object(f::F, obj::JsonObject, key::String) where {F}
    json_key(obj, key)
    json_object(f, obj.io)
end

function json_array(f::F, obj::JsonObject, key::String) where {F}
    json_key(obj, key)
    print(obj.io, '[')
    f(obj.io)
    print(obj.io, ']')
end

function json_doc(f::F, io::IO, opts::Options, source::String) where {F}
    json_object(io) do obj
        obj("schema_version", SCHEMA_VERSION)
        obj("sigmatau", SIGMATAU_VERSION)
        obj("command", opts.command)
        obj("source", source)
        f(obj)
    end
    print(io, '\n')
end

function json_doc(f::F, io::IO, opts::Options, source::String, t_start::UInt64) where {F}
    json_doc(io, opts, source) do obj
        f(obj)
        obj("elapsed_ms", (time_ns() - t_start) / 1e6)
    end
end

function write_error_json(io::IO, opts::Options, code::Int, msg::String)
    source = opts.command == "model" ? "model" : !isempty(opts.input) ? opts.input : opts.synth > 0 ? "synthetic" : ""
    json_doc(io, opts, source) do obj
        obj("error", msg)
        obj("exit_code", code)
    end
end

"""
Min/max/gap-preserving thinning of `x` to at most `n` indices for plotting.
"""
function series_index(x::AbstractVector, n::Int)
    N = length(x)
    N <= n && return collect(1:N)
    nbins = max(1, (n - 2) ÷ 3)
    idx = [1]
    for bin in 1:nbins
        imin = imax = inan = 0
        for i in ((bin - 1) * N ÷ nbins + 1):(bin * N ÷ nbins)
            v = x[i]
            if isnan(v)
                inan == 0 && (inan = i)
            else
                (imin == 0 || v < x[imin]) && (imin = i)
                (imax == 0 || v > x[imax]) && (imax = i)
            end
        end
        for i in sort!([imin, imax, inan])
            i > 0 && idx[end] != i && push!(idx, i)
        end
    end
    idx[end] == N || push!(idx, N)
    return idx
end

function json_record(obj::JsonObject, key::String, opts::Options, data::PhaseData)
    summary = summarize(data)
    tau0 = Float64(data.tau0)
    json_object(obj, key) do rec
        rec("quantity", quantity(opts))
        rec("n", summary.n)
        rec("tau0", tau0)
        rec("span_s", Float64(summary.span))
        rec("start", isnan(data.start) ? "" : SigmaTau._iso_text(data.start))
        rec("gaps", summary.gaps)
        rec("filled", opts.filled)
        rec("outliers", length(summary.outliers))
        keep = summary.outliers[1:min(length(summary.outliers), 500)]
        rec("outlier_t", Float64[(i - 1) * tau0 for i in keep])
        rec("outlier_x", Float64[Float64(data.x[i]) for i in keep])
        rec("drift_per_day", Float64(summary.drift_per_day))
        rec("removed_offset", opts.removed_offset)
        rec("removed_drift_per_day", opts.removed_drift)
        if opts.series > 0
            idx = series_index(data.x, opts.series)
            json_object(rec, "series") do ser
                ser("t", Float64[(i - 1) * tau0 for i in idx])
                ser("x", Float64[Float64(data.x[i]) for i in idx])
            end
        end
    end
end

function json_statistics(obj::JsonObject, stats, what::String)
    json_object(obj, "statistics") do out
        out("quantity", what)
        out("n", stats.n)
        out("gaps", stats.gaps)
        out("min", stats.min)
        out("max", stats.max)
        out("mean", stats.mean)
        out("median", stats.median)
        out("std", stats.std)
        out("std_y", stats.std_y)
        out("adev", stats.adev)
        out("noise_type", String(stats.noise))
    end
end

function json_histogram(obj::JsonObject, hist)
    json_object(obj, "histogram") do out
        out("edges", hist.edges)
        out("counts", hist.counts)
        out("n", hist.n)
        out("mean", hist.mean)
        out("std", hist.std)
    end
end

function json_acf(obj::JsonObject, opts::Options, rec)
    res = acf_of(opts, rec)
    json_object(obj, "acf") do out
        out("m", res.m)
        out("tau", res.tau)
        out("n", res.n)
        out("lag", res.lag)
        out("r", res.r)
        out("alpha", res.alpha)
        out("noise_type", String(res.noise))
    end
end

function json_preprocessing(obj::JsonObject, opts::Options)
    obj("remove_drift", opts.remove_drift)
    obj("fillgaps", opts.fillgaps)
    obj("remove_outliers", opts.remove_outliers)
    obj("reference_col", opts.reference_col)
    obj("range", Float64[opts.range_start, opts.range_end])
end

function json_result(io::IO, res::StabilityResult, label::String, axis::String)
    has_ci = !isempty(res.ci)
    has_edf = !isempty(res.edf)
    has_nt = !isempty(res.noise_type)
    json_object(io) do out
        out("deviation", String(res.deviation_type))
        out("label", label)
        out("axis", axis)
        json_array(out, "points") do aio
            for i in eachindex(res.tau)
                i > 1 && print(aio, ',')
                json_object(aio) do pt
                    pt("tau", res.tau[i])
                    pt("dev", res.dev[i])
                    has_ci ? pt("ci_lower", res.ci[i].lo) : pt("ci_lower", nothing)
                    has_ci ? pt("ci_upper", res.ci[i].hi) : pt("ci_upper", nothing)
                    has_edf ? pt("edf", res.edf[i]) : pt("edf", nothing)
                    pt("neff", res.neff[i])
                    has_nt ? pt("noise_type", String(res.noise_type[i])) : pt("noise_type", nothing)
                end
            end
        end
    end
end

function json_powerlaw(obj::JsonObject, opts::Options, data::PhaseData, results::Vector{StabilityResult})
    manual = !isempty(opts.components)
    fits = NoiseFit[]
    h_map = try
        if manual
            fit = noise_fit(mhdev(data, SigmaTau._default_m_values(length(data.x), :mhdev)))
            for (alpha, lo, hi) in opts.components
                idx = findall(t -> !(t < lo) && !(t > hi), fit.result.tau) # NaN bounds are open
                isempty(idx) && throw(ArgumentError("--component: no MHDEV averaging time in that span"))
                add_component!(fit, alpha, first(idx):last(idx))
            end
            push!(fits, fit)
            Dict{Int,Float64}(comp.alpha => comp.h for comp in fit.components)
        else
            pl_fit = powerlaw_fit(data)
            Dict{Int,Float64}(zip(pl_fit.alphas, pl_fit.h))
        end
    catch err
        err isa ArgumentError || rethrow()
        json_object(obj, "powerlaw") do out
            out("error", error_message(err))
        end
        return nothing
    end
    tau0 = data.tau0
    alphas = reverse!(sort!(collect(keys(h_map)))) # sort!(…; rev) is not trim-safe
    json_object(obj, "powerlaw") do out
        out("deviation", "mhdev")
        out("alphas", alphas)
        out("h", Float64[h_map[a] for a in alphas])
        out("noise_types", String[String(SigmaTau._noise_symbol(a)) for a in alphas])
        out("mode", manual ? "components" : "fit")
        if manual
            fit = fits[1]
            json_array(out, "components") do aio
                for (i, comp) in enumerate(fit.components)
                    i > 1 && print(aio, ',')
                    json_object(aio) do item
                        item("alpha", comp.alpha)
                        item("h", comp.h)
                        item("tau_from", fit.result.tau[first(comp.range)])
                        item("tau_to", fit.result.tau[last(comp.range)])
                    end
                end
            end
            json_object(out, "residual") do res_obj
                res_obj("tau", fit.result.tau)
                res_obj("dev", Float64[v > 0 ? sqrt(v) : 0.0 for v in noise_residual(fit)])
            end
        end
        json_array(out, "curves") do aio
            emitted = 0
            for res in results
                dev = res.deviation_type
                base = dev === :tdev ? :mdev : dev
                base in SigmaTau.POWERLAW_DEVIATIONS || continue
                curve = powerlaw_sigma(h_map, res.tau; deviation=base, tau0=tau0)
                dev === :tdev && (curve .*= res.tau ./ sqrt(3.0))
                (emitted += 1) > 1 && print(aio, ',')
                json_object(aio) do item
                    item("deviation", String(dev))
                    item("tau", res.tau)
                    item("dev", curve)
                end
            end
        end
        half_span = (length(data.x) - 1) * tau0 / 2
        taus = unique(Float64[max(1, round(Int, t / tau0)) * tau0 for t in SPEC_TAUS])
        filter!(t -> t <= half_span, taus)
        json_object(out, "sigma_at") do sig
            sig("tau", taus)
            sig("adev", powerlaw_sigma(h_map, taus; deviation=:adev, tau0=tau0))
        end
        model = try
            clock_model(h_map; tau0=tau0, flicker=false)
        catch e
            e isa ArgumentError || rethrow()
            nothing
        end
        if model === nothing
            out("clock_model", nothing)
        else
            json_object(out, "clock_model") do cm
                cm("R", model.R)
                cm("q1", model.q1)
                cm("q2", model.q2)
                cm("q3", model.q3)
            end
        end
    end
    return nothing
end

mask_names(name::String) = name == "all" ? collect(Symbol, SigmaTau.TELECOM_MASKS) : [Symbol(name)]

function json_masks(obj::JsonObject, name::String, results::Vector{StabilityResult})
    json_array(obj, "masks") do aio
        for (j, mask) in enumerate(mask_names(name))
            j > 1 && print(aio, ',')
            json_object(aio) do item
                item("name", String(mask))
                item("title", SigmaTau._MASKS[mask].title)
                item("source", SigmaTau._MASKS[mask].source)
                item("tau", MASK_TAUS)
                item("mtie", telecom_mask(mask, :mtie, MASK_TAUS))
                item("tdev", telecom_mask(mask, :tdev, MASK_TAUS))
                json_array(item, "checks") do cio
                    emitted = 0
                    for res in results
                        res.deviation_type in (:mtie, :tdev) || continue
                        check = mask_check(res, mask)
                        (emitted += 1) > 1 && print(cio, ',')
                        json_object(cio) do chk
                            chk("deviation", String(res.deviation_type))
                            chk("limit", check.limit)
                            chk("pass", check.pass)
                            chk("margin", check.margin)
                        end
                    end
                end
            end
        end
    end
    return nothing
end

function mask_verdicts(err::IO, name::String, results::Vector{StabilityResult})
    checked = false
    for mask in mask_names(name), res in results
        res.deviation_type in (:mtie, :tdev) || continue
        checked = true
        check = mask_check(res, mask)
        print(err, "sigmatau: ", res.deviation_type === :mtie ? "MTIE " : "TDEV ")
        if isnan(check.margin)
            print(err, "has no τ in the range of ")
        elseif check.pass
            print(err, "passes, ", round(check.margin; sigdigits=3), "× under ")
        else
            print(err, "fails, ", round(1 / check.margin; sigdigits=3), "× over ")
        end
        print(err, String(mask), '\n')
    end
    checked || print(err, "sigmatau: --mask checks MTIE and TDEV, and --devs names neither\n")
    return nothing
end

function json_spectrum(obj::JsonObject, sy::SpectralResult, sx::SpectralResult)
    n = min(length(sy.freq), length(sx.freq))
    json_object(obj, "spectrum") do out
        out("nperseg", sy.nperseg)
        out("noverlap", sy.noverlap)
        out("f", view(sx.freq, 2:n))
        out("sy", view(sy.psd, 2:n))
        out("sx", view(sx.psd, 2:n))
    end
end

function json_dynamic(obj::JsonObject, res::DynamicStabilityResult, step::Int)
    json_object(obj, "dynamic") do out
        out("deviation", String(res.deviation_type))
        out("window", res.window)
        out("step", step)
        out("t", res.t)
        out("tau", res.tau)
        json_array(out, "dev") do aio
            for i in 1:size(res.dev, 1)
                i > 1 && print(aio, ',')
                json_array(aio, view(res.dev, i, :))
            end
        end
    end
end

function csv_field(io::IO, s::String)
    if any(c -> c == ',' || c == '"' || c == '\n' || c == '\r', s)
        print(io, '"', replace(s, "\"" => "\"\""), '"')
    else
        print(io, s)
    end
end

csv_number(io::IO, x::Float64) = isfinite(x) && print(io, x) # blank for NaN/Inf

function csv_result(io::IO, source::String, qty::String, res::StabilityResult)
    has_ci = !isempty(res.ci)
    has_edf = !isempty(res.edf)
    has_nt = !isempty(res.noise_type)
    for i in eachindex(res.tau)
        csv_field(io, source)
        print(io, ',', qty, ',', String(res.deviation_type), ',')
        csv_number(io, res.tau[i])
        print(io, ',')
        csv_number(io, res.dev[i])
        print(io, ',')
        has_ci && csv_number(io, res.ci[i].lo)
        print(io, ',')
        has_ci && csv_number(io, res.ci[i].hi)
        print(io, ',')
        has_edf && csv_number(io, res.edf[i])
        print(io, ',', res.neff[i], ',')
        has_nt && print(io, String(res.noise_type[i]))
        print(io, '\n')
    end
end

function csv_fields(line::AbstractString)
    fields = String[]
    buf = IOBuffer()
    quoted = false
    escaped = false # previous quote may open a doubled quote
    for c in line
        if escaped
            escaped = false
            if c == '"'
                print(buf, '"')
                continue
            end
            quoted = false
        end
        if quoted
            c == '"' ? (escaped = true) : print(buf, c)
        elseif c == '"'
            quoted = true
        elseif c == ','
            push!(fields, String(take!(buf)))
        else
            print(buf, c)
        end
    end
    push!(fields, String(take!(buf)))
    return fields
end

isnumeric_cell(s::String) = tryparse(Float64, s) !== nothing

function table_cell(s::String)
    isempty(s) && return "-"
    tryparse(Int, s) === nothing || return s
    x = tryparse(Float64, s)
    x === nothing && return s
    isinteger(x) && abs(x) < 1e7 && return string(Int(x)) # 16384.0 -> "16384"
    text = @sprintf("%#.4g", x)
    return endswith(text, '.') ? text[1:end - 1] : text # "3204." -> "3204"
end

function aligned(io::IO, s::String, width::Int, right::Bool)
    right || print(io, s)
    for _ in 1:(width - textwidth(s))
        print(io, ' ')
    end
    right && print(io, s)
end

# Separate function so group_col is assigned once (avoids closure Box under --trim).
function block_column(rows::Vector{Vector{String}}, blank::Vector{Bool},
                      fixed::Vector{Bool}, numeric::Vector{Bool})
    for j in eachindex(blank)
        blank[j] || fixed[j] || numeric[j] || length(unique(r[j] for r in rows)) == length(rows) || return j
    end
    return 0
end

"""
Format CSV output as an aligned terminal table, hoisting constant columns and grouping repeating text keys.
"""
function write_table(io::IO, csv::String)
    lines = filter!(!isempty, split(csv, '\n'))
    isempty(lines) && return nothing
    head = csv_fields(lines[1])
    rows = [map(table_cell, csv_fields(line)) for line in lines[2:end]]
    filter!(r -> length(r) == length(head), rows)
    isempty(rows) && return nothing
    if length(rows) == 1
        col_w = maximum(textwidth, head) + 2
        for j in eachindex(head)
            rows[1][j] == "-" && continue
            aligned(io, head[j], col_w, false)
            print(io, rows[1][j], '\n')
        end
        return nothing
    end
    blank = [all(r -> r[j] == "-", rows) for j in eachindex(head)]
    fixed = [!blank[j] && all(r -> r[j] == rows[1][j], rows) for j in eachindex(head)]
    numeric = [all(r -> r[j] == "-" || isnumeric_cell(r[j]), rows) for j in eachindex(head)]
    group_col = block_column(rows, blank, fixed, numeric)
    if any(fixed)
        col_w = maximum(textwidth(head[j]) for j in eachindex(head) if fixed[j]) + 2
        for j in eachindex(head)
            fixed[j] || continue
            aligned(io, head[j], col_w, false)
            print(io, rows[1][j], '\n')
        end
    end
    cols = [j for j in eachindex(head) if !blank[j] && !fixed[j] && j != group_col]
    isempty(cols) && return nothing
    widths = [max(textwidth(head[j]), maximum(r -> textwidth(r[j]), rows)) for j in cols]
    numeric[cols[end]] || (widths[end] = 0) # no trailing padding
    for (i, row) in enumerate(rows)
        if i == 1 || (group_col > 0 && row[group_col] != rows[i - 1][group_col])
            (i > 1 || any(fixed)) && print(io, '\n')
            group_col > 0 && print(io, row[group_col], '\n')
            for (k, j) in enumerate(cols)
                k > 1 && print(io, "  ")
                aligned(io, head[j], widths[k], numeric[j])
            end
            print(io, '\n')
        end
        for (k, j) in enumerate(cols)
            k > 1 && print(io, "  ")
            aligned(io, row[j], widths[k], numeric[j])
        end
        print(io, '\n')
    end
    return nothing
end
