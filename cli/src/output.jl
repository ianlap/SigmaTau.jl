# Hand-written JSON, CSV, and terminal table serializers (trim-safe, zero deps).

const SPEC_TAUS = [1.0, 10.0, 100.0, 1000.0, 1.0e4, 86400.0] # round taus [s] for model ADEV summary
const MASK_TAUS = [10.0^(k / 20) for k in -20:120] # log grid [s] for ITU-T wander masks
const CSV_ANALYZE = "source,quantity,deviation,tau,dev,ci_lower,ci_upper,edf,neff,noise_type"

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

function json_array(io::IO, v::AbstractVector{Float64})
    print(io, '[')
    for i in eachindex(v)
        i > firstindex(v) && print(io, ',')
        json_number(io, v[i])
    end
    print(io, ']')
end

function json_array(io::IO, v::AbstractVector{Int})
    print(io, '[')
    for i in eachindex(v)
        i > firstindex(v) && print(io, ',')
        print(io, v[i])
    end
    print(io, ']')
end

function json_array(io::IO, v::AbstractVector{String})
    print(io, '[')
    for i in eachindex(v)
        i > firstindex(v) && print(io, ',')
        json_string(io, v[i])
    end
    print(io, ']')
end

function json_key(io::IO, key::String, first::Bool=false)
    first || print(io, ',')
    json_string(io, key)
    print(io, ':')
end

json_kv(io::IO, key::String, val::AbstractString, first::Bool=false) = (json_key(io, key, first); json_string(io, val))
json_kv(io::IO, key::String, val::Float64, first::Bool=false) = (json_key(io, key, first); json_number(io, val))
json_kv(io::IO, key::String, val::Int, first::Bool=false) = (json_key(io, key, first); print(io, val))
json_kv(io::IO, key::String, val::Bool, first::Bool=false) = (json_key(io, key, first); json_bool(io, val))
json_kv(io::IO, key::String, val::AbstractVector{Float64}, first::Bool=false) = (json_key(io, key, first); json_array(io, val))
json_kv(io::IO, key::String, val::AbstractVector{Int}, first::Bool=false) = (json_key(io, key, first); json_array(io, val))
json_kv(io::IO, key::String, val::AbstractVector{String}, first::Bool=false) = (json_key(io, key, first); json_array(io, val))
json_null(io::IO, key::String, first::Bool=false) = (json_key(io, key, first); print(io, "null"))

function json_head(io::IO, opts::Options, source::String)
    print(io, '{')
    json_kv(io, "schema_version", SCHEMA_VERSION, true)
    json_kv(io, "sigmatau", SIGMATAU_VERSION)
    json_kv(io, "command", opts.command)
    json_kv(io, "source", source)
end

function write_error_json(io::IO, opts::Options, code::Int, msg::String)
    source = opts.command == "model" ? "model" : !isempty(opts.input) ? opts.input : opts.synth > 0 ? "synthetic" : ""
    json_head(io, opts, source)
    json_kv(io, "error", msg)
    json_kv(io, "exit_code", code)
    print(io, "}\n")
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

function json_record(io::IO, opts::Options, data::PhaseData)
    summary = summarize(data)
    tau0 = Float64(data.tau0)
    print(io, '{')
    json_kv(io, "quantity", quantity(opts), true)
    json_kv(io, "n", summary.n)
    json_kv(io, "tau0", tau0)
    json_kv(io, "span_s", Float64(summary.span))
    json_kv(io, "start", isnan(data.start) ? "" : SigmaTau._iso_text(data.start))
    json_kv(io, "gaps", summary.gaps)
    json_kv(io, "filled", opts.filled)
    json_kv(io, "outliers", length(summary.outliers))
    keep = summary.outliers[1:min(length(summary.outliers), 500)]
    json_kv(io, "outlier_t", Float64[(i - 1) * tau0 for i in keep])
    json_kv(io, "outlier_x", Float64[Float64(data.x[i]) for i in keep])
    json_kv(io, "drift_per_day", Float64(summary.drift_per_day))
    json_kv(io, "removed_offset", opts.removed_offset)
    json_kv(io, "removed_drift_per_day", opts.removed_drift)
    if opts.series > 0
        idx = series_index(data.x, opts.series)
        json_key(io, "series")
        print(io, '{')
        json_kv(io, "t", Float64[(i - 1) * tau0 for i in idx], true)
        json_kv(io, "x", Float64[Float64(data.x[i]) for i in idx])
        print(io, '}')
    end
    print(io, '}')
end

function json_statistics(io::IO, stats, what::String)
    print(io, '{')
    json_kv(io, "quantity", what, true)
    json_kv(io, "n", stats.n)
    json_kv(io, "gaps", stats.gaps)
    json_kv(io, "min", stats.min)
    json_kv(io, "max", stats.max)
    json_kv(io, "mean", stats.mean)
    json_kv(io, "median", stats.median)
    json_kv(io, "std", stats.std)
    json_kv(io, "std_y", stats.std_y)
    json_kv(io, "adev", stats.adev)
    json_kv(io, "noise_type", String(stats.noise))
    print(io, '}')
end

function json_histogram(io::IO, hist)
    print(io, '{')
    json_kv(io, "edges", hist.edges, true)
    json_kv(io, "counts", hist.counts)
    json_kv(io, "n", hist.n)
    json_kv(io, "mean", hist.mean)
    json_kv(io, "std", hist.std)
    print(io, '}')
end

function json_acf(io::IO, opts::Options, rec)
    res = acf_of(opts, rec)
    print(io, '{')
    json_kv(io, "m", res.m, true)
    json_kv(io, "tau", res.tau)
    json_kv(io, "n", res.n)
    json_kv(io, "lag", res.lag)
    json_kv(io, "r", res.r)
    json_kv(io, "alpha", res.alpha)
    json_kv(io, "noise_type", String(res.noise))
    print(io, '}')
end

function json_preprocessing(io::IO, opts::Options)
    json_kv(io, "remove_drift", opts.remove_drift)
    json_kv(io, "fillgaps", opts.fillgaps)
    json_kv(io, "remove_outliers", opts.remove_outliers)
    json_kv(io, "reference_col", opts.reference_col)
    json_key(io, "range")
    print(io, '[')
    json_number(io, opts.range_start)
    print(io, ',')
    json_number(io, opts.range_end)
    print(io, ']')
end

function json_result(io::IO, res::StabilityResult, label::String, axis::String)
    has_ci = !isempty(res.ci)
    has_edf = !isempty(res.edf)
    has_nt = !isempty(res.noise_type)
    print(io, '{')
    json_kv(io, "deviation", String(res.deviation_type), true)
    json_kv(io, "label", label)
    json_kv(io, "axis", axis)
    json_key(io, "points")
    print(io, '[')
    for i in eachindex(res.tau)
        i > 1 && print(io, ',')
        print(io, '{')
        json_kv(io, "tau", res.tau[i], true)
        json_kv(io, "dev", res.dev[i])
        has_ci ? json_kv(io, "ci_lower", res.ci[i].lo) : json_null(io, "ci_lower")
        has_ci ? json_kv(io, "ci_upper", res.ci[i].hi) : json_null(io, "ci_upper")
        has_edf ? json_kv(io, "edf", res.edf[i]) : json_null(io, "edf")
        json_kv(io, "neff", res.neff[i])
        has_nt ? json_kv(io, "noise_type", String(res.noise_type[i])) : json_null(io, "noise_type")
        print(io, '}')
    end
    print(io, "]}")
end

function json_powerlaw(io::IO, opts::Options, data::PhaseData, results::Vector{StabilityResult})
    manual = !isempty(opts.components)
    fits = NoiseFit[]
    h = try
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
            pf = powerlaw_fit(data)
            Dict{Int,Float64}(zip(pf.alphas, pf.h))
        end
    catch err
        err isa ArgumentError || rethrow()
        print(io, '{')
        json_kv(io, "error", error_message(err), true)
        print(io, '}')
        return nothing
    end
    tau0 = data.tau0
    alphas = reverse!(sort!(collect(keys(h)))) # sort!(…; rev) is not trim-safe
    print(io, '{')
    json_kv(io, "deviation", "mhdev", true)
    json_kv(io, "alphas", alphas)
    json_kv(io, "h", Float64[h[a] for a in alphas])
    json_kv(io, "noise_types", String[String(SigmaTau._noise_symbol(a)) for a in alphas])
    json_kv(io, "mode", manual ? "components" : "fit")
    if manual
        fit = fits[1]
        json_key(io, "components")
        print(io, '[')
        for (i, comp) in enumerate(fit.components)
            i > 1 && print(io, ',')
            print(io, '{')
            json_kv(io, "alpha", comp.alpha, true)
            json_kv(io, "h", comp.h)
            json_kv(io, "tau_from", fit.result.tau[first(comp.range)])
            json_kv(io, "tau_to", fit.result.tau[last(comp.range)])
            print(io, '}')
        end
        print(io, ']')
        json_key(io, "residual")
        print(io, '{')
        json_kv(io, "tau", fit.result.tau, true)
        json_kv(io, "dev", Float64[v > 0 ? sqrt(v) : 0.0 for v in noise_residual(fit)])
        print(io, '}')
    end
    json_key(io, "curves")
    print(io, '[')
    emitted = 0
    for res in results
        dev = res.deviation_type
        base = dev === :tdev ? :mdev : dev
        base in SigmaTau.POWERLAW_DEVIATIONS || continue
        curve = powerlaw_sigma(h, res.tau; deviation=base, tau0=tau0)
        dev === :tdev && (curve .*= res.tau ./ sqrt(3.0))
        (emitted += 1) > 1 && print(io, ',')
        print(io, '{')
        json_kv(io, "deviation", String(dev), true)
        json_kv(io, "tau", res.tau)
        json_kv(io, "dev", curve)
        print(io, '}')
    end
    print(io, ']')
    half_span = (length(data.x) - 1) * tau0 / 2
    taus = unique(Float64[max(1, round(Int, t / tau0)) * tau0 for t in SPEC_TAUS])
    filter!(t -> t <= half_span, taus)
    json_key(io, "sigma_at")
    print(io, '{')
    json_kv(io, "tau", taus, true)
    json_kv(io, "adev", powerlaw_sigma(h, taus; deviation=:adev, tau0=tau0))
    print(io, '}')
    model = try
        clock_model(h; tau0=tau0, flicker=false)
    catch e
        e isa ArgumentError || rethrow()
        nothing
    end
    if model === nothing
        json_null(io, "clock_model")
        print(io, '}')
        return nothing
    end
    json_key(io, "clock_model")
    print(io, '{')
    json_kv(io, "R", model.R, true)
    json_kv(io, "q1", model.q1)
    json_kv(io, "q2", model.q2)
    json_kv(io, "q3", model.q3)
    print(io, "}}")
    return nothing
end

mask_names(name::String) = name == "all" ? collect(Symbol, SigmaTau.TELECOM_MASKS) : [Symbol(name)]

function json_masks(io::IO, name::String, results::Vector{StabilityResult})
    print(io, '[')
    for (j, mask) in enumerate(mask_names(name))
        j > 1 && print(io, ',')
        print(io, '{')
        json_kv(io, "name", String(mask), true)
        json_kv(io, "title", SigmaTau._MASKS[mask].title)
        json_kv(io, "source", SigmaTau._MASKS[mask].source)
        json_kv(io, "tau", MASK_TAUS)
        json_kv(io, "mtie", telecom_mask(mask, :mtie, MASK_TAUS))
        json_kv(io, "tdev", telecom_mask(mask, :tdev, MASK_TAUS))
        json_key(io, "checks")
        print(io, '[')
        emitted = 0
        for res in results
            res.deviation_type in (:mtie, :tdev) || continue
            check = mask_check(res, mask)
            (emitted += 1) > 1 && print(io, ',')
            print(io, '{')
            json_kv(io, "deviation", String(res.deviation_type), true)
            json_kv(io, "limit", check.limit)
            json_kv(io, "pass", check.pass)
            json_kv(io, "margin", check.margin)
            print(io, '}')
        end
        print(io, "]}")
    end
    print(io, ']')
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

function json_spectrum(io::IO, sy::SpectralResult, sx::SpectralResult)
    n = min(length(sy.freq), length(sx.freq))
    print(io, '{')
    json_kv(io, "nperseg", sy.nperseg, true)
    json_kv(io, "noverlap", sy.noverlap)
    json_kv(io, "f", view(sx.freq, 2:n))
    json_kv(io, "sy", view(sy.psd, 2:n))
    json_kv(io, "sx", view(sx.psd, 2:n))
    print(io, '}')
end

function json_dynamic(io::IO, res::DynamicStabilityResult, step::Int)
    print(io, '{')
    json_kv(io, "deviation", String(res.deviation_type), true)
    json_kv(io, "window", res.window)
    json_kv(io, "step", step)
    json_kv(io, "t", res.t)
    json_kv(io, "tau", res.tau)
    json_key(io, "dev")
    print(io, '[')
    for i in 1:size(res.dev, 1)
        i > 1 && print(io, ',')
        json_array(io, view(res.dev, i, :))
    end
    print(io, "]}")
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

function block_column(rows::Vector{Vector{String}}, blank::Vector{Bool}, fixed::Vector{Bool}, numeric::Vector{Bool})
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
