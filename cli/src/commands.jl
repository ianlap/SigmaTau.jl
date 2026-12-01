# The analysis commands. Each computes first, then writes CSV or JSON.

source_name(o::Options, data::PhaseData) = o.synth > 0 ? "synthetic" : o.input

function registry_entry(name::Symbol)
    for e in estimators()
        e.name === name && return e
    end
    throw(usage_error("unknown deviation " * String(name)))
end

function need_samples(data::PhaseData, n::Int, what::String)
    N = length(data.x)
    N >= n || throw(CLIError(EXIT_ANALYSIS, what * " needs at least " * string(n) *
                                            " samples; the record has " * string(N)))
end

function elapsed(io::IO, t_start::UInt64)
    json_key(io, "elapsed_ms"); json_number(io, (time_ns() - t_start) / 1e6)
    print(io, "}\n")
end

function run_command(io::IO, err::IO, o::Options, data::PhaseData, t_start::UInt64, args::Vector{String})
    c = o.command
    c == "report"   && return cmd_report(io, o, data, args)
    c == "analyze"  && return cmd_analyze(io, err, o, data, t_start)
    c == "check"    && return cmd_check(io, o, data, t_start)
    c == "spectrum" && return cmd_spectrum(io, o, data, t_start)
    c == "dynamic"  && return cmd_dynamic(io, o, data, t_start)
    c == "cross"    && return cmd_cross(io, o, data, t_start)
    c == "drift"    && return cmd_drift(io, o, data, t_start)
    c == "holdover" && return cmd_holdover(io, o, data, t_start)
    c == "steer"    && return cmd_steer(io, o, data, t_start)
    c == "timescale" && return cmd_timescale(io, o, data, t_start)
    c == "hat"      && return cmd_hat(io, o, data, t_start)
    throw(usage_error("unknown command " * c))
end

# ── check ─────────────────────────────────────────────────────────────────

function cmd_check(io::IO, o::Options, data::PhaseData, t_start::UInt64)
    need_samples(data, 3, "a record")
    # The record as the samples the statistics describe: one concrete type per call.
    described = isempty(o.quantity) ? quantity(o) : o.quantity
    described == "frequency" ? check_samples(io, o, data, FrequencyData(data), t_start) :
                               check_samples(io, o, data, data, t_start)
end

# What the size and the names of a record say about its units. Phase is read
# as seconds and frequency as fractional: the usual slip is a record in
# radians, nanoseconds, hertz or parts per billion that is read as it is.
const UNIT_HINTS = ("rad" => "radians become seconds with --scaling 1/(2π·carrier in Hz)",
                    "ns" => "--scaling 1e-9 reads nanoseconds", "ps" => "--scaling 1e-12 reads picoseconds",
                    "ppb" => "--scaling 1e-9 reads parts per billion", "ppm" => "--scaling 1e-6 reads parts per million",
                    "hz" => "readings in hertz need --scaling 1/(carrier in Hz)")

function unit_warnings(o::Options, data::PhaseData)
    w = String[]
    if o.scaling == 1
        words = String[]
        word = Char[]
        for c in lowercase(basename(o.input) * " " * o.column) * " "
            if isletter(c)
                push!(word, c)
            else
                isempty(word) || push!(words, String(word))
                empty!(word)
            end
        end
        for (name, hint) in UNIT_HINTS
            name in words && push!(w, "the name says " * name * ", but the readings are read as " *
                                      (o.freq ? "fractional frequency" : "seconds") * "; " * hint)
        end
    end
    if o.freq
        top = maximum(abs, filter(isfinite, FrequencyData(data).y); init=0.0)
        top > 1e-3 && push!(w, "the fractional frequency reaches " * string(round(top; sigdigits=3)) *
                               ", far above any clock's; check the units of the readings (--scaling)")
    else
        x = filter(isfinite, data.x)
        span = isempty(x) ? 0.0 : maximum(x) - minimum(x)
        span > 1 && push!(w, "the phase moves by " * string(round(span; sigdigits=3)) *
                             " s over the record; check the units of the readings (--scaling 1e-9 for nanoseconds)")
    end
    return w
end

function check_samples(io::IO, o::Options, data::PhaseData, rec::Union{PhaseData,FrequencyData}, t_start::UInt64)
    src = source_name(o, data)
    st = sample_statistics(rec)
    what = rec isa FrequencyData ? "frequency" : "phase"
    warnings = unit_warnings(o, data)
    isempty(warnings) || (o.note = "warning: " * join(warnings, "\nsigmatau: warning: "))
    if o.format == "json"
        json_head(io, o, src)
        json_key(io, "record"); json_record(io, o, data)
        json_key(io, "warnings"); print(io, '[')
        for (k, m) in enumerate(warnings)
            k > 1 && print(io, ',')
            json_string(io, m)
        end
        print(io, ']')
        json_key(io, "analysis"); print(io, '{')
        json_key(io, "quantity", true); json_string(io, quantity(o))
        json_preprocessing(io, o); print(io, '}')
        json_key(io, "statistics"); json_statistics(io, st, what)
        o.histogram && (json_key(io, "histogram"); json_histogram(io, histogram_of(o, rec)))
        o.acf && (json_key(io, "acf"); json_acf(io, o, rec))
        return elapsed(io, t_start)
    end
    if o.histogram
        h = histogram_of(o, rec)
        print(io, "bin_lower,bin_upper,count\n")
        for k in eachindex(h.counts)
            csv_number(io, h.edges[k]); print(io, ','); csv_number(io, h.edges[k+1])
            print(io, ','); print(io, h.counts[k]); print(io, '\n')
        end
        return nothing
    elseif o.acf
        a = acf_of(o, rec)
        print(io, "lag,tau,acf\n")
        for k in eachindex(a.lag)
            print(io, a.lag[k]); print(io, ','); csv_number(io, a.lag[k] * a.tau)
            print(io, ','); csv_number(io, a.r[k]); print(io, '\n')
        end
        return nothing
    end
    s = summarize(data)
    print(io, "source,quantity,n,tau0,span_s,gaps,filled,outliers,drift_per_day,")
    print(io, "statistics_of,min,max,mean,median,std,std_y,adev,noise_type\n")
    csv_field(io, src); print(io, ','); print(io, quantity(o)); print(io, ',')
    print(io, s.n); print(io, ','); csv_number(io, Float64(s.tau0)); print(io, ',')
    csv_number(io, Float64(s.span)); print(io, ','); print(io, s.gaps); print(io, ','); print(io, o.filled); print(io, ',')
    print(io, length(s.outliers)); print(io, ','); csv_number(io, Float64(s.drift_per_day))
    print(io, ','); print(io, what)
    for v in (st.min, st.max, st.mean, st.median, st.std, st.std_y, st.adev)
        print(io, ','); csv_number(io, v)
    end
    print(io, ','); print(io, String(st.noise)); print(io, '\n')
end

# --bins, or the library's Scott's rule.
histogram_of(o::Options, rec) = o.bins > 0 ? sample_histogram(rec; bins=o.bins) : sample_histogram(rec)

# --lags, or half the series up to 1000 lags. A record the autocorrelation
# cannot take (gaps, too few points at --m) is a CLI error.
function acf_of(o::Options, rec)
    m = isempty(o.m) ? 1 : o.m[1]
    n = rec isa FrequencyData ? length(rec.y) ÷ m : cld(length(rec.x), m)
    lags = o.lags >= 0 ? o.lags : min(n ÷ 2, 1000)
    try
        return acf(rec; m=m, lags=lags)
    catch err
        err isa ArgumentError || rethrow()
        throw(CLIError(EXIT_ANALYSIS, replace(error_message(err), "lags must" => "--lags must")))
    end
end

# ── analyze ───────────────────────────────────────────────────────────────

# One method instance per type of `bias` and `noise`: under --trim=safe the
# keyword call needs concrete ones.
run_deviation(d::Symbol, data, ms::Vector{Int}, o::Options, bias::Union{Bool,Symbol}, noise) =
    deviation(d, data, ms; ci=o.ci, confidence=o.confidence, correct_bias=bias, noise=noise)

# --dead-time: the ADEV of the readings over √(B2·B3) for the stated noise,
# as `adev(::FrequencyData; dead_time)` gives it.
function dead_time_adev(data::PhaseData, ms::Vector{Int}, o::Options)
    o.freq || throw(usage_error("--dead-time applies to frequency readings; phase samples have no dead time"))
    noise = Symbol(o.noise)
    return SigmaTau._dead_time_scaled(run_deviation(:adev, data, ms, o, false, noise), ms, o.dead_time, noise)
end

function analysis_results(o::Options, data::PhaseData)
    need_samples(data, 8, "the analysis")
    o.tau_min > o.tau_max && throw(usage_error("--tau-min is above --tau-max"))
    N = length(data.x)
    mode = tau_mode(o.grid)
    results = StabilityResult[]
    fit = o.noise == "fit" ? powerlaw_fit(data) : nothing
    # Allow for rounding at the edges of the grid. An omitted bound is NaN,
    # so only a comparison strictly outside the bounds excludes a point.
    tau_min = o.tau_min * (1 - 1e-9)
    tau_max = o.tau_max * (1 + 1e-9)
    for d in o.devs
        ms = isempty(o.m) ? tau_values(mode, N, d) : o.m
        ms = filter(ms) do m
            tau = m * data.tau0
            return !(tau < tau_min || tau > tau_max)
        end
        isempty(ms) && continue

        result = if o.dead_time != 0
            dead_time_adev(data, ms, o)
        elseif fit === nothing
            run_deviation(d, data, ms, o, correct_bias(o), Symbol(o.noise))
        else
            run_deviation(d, data, ms, o, correct_bias(o), fit)
        end
        push!(results, result)
    end
    isempty(results) && !(isnan(o.tau_min) && isnan(o.tau_max)) &&
        throw(CLIError(EXIT_ANALYSIS, "no averaging time of the grid lies within --tau-min and --tau-max"))
    return results
end

function cmd_analyze(io::IO, err::IO, o::Options, data::PhaseData, t_start::UInt64)
    results = analysis_results(o, data)
    N = length(data.x)
    src = source_name(o, data)
    if o.format != "json"
        print(io, CSV_ANALYZE); print(io, '\n')
        for r in results
            csv_result(io, src, quantity(o), r)
        end
        isempty(o.mask) || o.quiet || mask_verdicts(err, o.mask, results)
        return nothing
    end
    json_head(io, o, src)
    json_key(io, "record"); json_record(io, o, data)
    json_key(io, "analysis"); print(io, '{')
    json_key(io, "quantity", true); json_string(io, quantity(o))
    json_key(io, "tau0"); json_number(io, Float64(data.tau0))
    json_key(io, "n"); print(io, N)
    json_key(io, "tau_mode"); json_string(io, isempty(o.m) ? o.grid : "m")
    isempty(o.m) || (json_key(io, "m"); json_array(io, o.m))
    json_key(io, "tau_min"); json_number(io, o.tau_min)
    json_key(io, "tau_max"); json_number(io, o.tau_max)
    json_key(io, "ci"); json_bool(io, o.ci)
    json_key(io, "confidence"); o.ci ? json_number(io, o.confidence) : print(io, "null")
    json_key(io, "bias_correction"); json_string(io, o.bias)
    json_key(io, "noise"); json_string(io, o.noise)
    o.dead_time == 0 || (json_key(io, "dead_time"); json_number(io, o.dead_time))
    json_key(io, "deviations"); json_array(io, String[String(d) for d in o.devs])
    json_preprocessing(io, o)
    print(io, '}')
    json_key(io, "results"); print(io, '[')
    for (k, r) in enumerate(results)
        k > 1 && print(io, ',')
        e = registry_entry(r.deviation_type)
        json_result(io, r, e.label, String(e.axis))
    end
    print(io, ']')
    if o.spectrum
        json_key(io, "spectrum")
        if any(isnan, data.x)
            # The estimators skip gaps; the spectrum cannot, so it is left out.
            print(io, '{'); json_key(io, "error", true); json_string(io, "the spectrum needs a record without gaps"); print(io, '}')
        else
            sy, sx = spectra(o, data)
            json_spectrum(io, sy, sx)
        end
    end
    o.fit && (json_key(io, "powerlaw"); json_powerlaw(io, o, data, results))
    isempty(o.mask) || (json_key(io, "masks"); json_masks(io, o.mask, results))
    return elapsed(io, t_start)
end

# ── spectrum ──────────────────────────────────────────────────────────────

function spectra(o::Options, data::PhaseData)
    need_samples(data, 16, "the spectrum")
    any(isnan, data.x) &&
        throw(CLIError(EXIT_ANALYSIS, "the spectrum needs a record without gaps; fill them with --fill-gaps"))
    N = length(data.x)
    # One segment length for both spectra, from the phase record's length (the
    # library's own default for psd_y counts the N − 1 frequency samples), cut
    # to those N − 1 samples.
    np = min(o.nperseg > 0 ? o.nperseg : SigmaTau._default_nperseg(N), N - 1)
    return psd_y(data; nperseg=np), psd_x(data; nperseg=np)
end

function cmd_spectrum(io::IO, o::Options, data::PhaseData, t_start::UInt64)
    sy, sx = spectra(o, data)
    if o.format != "json"
        print(io, "f,sy,sx\n")
        for i in 2:min(length(sy.freq), length(sx.freq))
            csv_number(io, sx.freq[i]); print(io, ',')
            csv_number(io, sy.psd[i]); print(io, ',')
            csv_number(io, sx.psd[i]); print(io, '\n')
        end
        return nothing
    end
    json_head(io, o, source_name(o, data))
    json_key(io, "record"); json_record(io, o, data)
    json_key(io, "analysis"); print(io, '{')
    json_key(io, "quantity", true); json_string(io, quantity(o))
    json_key(io, "taper"); json_string(io, "hann")
    json_preprocessing(io, o); print(io, '}')
    json_key(io, "spectrum"); json_spectrum(io, sy, sx)
    return elapsed(io, t_start)
end

# ── dynamic ───────────────────────────────────────────────────────────────

function cmd_dynamic(io::IO, o::Options, data::PhaseData, t_start::UInt64)
    need_samples(data, 16, "a dynamic deviation")
    any(isnan, data.x) &&
        throw(CLIError(EXIT_ANALYSIS, "a dynamic deviation needs a record without gaps; fill them with --fill-gaps"))
    N = length(data.x)
    w = o.window > 0 ? min(o.window, N) : SigmaTau._default_window(N)
    st = o.step > 0 ? o.step : max(w ÷ 2, 1)
    hd = o.dev == "dhdev"
    # The smallest window with one τ: N_w − 2m ≥ 2 (DADEV), N_w − 3m ≥ 2 (DHDEV).
    w >= 4 + hd || throw(usage_error("--window must be $(4 + hd) or more for $(o.dev), got $w"))
    ms = tau_values(tau_mode(o.grid), w, hd ? :hdev : :adev)
    isempty(ms) && throw(CLIError(EXIT_ANALYSIS, "the window is too short for any τ"))
    r = hd ? dhdev(data, ms; window=w, step=st) : dadev(data, ms; window=w, step=st)
    # Window centers in the whole record's time, not the range's.
    r.t .+= range_offset(o, Float64(data.tau0))
    if o.format != "json"
        print(io, "t,tau,dev\n")
        for i in eachindex(r.t), j in eachindex(r.tau)
            csv_number(io, r.t[i]); print(io, ',')
            csv_number(io, r.tau[j]); print(io, ',')
            csv_number(io, r.dev[i, j]); print(io, '\n')
        end
        return nothing
    end
    json_head(io, o, source_name(o, data))
    json_key(io, "record"); json_record(io, o, data)
    json_key(io, "analysis"); print(io, '{')
    json_key(io, "quantity", true); json_string(io, quantity(o))
    json_key(io, "tau_mode"); json_string(io, o.grid)
    json_preprocessing(io, o); print(io, '}')
    json_key(io, "dynamic"); json_dynamic(io, r, st)
    return elapsed(io, t_start)
end

# ── cross ─────────────────────────────────────────────────────────────────

# The second channel: FILE2 read like FILE, or the second --column of FILE.
# Returns it with what its preparation filled and removed (in the order of
# Options' filled, removed_offset and removed_drift).
function second_channel(o::Options)
    # The primary record's settings, drift fit and filled count stay as they were.
    first, col, measured, offset, drift, filled = o.input, o.value_col, o.measured, o.removed_offset, o.removed_drift, o.filled
    isempty(o.with) ? (o.value_col = o.value_cols[2]) : (o.input = o.with)
    o.measured = falses(0)
    try
        b = load_record(o)
        return b, (o.filled, o.removed_offset, o.removed_drift)
    catch e
        e isa CLIError && rethrow()
        throw(CLIError(EXIT_INPUT, (isempty(o.with) ? "column " * string(o.value_col) : "--with " * o.with) * ": " * error_message(e)))
    finally
        o.input, o.value_col, o.measured, o.removed_offset, o.removed_drift, o.filled = first, col, measured, offset, drift, filled
    end
end

function cmd_cross(io::IO, o::Options, a::PhaseData, t_start::UInt64)
    b, prepared_b = second_channel(o)
    need_samples(a, 16, "a cross analysis")
    length(a.x) == length(b.x) && a.tau0 == b.tau0 ||
        throw(CLIError(EXIT_INPUT, "the two channels differ in length or τ₀"))
    (any(isnan, a.x) || any(isnan, b.x)) &&
        throw(CLIError(EXIT_ANALYSIS, "cross analysis needs records without gaps; fill them with --fill-gaps"))
    N = length(a.x)
    ms = isempty(o.m) ? tau_values(tau_mode(o.grid), N, :adev) : o.m
    r = cross_adev(a, b, ms)
    np = o.nperseg > 0 ? min(o.nperseg, N - 1) : SigmaTau._default_nperseg(N - 1)
    s = cross_psd_y(a, b; nperseg=np)
    if o.format != "json"
        print(io, "tau,covar,dev,uncertainty,dev_a,dev_b,neff\n")
        for i in eachindex(r.tau)
            csv_number(io, r.tau[i]); print(io, ',')
            csv_number(io, r.covar[i]); print(io, ',')
            csv_number(io, r.dev[i]); print(io, ',')
            csv_number(io, r.uncertainty[i]); print(io, ',')
            csv_number(io, r.dev_a[i]); print(io, ',')
            csv_number(io, r.dev_b[i]); print(io, ',')
            print(io, r.neff[i]); print(io, '\n')
        end
        return nothing
    end
    json_head(io, o, o.input)
    isempty(o.with) ? (json_key(io, "value_cols"); json_array(io, o.value_cols)) : (json_key(io, "with"); json_string(io, o.with))
    json_key(io, "record"); json_record(io, o, a)
    a_prepared = (o.filled, o.removed_offset, o.removed_drift)
    o.filled, o.removed_offset, o.removed_drift = prepared_b
    json_key(io, "record_b"); json_record(io, o, b)
    o.filled, o.removed_offset, o.removed_drift = a_prepared
    json_key(io, "cross_adev"); print(io, '{')
    json_key(io, "tau", true); json_array(io, r.tau)
    json_key(io, "covar"); json_array(io, r.covar)
    json_key(io, "dev"); json_array(io, r.dev)
    json_key(io, "uncertainty"); json_array(io, r.uncertainty)
    json_key(io, "dev_a"); json_array(io, r.dev_a)
    json_key(io, "dev_b"); json_array(io, r.dev_b)
    json_key(io, "neff"); json_array(io, r.neff)
    print(io, '}')
    json_key(io, "cross_spectrum"); print(io, '{')
    json_key(io, "nperseg", true); print(io, s.nperseg)
    json_key(io, "nseg"); print(io, s.nseg)
    json_key(io, "f"); json_array(io, view(s.freq, 2:length(s.freq)))
    json_key(io, "sy"); json_array(io, view(s.psd, 2:length(s.freq)))
    json_key(io, "floor"); json_array(io, view(s.floor, 2:length(s.freq)))
    json_key(io, "sy_a"); json_array(io, view(s.psd_a, 2:length(s.freq)))
    json_key(io, "sy_b"); json_array(io, view(s.psd_b, 2:length(s.freq)))
    print(io, '}')
    return elapsed(io, t_start)
end

# ── drift ─────────────────────────────────────────────────────────────────

const CSV_DRIFT = "source,quantity,model,method,a,a_err,b,b_err,c,c_err,drift_per_day,drift_per_day_err,rms,n"

function cmd_drift(io::IO, o::Options, data::PhaseData, t_start::UInt64)
    need_samples(data, 3, "a drift fit")   # drift_fit checks each model's own minimum
    f = drift_fit(data; model=Symbol(o.model), method=Symbol(o.method))
    src = source_name(o, data)
    n = count(isfinite, f.y)
    if o.format != "json"
        print(io, CSV_DRIFT); print(io, '\n')
        csv_field(io, src); print(io, ','); print(io, quantity(o)); print(io, ','); print(io, o.model)
        print(io, ','); print(io, o.method)
        for k in 1:3
            print(io, ','); k <= length(f.coef) && csv_number(io, f.coef[k])
            print(io, ','); k <= length(f.coef) && csv_number(io, f.stderr[k])
        end
        print(io, ','); csv_number(io, f.rate); print(io, ','); csv_number(io, f.rate_stderr)
        print(io, ','); csv_number(io, f.rms); print(io, ','); print(io, n); print(io, '\n')
        return nothing
    end
    json_head(io, o, src)
    json_key(io, "record"); json_record(io, o, data)
    json_key(io, "analysis"); print(io, '{')
    json_key(io, "quantity", true); json_string(io, quantity(o))
    json_key(io, "model"); json_string(io, o.model)
    json_key(io, "method"); json_string(io, o.method)
    json_preprocessing(io, o); print(io, '}')
    json_key(io, "drift"); print(io, '{')
    json_key(io, "model", true); json_string(io, o.model)
    json_key(io, "method"); json_string(io, o.method)
    json_key(io, "coef"); json_array(io, f.coef)
    json_key(io, "stderr"); json_array(io, f.stderr)
    json_key(io, "drift_per_day"); json_number(io, f.rate)
    json_key(io, "drift_per_day_err"); json_number(io, f.rate_stderr)
    json_key(io, "rms"); json_number(io, f.rms)
    json_key(io, "n"); print(io, n)
    if o.series > 0
        idx = collect(1:max(1, cld(length(f.t), o.series)):length(f.t))
        json_key(io, "series"); print(io, '{')
        json_key(io, "t", true); json_array(io, f.t[idx])
        json_key(io, "y"); json_array(io, f.y[idx])
        json_key(io, "fit"); json_array(io, f.fit[idx])
        print(io, '}')
    end
    print(io, '}')
    return elapsed(io, t_start)
end

# ── holdover ──────────────────────────────────────────────────────────────

const CSV_HOLDOVER = "source,train,tau,rms,quantile,worst,mean,n,limit,time_to_limit,claimed"

# The error the power-law model fitted to the record predicts for the same
# test, and each noise type's share of its variance.
function json_holdover_fit(io::IO, data::PhaseData, h::HoldoverResult)
    p = try
        pf = powerlaw_fit(data)
        hα, τ₀, limit = Dict{Int,Float64}(zip(pf.alphas, pf.h)), Float64(data.tau0), isnan(h.limit) ? nothing : h.limit
        h.grow > 0 ? holdover(hα; tau0=τ₀, grow=h.grow, tau=h.tau, drift=h.drift, anchor=h.anchor, limit, confidence=h.confidence) :
                     holdover(hα; tau0=τ₀, train=h.train, tau=h.tau, drift=h.drift, anchor=h.anchor, limit, confidence=h.confidence)
    catch err
        err isa ArgumentError || rethrow()
        print(io, '{'); json_key(io, "error", true); json_string(io, error_message(err)); print(io, '}')
        return nothing
    end
    print(io, '{')
    json_key(io, "alphas", true); json_array(io, p.alphas)
    json_key(io, "noise_types"); json_array(io, String[String(SigmaTau._noise_symbol(a)) for a in p.alphas])
    json_key(io, "sigma"); json_array(io, p.sigma)
    json_key(io, "quantile"); json_array(io, p.quantile)
    json_key(io, "budget"); print(io, '[')
    for j in eachindex(p.alphas)
        j > 1 && print(io, ',')
        json_array(io, p.budget[:, j])
    end
    print(io, ']')
    json_key(io, "time_to_limit"); json_number(io, p.time_to_limit)
    print(io, '}')
    return nothing
end

# The error of the same extrapolation made from τ-averages of the phase, two
# for a line and three for a parabola: √6 TDEV and √20 HTDEV by definition.
# NaN past the τ the record gives them.
function holdover_reference(data::PhaseData, h::HoldoverResult)
    ms = Int[round(Int, t / data.tau0) for t in h.tau]
    return h.drift ? sqrt(20.0) .* htdev(data, ms; ci=false).dev : sqrt(6.0) .* tdev(data, ms; ci=false).dev
end

# The model's five power-law terms are fitted to MHDEV at the octaves m = 1 to
# 16, and the point at m = 16 needs 4m + 1 samples.
const KALMAN_MIN_TRAIN = 65

# The clock model of a Kalman predictor: the power-law fit to the first
# training stretch alone, so no trial is predicted with noise levels learned
# from the readings it is compared with. Flicker the fit finds is kept, as
# Markov states out to the record's span: without it the filter of a flicker
# FM clock claims a tenth of the error it makes.
# Returned with the longest τ of that fit: beyond it the model, and with it
# the error the filter claims, is an extrapolation.
function holdover_model(data::PhaseData, train::Float64, drift::Bool)
    τ₀ = Float64(data.tau0)
    b = min(SigmaTau._whole_samples(train, τ₀, "train"), length(data.x))
    b >= KALMAN_MIN_TRAIN || throw(CLIError(EXIT_ANALYSIS, "the clock model needs a training stretch of " *
        string(KALMAN_MIN_TRAIN) * " samples or more; this one has " * string(b) *
        " (--train sets it, by default a quarter of the record)"))
    pf = powerlaw_fit(PhaseData(data.x[1:b], data.tau0))
    return clock_model(Dict{Int,Float64}(zip(pf.alphas, pf.h)); tau0=τ₀, drift, tau_max=length(data.x) * τ₀), maximum(pf.x)
end

function cmd_holdover(io::IO, o::Options, data::PhaseData, t_start::UInt64)
    need_samples(data, 16, "a holdover test")
    τ₀ = Float64(data.tau0)
    train = isnan(o.train) ? (length(data.x) ÷ 4) * τ₀ : o.train
    limit = isnan(o.limit) ? nothing : o.limit
    tau = isempty(o.taus) ? nothing : o.taus
    fitted = o.kalman ? holdover_model(data, train, o.fit_drift) : nothing
    model = fitted === nothing ? nothing : fitted[1]
    # One call per predictor and kind of stretch: the trimmed build resolves each on its own.
    h = model !== nothing ? holdover(data, model; train, tau, limit, confidence=o.confidence) :
        o.grow > 0 ? holdover(data; grow=o.grow, tau, drift=o.fit_drift, anchor=o.anchor, limit, confidence=o.confidence) :
                     holdover(data; train, tau, drift=o.fit_drift, anchor=o.anchor, limit, confidence=o.confidence)
    src = source_name(o, data)
    if o.format != "json"
        print(io, CSV_HOLDOVER); print(io, '\n')
        for i in eachindex(h.tau)
            csv_field(io, src); print(io, ','); csv_number(io, h.grow > 0 ? h.grow * h.tau[i] : h.train); print(io, ',')
            csv_number(io, h.tau[i]); print(io, ','); csv_number(io, h.rms[i]); print(io, ',')
            csv_number(io, h.quantile[i]); print(io, ','); csv_number(io, h.worst[i]); print(io, ',')
            csv_number(io, h.mean[i]); print(io, ','); print(io, h.n[i]); print(io, ',')
            csv_number(io, h.limit); print(io, ','); csv_number(io, h.time_to_limit); print(io, ',')
            model === nothing || csv_number(io, h.claimed[i]); print(io, '\n')
        end
        return nothing
    end
    json_head(io, o, src)
    json_key(io, "record"); json_record(io, o, data)
    json_key(io, "analysis"); print(io, '{')
    json_key(io, "quantity", true); json_string(io, quantity(o))
    json_preprocessing(io, o); print(io, '}')
    json_key(io, "holdover"); print(io, '{')
    json_key(io, "train", true); json_number(io, h.train)
    json_key(io, "grow"); print(io, h.grow)
    json_key(io, "drift"); json_bool(io, h.drift)
    json_key(io, "anchor"); json_bool(io, h.anchor)
    json_key(io, "confidence"); json_number(io, h.confidence)
    json_key(io, "tau"); json_array(io, h.tau)
    json_key(io, "rms"); json_array(io, h.rms)
    json_key(io, "quantile"); json_array(io, h.quantile)
    json_key(io, "worst"); json_array(io, h.worst)
    json_key(io, "mean"); json_array(io, h.mean)
    json_key(io, "n"); json_array(io, h.n)
    json_key(io, "reference"); json_array(io, holdover_reference(data, h))
    json_key(io, "limit"); json_number(io, h.limit)
    json_key(io, "time_to_limit"); json_number(io, h.time_to_limit)
    o.fit && (json_key(io, "predicted"); json_holdover_fit(io, data, h))
    if model !== nothing
        json_key(io, "claimed"); json_array(io, h.claimed)
        json_key(io, "model"); json_clock_model(io, model)
        json_key(io, "fit_tau_max"); json_number(io, fitted[2])
    end
    print(io, '}')
    return elapsed(io, t_start)
end

# ── model ─────────────────────────────────────────────────────────────────

# σ(τ) the --clock-model clocks predict (MDEV, ADEV, MHDEV) at the τ of an N = --synth record.
function run_model(io::IO, o::Options)
    tau0 = isnan(o.tau0) ? 1.0 : o.tau0
    ms = tau_values(tau_mode(o.grid), o.synth, :mdev)
    tau = tau0 .* ms
    json_head(io, o, "model")
    json_key(io, "model"); print(io, '{')
    json_key(io, "tau0", true); json_number(io, tau0)
    json_key(io, "n"); print(io, o.synth)
    json_key(io, "tau"); json_array(io, tau)
    json_key(io, "clocks"); print(io, '[')
    for (i, (R, q1, q2, q3)) in enumerate(o.models)
        i > 1 && print(io, ',')
        m = ClockModel(; tau0, R, q1, q2, q3)
        print(io, '{')
        # Random-run FM (q3) diverges in ADEV and MDEV; only the Hadamard family converges.
        for (j, d) in enumerate((:mdev, :adev, :mhdev))
            json_key(io, String(d), j == 1)
            q3 > 0 && d !== :mhdev ? print(io, "null") : json_array(io, powerlaw_sigma(m, tau; deviation=d))
        end
        print(io, '}')
    end
    print(io, "]}}\n")
    return nothing
end

# ── phasenoise ────────────────────────────────────────────────────────────

const CSV_PHASENOISE = "source,deviation,tau,dev,below,above"

# The frequency column and the --column column of the spectrum table.
function read_spectrum(o::Options)
    isfile(o.input) || throw(CLIError(EXIT_INPUT, "no such file: " * o.input))
    cols = try
        o.delim == '\0' ? SigmaTau._read_cols(o.input, o.header, nothing, [1, o.value_col])[1] :
                          SigmaTau._read_cols(o.input, o.header, o.delim, [1, o.value_col])[1]
    catch e
        e isa ArgumentError || rethrow()
        throw(CLIError(EXIT_INPUT, error_message(e) * "; skip the lines of a heading with --header N"))
    end
    return cols[1], cols[2]
end

# 1, 2 and 5 in each decade from 1/f_h to 0.1/f₁: from the shortest τ the
# band resolves to where the noise below it starts to count.
function phasenoise_taus(f1::Float64, fh::Float64)
    taus = Float64[]
    for k in floor(Int, log10(1 / fh)):ceil(Int, log10(0.1 / f1)), m in (1.0, 2.0, 5.0)
        t = m * exp10(k)
        1 / fh <= t * (1 + 1e-9) && t <= 0.1 / f1 * (1 + 1e-9) && push!(taus, t)
    end
    return taus
end

# σ(τ) from a table of ℒ(f), or of S_φ, S_x or S_y: no record is read.
function run_phasenoise(io::IO, o::Options, t_start::UInt64)
    f, S = read_spectrum(o)
    q = Symbol(o.density)
    ν₀ = isnan(o.carrier) ? 1.0 : o.carrier    # S_x and S_y take no carrier
    band = isempty(o.band) ? spectrum_sigma(f, S, Float64[]; quantity=q, f_carrier=ν₀).band : (o.band[1], o.band[2])
    taus = isempty(o.taus) ? phasenoise_taus(band[1], band[2]) : o.taus
    isempty(taus) && throw(CLIError(EXIT_ANALYSIS, "the band spans less than a decade; give the averaging times with --tau"))
    devs, below, above = Vector{Float64}[], Vector{Float64}[], Vector{Float64}[]
    for d in o.devs
        r = spectrum_sigma(f, S, taus; quantity=q, f_carrier=ν₀, deviation=d === :tdev ? :mdev : d, band=band)
        push!(devs, d === :tdev ? r.dev .* taus ./ sqrt(3.0) : r.dev)
        push!(below, r.below); push!(above, r.above)
    end
    if o.format != "json"
        print(io, CSV_PHASENOISE); print(io, '\n')
        for (j, d) in enumerate(o.devs), i in eachindex(taus)
            csv_field(io, o.input); print(io, ','); print(io, String(d)); print(io, ',')
            csv_number(io, taus[i]); print(io, ','); csv_number(io, devs[j][i]); print(io, ',')
            csv_number(io, below[j][i]); print(io, ','); csv_number(io, above[j][i]); print(io, '\n')
        end
        return nothing
    end
    json_head(io, o, o.input)
    json_key(io, "spectrum"); print(io, '{')
    json_key(io, "quantity", true); json_string(io, o.density)
    json_key(io, "carrier"); json_number(io, o.carrier)
    json_key(io, "n"); print(io, length(f))
    json_key(io, "band"); json_array(io, Float64[band[1], band[2]])
    json_key(io, "f"); json_array(io, f)
    json_key(io, "value"); json_array(io, S)
    print(io, '}')
    json_key(io, "results"); print(io, '[')
    for (j, d) in enumerate(o.devs)
        j > 1 && print(io, ',')
        print(io, '{')
        json_key(io, "deviation", true); json_string(io, String(d))
        json_key(io, "tau"); json_array(io, taus)
        json_key(io, "dev"); json_array(io, devs[j])
        json_key(io, "below"); json_array(io, below[j])
        json_key(io, "above"); json_array(io, above[j])
        print(io, '}')
    end
    print(io, ']')
    return elapsed(io, t_start)
end

# ── steer ─────────────────────────────────────────────────────────────────

const CSV_STEER = "source,tau,free,steered,predicted"

# The steady state the clock model predicts for the loop, or why there is none.
function steer_prediction(model::ClockModel, g::SteeringGains, tau::Vector{Float64})
    return try
        steer(model, g; tau, readings=true)
    catch err
        err isa ArgumentError || rethrow()
        error_message(err)
    end
end

function rms_finite(v::AbstractVector{Float64})
    s, n = 0.0, 0
    for x in v
        isnan(x) && continue
        s += abs2(x); n += 1
    end
    return n == 0 ? NaN : sqrt(s / n)
end

function json_clock_model(io::IO, m::ClockModel)
    print(io, '{')
    json_key(io, "R", true); json_number(io, m.R)
    json_key(io, "q1"); json_number(io, m.q1)
    json_key(io, "q2"); json_number(io, m.q2)
    json_key(io, "q3"); json_number(io, m.q3)
    json_key(io, "flicker_fm"); json_number(io, m.flicker_fm)
    json_key(io, "flicker_pm"); json_number(io, m.flicker_pm)
    print(io, '}')
end

# The record is the free-running clock against its reference. The clock model
# is fitted to the first training stretch alone, as for the Kalman holdover
# test; the loop runs over the whole record and every result is taken from
# the end of that stretch on.
function cmd_steer(io::IO, o::Options, data::PhaseData, t_start::UInt64)
    need_samples(data, KALMAN_MIN_TRAIN + 16, "a steering replay")   # a stretch to fit, 16 samples after it
    τ₀, N = Float64(data.tau0), length(data.x)
    train = isnan(o.train) ? (N ÷ 4) * τ₀ : o.train
    b = SigmaTau._whole_samples(train, τ₀, "train")
    b <= N - 16 || throw(CLIError(EXIT_ANALYSIS, "steer: the training stretch must leave 16 samples after its end"))
    interval = isnan(o.interval) ? τ₀ : o.interval
    g = isempty(o.cost) ? steering_gains(o.time_constant, interval; integral=o.integral) :
        lqg_gains(interval; phase=o.cost[1], frequency=o.cost[2], steer=o.cost[3])
    model = holdover_model(data, train, o.fit_drift)[1]
    r = steer(data, model, g)
    free = PhaseData(Float64[Float64(x) for x in view(data.x, b+1:N)], τ₀)
    steered = PhaseData(r.steered.x[b+1:N], τ₀)
    ms = isempty(o.m) ? tau_values(tau_mode(o.grid), N - b, :adev) : o.m
    σfree, σsteered = adev(free, ms; ci=false), adev(steered, ms; ci=false)
    p = steer_prediction(model, g, Float64[m * τ₀ for m in ms])
    src = source_name(o, data)
    if o.format != "json"
        print(io, CSV_STEER); print(io, '\n')
        for i in eachindex(ms)
            csv_field(io, src); print(io, ','); csv_number(io, σfree.tau[i]); print(io, ',')
            csv_number(io, σfree.dev[i]); print(io, ','); csv_number(io, σsteered.dev[i]); print(io, ',')
            p isa SteeringPrediction && csv_number(io, p.adev[i]); print(io, '\n')
        end
        return nothing
    end
    poles = steering_poles(g)
    n = round(Int, interval / τ₀)
    json_head(io, o, src)
    json_key(io, "record"); json_record(io, o, data)
    json_key(io, "analysis"); print(io, '{')
    json_key(io, "quantity", true); json_string(io, quantity(o))
    json_preprocessing(io, o); print(io, '}')
    json_key(io, "steer"); print(io, '{')
    json_key(io, "train", true); json_number(io, train)
    json_key(io, "interval"); json_number(io, interval)
    json_key(io, "gains"); print(io, '{')
    json_key(io, "phase", true); json_number(io, g.phase)
    json_key(io, "frequency"); json_number(io, g.frequency)
    json_key(io, "integral"); json_number(io, g.integral)
    print(io, '}')
    json_key(io, "time_constants"); json_array(io, poles.time_constants)
    json_key(io, "frequencies"); json_array(io, poles.frequencies)
    json_key(io, "drift"); json_bool(io, model.drift)
    json_key(io, "model"); json_clock_model(io, model)
    json_key(io, "tau"); json_array(io, σfree.tau)
    json_key(io, "free"); json_array(io, σfree.dev)
    json_key(io, "steered"); json_array(io, σsteered.dev)
    json_key(io, "phase_rms"); json_number(io, rms_finite(steered.x))
    json_key(io, "steers_rms"); json_number(io, rms_finite(r.steers[(b ÷ n + 1) * n:n:N]))
    json_key(io, "predicted"); print(io, '{')
    if p isa SteeringPrediction
        json_key(io, "phase", true); json_number(io, p.phase)
        json_key(io, "frequency"); json_number(io, p.frequency)
        json_key(io, "steers"); json_number(io, p.steers)
        json_key(io, "adev"); json_array(io, p.adev)
    else
        json_key(io, "error", true); json_string(io, p)
    end
    print(io, '}')
    if o.series > 0
        idx = series_index(r.steered.x, o.series)
        json_key(io, "series"); print(io, '{')
        json_key(io, "t", true); json_array(io, Float64[(i - 1) * τ₀ for i in idx])
        json_key(io, "steered"); json_array(io, r.steered.x[idx])
        json_key(io, "correction"); json_array(io, r.correction[idx])
        print(io, '}')
    end
    print(io, '}')
    return elapsed(io, t_start)
end

# ── timescale ─────────────────────────────────────────────────────────────

# The models of the simulated clocks: those of --clock-model, or white +
# random-walk FM clocks (four unless --clocks says otherwise), each a factor
# of two above the last in level.
function synth_models(o::Options)
    tau0 = isnan(o.tau0) ? 1.0 : o.tau0
    ms = if isempty(o.models)
        [ClockModel(; tau0, q1=1e-24 * 4.0^j, q2=1e-30 * 4.0^j) for j in 0:(o.clocks > 0 ? o.clocks : 4) - 1]
    else
        [ClockModel(; tau0, R, q1, q2, q3) for (R, q1, q2, q3) in o.models]
    end
    length(ms) >= 2 || throw(usage_error("a time scale needs two or more clocks: --clocks 2 or more, " *
                                         "or --clock-model once per clock"))
    return ms
end

# The simulated clocks, read against a perfect reference.
function synth_ensemble(o::Options)
    cc, _ = simulate_ensemble(synth_models(o), o.synth, reference=0, rng=Random.Xoshiro(o.seed))
    return cc
end

# The clocks' names: those of the table's columns or of a RINEX clock file's
# clocks, else "column 2", "column 3", …
function clock_names(o::Options)
    names = table_names(o)
    isempty(names) && (names = rinex_names(o))
    named = String[c <= length(names) ? names[c] : "column " * string(c) for c in o.value_cols]
    return allunique(named) ? named : String["column " * string(c) for c in o.value_cols]
end

# Each --column column read like FILE, with the same options, less the
# readings that --fill-gaps put in: a clock has no part in the scale there.
function read_ensemble(o::Options)
    col, offset, drift = o.value_col, o.removed_offset, o.removed_drift
    records = PhaseData{Float64}[]
    try
        for c in o.value_cols
            o.value_col = c
            push!(records, load_record(o; unfilled=true))
        end
    catch e
        e isa CLIError && rethrow()
        throw(CLIError(EXIT_INPUT, error_message(e)))   # read after the input phase
    finally
        o.value_col, o.removed_offset, o.removed_drift = col, offset, drift
    end
    allequal(length(r.x) for r in records) && allequal(r.tau0 for r in records) ||
        throw(CLIError(EXIT_INPUT, "the clock columns differ in length or τ₀"))
    return ClockComparisons(records; names=clock_names(o))
end

# The Kalman scales take a model per clock and read the scale at --pivot:
# the models simulated clocks were made from, or, for a file and with
# --fitted-models, those fitted from the readings (with --flicker, flicker
# states included). Returns the scale and the models.
function run_timescale(cc::ClockComparisons, o::Options, kalman::Bool)
    alg = Symbol(o.algorithm)
    o.flicker && !(alg === :greenhall || alg === :jones_tryon) && throw(usage_error("--flicker needs --algorithm greenhall or jones_tryon"))
    if !kalman
        isempty(o.steps) && return timescale(cc; algorithm=alg, wmax=o.wmax), ClockModel[]
        return timescale(cc; algorithm=alg, wmax=o.wmax, steps=Symbol(o.steps)), ClockModel[]
    end
    k = size(cc.x, 2)
    k >= 3 || throw(usage_error("--algorithm $(o.algorithm) fits a model per clock and needs three or more clocks"))
    1 <= o.pivot <= k || throw(usage_error("--pivot must be between 1 and $k"))
    models = o.synth > 0 && !o.fitted ? synth_models(o) : clock_models(cc; flicker=o.flicker)
    return timescale(cc; algorithm=alg, models, pivot=o.pivot, wmax=o.wmax), models
end

function cmd_timescale(io::IO, o::Options, ::PhaseData, t_start::UInt64)
    cc = o.synth > 0 ? synth_ensemble(o) : read_ensemble(o)
    N, k = size(cc.x)
    N >= 16 || throw(CLIError(EXIT_ANALYSIS, "a timescale needs at least 16 samples"))
    kalman = o.algorithm in ("greenhall", "jones_tryon", "stein")
    r, models = run_timescale(cc, o, kalman)
    # A fitted model without white FM or flicker FM takes nearly all of the weight.
    fitted = kalman && (o.synth == 0 || o.fitted)
    bare = String[cc.names[i] for i in eachindex(models) if fitted && models[i].q1 == 0 && models[i].flicker_fm == 0]
    isempty(bare) || (o.note = "the fit finds no white FM in " * join(bare, ", ") *
                               ": the record does not resolve it, and the scale follows it; --algorithm at1 takes no model")
    late = max(1, N ÷ 2):N
    wmean = [sum(r.weights[late, i]) / length(late) for i in 1:k]
    rms = Float64[]
    for i in 1:k
        e = filter(isfinite, r.error[late, i])
        push!(rms, isempty(e) ? NaN : sqrt(sum(abs2, e) / length(e)))
    end
    if o.format != "json"
        print(io, "clock,weight,weight_mean,error_rms\n")
        for i in 1:k
            csv_field(io, cc.names[i]); print(io, ',')
            csv_number(io, r.weights[end, i]); print(io, ',')
            csv_number(io, wmean[i]); print(io, ',')
            csv_number(io, rms[i]); print(io, '\n')
        end
        return nothing
    end
    ms = tau_values(tau_mode(o.grid), N, :adev)
    json_head(io, o, o.synth > 0 ? "synthetic" : o.input)
    json_key(io, "timescale"); print(io, '{')
    json_key(io, "algorithm", true); json_string(io, o.algorithm)
    json_key(io, "tau0"); json_number(io, cc.tau0)
    json_key(io, "n"); print(io, N)
    json_key(io, "reference"); json_string(io, cc.reference)
    json_key(io, "wmax"); json_number(io, o.wmax)
    kalman && (json_key(io, "pivot"); json_number(io, o.pivot))
    isempty(o.steps) || (json_key(io, "steps"); json_string(io, o.steps))
    if o.flicker   # Markov states each clock's model carries
        json_key(io, "flicker"); print(io, '{')
        json_key(io, "fm", true); json_array(io, Int[length(SigmaTau._fm_taus(m)) for m in models])
        json_key(io, "pm"); json_array(io, Int[length(SigmaTau._pm_taus(m)) for m in models])
        print(io, '}')
    end
    json_key(io, "clocks"); json_array(io, cc.names)
    if kalman      # the model of each clock, and whether it was fitted
        json_key(io, "fitted"); json_bool(io, fitted)
        json_key(io, "models"); print(io, '[')
        for (i, m) in enumerate(models)
            i > 1 && print(io, ',')
            json_clock_model(io, m)
        end
        print(io, ']')
    end
    json_key(io, "weight"); json_array(io, r.weights[end, :])
    json_key(io, "weight_mean"); json_array(io, wmean)
    json_key(io, "error_rms"); json_array(io, rms)
    # ADEV of the scale against the reference, and of each clock against the
    # scale and as read, against the reference. Only the readings compare with
    # the scale: a clock against the scale has its own share of it taken out.
    json_key(io, "adev"); print(io, '{')
    s = adev(timescale_phase(r), ms; ci=false)
    json_key(io, "tau", true); json_array(io, s.tau)
    json_key(io, "scale"); json_array(io, s.dev)
    for (key, x) in (("clocks", r.x), ("readings", cc.x))
        json_key(io, key); print(io, '[')
        for i in 1:k
            i > 1 && print(io, ',')
            json_array(io, adev(PhaseData(x[:, i], cc.tau0), ms; ci=false).dev)
        end
        print(io, ']')
    end
    print(io, '}')
    if o.series > 0
        idx = collect(1:max(1, cld(N, o.series)):N)
        json_key(io, "series"); print(io, '{')
        json_key(io, "t", true); json_array(io, r.t[idx])
        json_key(io, "scale"); json_array(io, timescale_phase(r).x[idx])
        json_key(io, "weights"); print(io, '[')
        for i in 1:k
            i > 1 && print(io, ',')
            json_array(io, r.weights[idx, i])
        end
        print(io, "]}")
    end
    print(io, '}')
    return elapsed(io, t_start)
end

# ── hat ───────────────────────────────────────────────────────────────────

const CSV_HAT = "clock,deviation,tau,dev,ci_lower,ci_upper,edf,neff"

# The difference record of every pair of clocks, in one triangle of a matrix,
# with the clocks' names. Clocks read against one reference: the pairs'
# differences, and the reference as one more clock unless --no-reference says
# otherwise; simulated clocks have a perfect reference, which is no clock.
# With --pairs the three columns are A−B, B−C and C−A as measured.
function hat_records(o::Options)
    cc = o.synth > 0 ? synth_ensemble(o) : read_ensemble(o)
    k = size(cc.x, 2)
    if o.pairs
        o.synth > 0 && throw(usage_error("--pairs goes with a FILE"))
        k == 3 && o.reference || throw(usage_error("--pairs takes three columns, A−B, B−C and C−A, and no --no-reference"))
        records = Matrix{PhaseData{Float64}}(undef, 3, 3)
        records[1, 2] = cc[1]; records[2, 3] = cc[2]; records[3, 1] = cc[3]
        return records, ["A", "B", "C"]
    end
    reference = o.reference && o.synth <= 0
    k + reference >= 3 || throw(usage_error(o.synth > 0 ? "hat needs three or more simulated clocks (--clocks): their reference is perfect and counts as none" :
                                                           "--no-reference needs three or more clocks"))
    records = SigmaTau._hat_records(cc, reference, "hat")
    return records, size(records, 1) > k ? [cc.names; "reference"] : cc.names
end

hat_record(records::Matrix{PhaseData{Float64}}, i::Int, j::Int) =
    isassigned(records, i, j) ? records[i, j] : records[j, i]

function cmd_hat(io::IO, o::Options, ::PhaseData, t_start::UInt64)
    covariance = o.covariance || o.klts
    for d in o.devs
        String(d) in HAT_DEVS || throw(usage_error("hat separates " * join(HAT_DEVS, ", ") * "; got " * String(d)))
        covariance && d !== :adev && throw(usage_error((o.klts ? "--klts" : "--covariance") * " gives ADEV; leave --devs out"))
    end
    records, names = hat_records(o)
    k = length(names)
    o.klts && k != 3 && throw(usage_error("--klts is for three clocks; these are " * string(k)))
    N, τ₀ = length(records[1, 2].x), records[1, 2].tau0
    N >= 16 || throw(CLIError(EXIT_ANALYSIS, "a hat needs at least 16 samples"))
    o.klts && any(any(isnan, hat_record(records, i, j).x) for i in 1:k for j in i+1:k) &&
        throw(CLIError(EXIT_ANALYSIS, "the KLTS interval needs records without gaps; fill them with --fill-gaps"))
    mode = tau_mode(o.grid)
    pairs = Vector{StabilityResult}[]      # per deviation: every pair as measured, i < j
    clocks = Vector{StabilityResult}[]     # per deviation: every clock, separated
    for d in o.devs
        ms = isempty(o.m) ? tau_values(mode, N, d) : o.m
        measured = Matrix{StabilityResult}(undef, k, k)
        for i in 1:k, j in i+1:k
            measured[i, j] = run_deviation(d, hat_record(records, i, j), ms, o, false, :auto)
        end
        push!(pairs, StabilityResult[measured[i, j] for i in 1:k for j in i+1:k])
        push!(clocks, !covariance ? ncornered_hat(measured) :
                      groslambert(records, ms; confidence=o.confidence, interval=o.klts ? :klts : :chi2))
    end
    if o.format != "json"
        print(io, CSV_HAT); print(io, '\n')
        for rs in clocks, (c, r) in enumerate(rs), i in eachindex(r.tau)
            csv_field(io, names[c]); print(io, ','); print(io, String(r.deviation_type)); print(io, ',')
            csv_number(io, r.tau[i]); print(io, ','); csv_number(io, r.dev[i]); print(io, ',')
            csv_number(io, r.ci[i].lo); print(io, ','); csv_number(io, r.ci[i].hi); print(io, ',')
            csv_number(io, r.edf[i]); print(io, ','); print(io, r.neff[i]); print(io, '\n')
        end
        return nothing
    end
    json_head(io, o, o.synth > 0 ? "synthetic" : o.input)
    json_key(io, "hat"); print(io, '{')
    json_key(io, "method", true); json_string(io, covariance ? "groslambert" : "hat")
    json_key(io, "interval"); json_string(io, o.klts ? "klts" : "chi2")
    json_key(io, "layout"); json_string(io, o.pairs ? "pairs" : "reference")
    json_key(io, "tau0"); json_number(io, τ₀)
    json_key(io, "n"); print(io, N)
    json_key(io, "confidence"); json_number(io, o.confidence)
    json_key(io, "clocks"); json_array(io, names)
    json_key(io, "pairs"); print(io, '[')
    for i in 1:k, j in i+1:k
        (i, j) == (1, 2) || print(io, ',')
        json_array(io, [i, j])
    end
    print(io, ']')
    json_key(io, "results"); print(io, '[')
    for q in eachindex(o.devs)
        q > 1 && print(io, ',')
        e = registry_entry(o.devs[q])
        print(io, '{')
        json_key(io, "deviation", true); json_string(io, String(e.name))
        for (key, rs) in (("clocks", clocks[q]), ("pairs", pairs[q]))
            json_key(io, key); print(io, '[')
            for (c, r) in enumerate(rs)
                c > 1 && print(io, ',')
                json_result(io, r, e.label, String(e.axis))
            end
            print(io, ']')
        end
        print(io, '}')
    end
    print(io, "]}")
    return elapsed(io, t_start)
end
