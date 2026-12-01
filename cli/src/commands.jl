# Subcommand implementations: compute results, then serialize to CSV or JSON.

const UNIT_HINTS = (
    "rad" => "radians become seconds with --scaling 1/(2π·carrier in Hz)",
    "ns"  => "--scaling 1e-9 reads nanoseconds",
    "ps"  => "--scaling 1e-12 reads picoseconds",
    "ppb" => "--scaling 1e-9 reads parts per billion",
    "ppm" => "--scaling 1e-6 reads parts per million",
    "hz"  => "readings in hertz need --scaling 1/(carrier in Hz)",
)
const KALMAN_MIN_TRAIN = 65 # MHDEV m = 1..16 requires 4*16 + 1 samples
const CSV_DRIFT = "source,quantity,model,method,a,a_err,b,b_err,c,c_err,drift_per_day,drift_per_day_err,rms,n"
const CSV_HOLDOVER = "source,train,tau,rms,quantile,worst,mean,n,limit,time_to_limit,claimed"
const CSV_PHASENOISE = "source,deviation,tau,dev,below,above"
const CSV_STEER = "source,tau,free,steered,predicted"
const CSV_HAT = "clock,deviation,tau,dev,ci_lower,ci_upper,edf,neff"

source_name(opts::Options, ::PhaseData) = opts.synth > 0 ? "synthetic" : opts.input

function registry_entry(name::Symbol)
    for entry in estimators()
        entry.name === name && return entry
    end
    throw(usage_error("unknown deviation " * String(name)))
end

function need_samples(data::PhaseData, n::Int, what::String)
    N = length(data.x)
    N >= n || throw(CLIError(
        EXIT_ANALYSIS,
        what * " needs at least " * string(n) * " samples; the record has " * string(N),
    ))
end

function run_command(io::IO, err::IO, opts::Options, data::PhaseData, t_start::UInt64, args::Vector{String})
    cmd = opts.command
    cmd == "report"    && return cmd_report(io, opts, data, args)
    cmd == "analyze"   && return cmd_analyze(io, err, opts, data, t_start)
    cmd == "check"     && return cmd_check(io, opts, data, t_start)
    cmd == "spectrum"  && return cmd_spectrum(io, opts, data, t_start)
    cmd == "dynamic"   && return cmd_dynamic(io, opts, data, t_start)
    cmd == "cross"     && return cmd_cross(io, opts, data, t_start)
    cmd == "drift"     && return cmd_drift(io, opts, data, t_start)
    cmd == "holdover"  && return cmd_holdover(io, opts, data, t_start)
    cmd == "steer"     && return cmd_steer(io, opts, data, t_start)
    cmd == "timescale" && return cmd_timescale(io, opts, data, t_start)
    cmd == "hat"       && return cmd_hat(io, opts, data, t_start)
    throw(usage_error("unknown command " * cmd))
end

function cmd_check(io::IO, opts::Options, data::PhaseData, t_start::UInt64)
    need_samples(data, 3, "a record")
    described = isempty(opts.quantity) ? quantity(opts) : opts.quantity
    # One concrete record type per call (--trim).
    described == "frequency" ? check_samples(io, opts, data, FrequencyData(data), t_start) :
                               check_samples(io, opts, data, data, t_start)
end

function unit_warnings(opts::Options, data::PhaseData)
    warnings = String[]
    if opts.scaling == 1
        words = String[]
        word = Char[]
        for c in lowercase(basename(opts.input) * " " * opts.column) * " "
            if isletter(c)
                push!(word, c)
            else
                isempty(word) || push!(words, String(word))
                empty!(word)
            end
        end
        for (name, hint) in UNIT_HINTS
            name in words && push!(warnings, "the name says " * name * ", but the readings are read as " *
                                             (opts.freq ? "fractional frequency" : "seconds") * "; " * hint)
        end
    end
    if opts.freq
        top = maximum(abs, filter(isfinite, FrequencyData(data).y); init=0.0)
        top > 1e-3 && push!(warnings, "the fractional frequency reaches " * string(round(top; sigdigits=3)) *
                                      ", far above any clock's; check the units of the readings (--scaling)")
    else
        x = filter(isfinite, data.x)
        span = isempty(x) ? 0.0 : maximum(x) - minimum(x)
        span > 1 && push!(
            warnings,
            "the phase moves by " * string(round(span; sigdigits=3)) *
            " s over the record; check the units of the readings (--scaling 1e-9 for nanoseconds)",
        )
    end
    return warnings
end

function check_samples(io::IO, opts::Options, data::PhaseData, rec::Union{PhaseData,FrequencyData}, t_start::UInt64)
    src = source_name(opts, data)
    stats = sample_statistics(rec)
    what = rec isa FrequencyData ? "frequency" : "phase"
    warnings = unit_warnings(opts, data)
    isempty(warnings) || (opts.note = "warning: " * join(warnings, "\nsigmatau: warning: "))
    if opts.format == "json"
        json_doc(io, opts, src, t_start) do obj
            json_record(obj, "record", opts, data)
            obj("warnings", warnings)
            json_object(obj, "analysis") do ana
                ana("quantity", quantity(opts))
                json_preprocessing(ana, opts)
            end
            json_statistics(obj, stats, what)
            opts.histogram && json_histogram(obj, histogram_of(opts, rec))
            opts.acf && json_acf(obj, opts, rec)
        end
        return nothing
    end
    if opts.histogram
        hist = histogram_of(opts, rec)
        print(io, "bin_lower,bin_upper,count\n")
        for k in eachindex(hist.counts)
            csv_number(io, hist.edges[k])
            print(io, ',')
            csv_number(io, hist.edges[k + 1])
            print(io, ',', hist.counts[k], '\n')
        end
        return nothing
    elseif opts.acf
        res = acf_of(opts, rec)
        print(io, "lag,tau,acf\n")
        for k in eachindex(res.lag)
            print(io, res.lag[k], ',')
            csv_number(io, res.lag[k] * res.tau)
            print(io, ',')
            csv_number(io, res.r[k])
            print(io, '\n')
        end
        return nothing
    end
    summary = summarize(data)
    print(io, "source,quantity,n,tau0,span_s,gaps,filled,outliers,drift_per_day,",
          "statistics_of,min,max,mean,median,std,std_y,adev,noise_type\n")
    csv_field(io, src)
    print(io, ',', quantity(opts), ',', summary.n, ',')
    csv_number(io, Float64(summary.tau0))
    print(io, ',')
    csv_number(io, Float64(summary.span))
    print(io, ',', summary.gaps, ',', opts.filled, ',', length(summary.outliers), ',')
    csv_number(io, Float64(summary.drift_per_day))
    print(io, ',', what)
    for val in (stats.min, stats.max, stats.mean, stats.median, stats.std, stats.std_y, stats.adev)
        print(io, ',')
        csv_number(io, val)
    end
    print(io, ',', String(stats.noise), '\n')
end

histogram_of(opts::Options, rec) = opts.bins > 0 ? sample_histogram(rec; bins=opts.bins) : sample_histogram(rec)

function acf_of(opts::Options, rec)
    m = isempty(opts.m) ? 1 : opts.m[1]
    n = rec isa FrequencyData ? length(rec.y) ÷ m : cld(length(rec.x), m)
    lags = opts.lags >= 0 ? opts.lags : min(n ÷ 2, 1000)
    try
        return acf(rec; m=m, lags=lags)
    catch err
        err isa ArgumentError || rethrow()
        throw(CLIError(EXIT_ANALYSIS, replace(error_message(err), "lags must" => "--lags must")))
    end
end

# One method instance per bias/noise type so kwcall stays concrete under --trim=safe.
run_deviation(dev::Symbol, data, ms::Vector{Int}, opts::Options, bias::Union{Bool,Symbol}, noise) =
    deviation(dev, data, ms; ci=opts.ci, confidence=opts.confidence, correct_bias=bias, noise=noise)

function dead_time_adev(data::PhaseData, ms::Vector{Int}, opts::Options)
    opts.freq || throw(usage_error("--dead-time applies to frequency readings; phase samples have no dead time"))
    noise = Symbol(opts.noise)
    return SigmaTau._dead_time_scaled(run_deviation(:adev, data, ms, opts, false, noise), ms, opts.dead_time, noise)
end

function analysis_results(opts::Options, data::PhaseData)
    need_samples(data, 8, "the analysis")
    opts.tau_min > opts.tau_max && throw(usage_error("--tau-min is above --tau-max"))
    N = length(data.x)
    mode = tau_mode(opts.grid)
    results = StabilityResult[]
    fit = opts.noise == "fit" ? powerlaw_fit(data) : nothing
    tau_min = opts.tau_min * (1 - 1e-9)
    tau_max = opts.tau_max * (1 + 1e-9)
    for dev in opts.devs
        ms = isempty(opts.m) ? tau_values(mode, N, dev) : opts.m
        ms = filter(ms) do m
            tau = m * data.tau0
            return !(tau < tau_min || tau > tau_max)
        end
        isempty(ms) && continue
        result = if opts.dead_time != 0
            dead_time_adev(data, ms, opts)
        elseif fit === nothing
            run_deviation(dev, data, ms, opts, correct_bias(opts), Symbol(opts.noise))
        else
            run_deviation(dev, data, ms, opts, correct_bias(opts), fit)
        end
        push!(results, result)
    end
    isempty(results) && !(isnan(opts.tau_min) && isnan(opts.tau_max)) &&
        throw(CLIError(EXIT_ANALYSIS, "no averaging time of the grid lies within --tau-min and --tau-max"))
    return results
end

function cmd_analyze(io::IO, err::IO, opts::Options, data::PhaseData, t_start::UInt64)
    results = analysis_results(opts, data)
    N = length(data.x)
    src = source_name(opts, data)
    if opts.format != "json"
        print(io, CSV_ANALYZE, '\n')
        for res in results
            csv_result(io, src, quantity(opts), res)
        end
        isempty(opts.mask) || opts.quiet || mask_verdicts(err, opts.mask, results)
        return nothing
    end
    json_doc(io, opts, src, t_start) do obj
        json_record(obj, "record", opts, data)
        json_object(obj, "analysis") do ana
            ana("quantity", quantity(opts))
            ana("tau0", Float64(data.tau0))
            ana("n", N)
            ana("tau_mode", isempty(opts.m) ? opts.grid : "m")
            isempty(opts.m) || ana("m", opts.m)
            ana("tau_min", opts.tau_min)
            ana("tau_max", opts.tau_max)
            ana("ci", opts.ci)
            opts.ci ? ana("confidence", opts.confidence) : ana("confidence", nothing)
            ana("bias_correction", opts.bias)
            ana("noise", opts.noise)
            opts.dead_time == 0 || ana("dead_time", opts.dead_time)
            ana("deviations", String[String(d) for d in opts.devs])
            json_preprocessing(ana, opts)
        end
        json_array(obj, "results") do aio
            for (k, res) in enumerate(results)
                k > 1 && print(aio, ',')
                entry = registry_entry(res.deviation_type)
                json_result(aio, res, entry.label, String(entry.axis))
            end
        end
        if opts.spectrum
            if any(isnan, data.x)
                json_object(obj, "spectrum") do spec
                    spec("error", "the spectrum needs a record without gaps")
                end
            else
                sy, sx = spectra(opts, data)
                json_spectrum(obj, sy, sx)
            end
        end
        opts.fit && json_powerlaw(obj, opts, data, results)
        isempty(opts.mask) || json_masks(obj, opts.mask, results)
    end
    return nothing
end

function spectra(opts::Options, data::PhaseData)
    need_samples(data, 16, "the spectrum")
    any(isnan, data.x) &&
        throw(CLIError(EXIT_ANALYSIS, "the spectrum needs a record without gaps; fill them with --fill-gaps"))
    N = length(data.x)
    nperseg = min(opts.nperseg > 0 ? opts.nperseg : SigmaTau._default_nperseg(N), N - 1)
    return psd_y(data; nperseg=nperseg), psd_x(data; nperseg=nperseg)
end

function cmd_spectrum(io::IO, opts::Options, data::PhaseData, t_start::UInt64)
    sy, sx = spectra(opts, data)
    if opts.format != "json"
        print(io, "f,sy,sx\n")
        for i in 2:min(length(sy.freq), length(sx.freq))
            csv_number(io, sx.freq[i])
            print(io, ',')
            csv_number(io, sy.psd[i])
            print(io, ',')
            csv_number(io, sx.psd[i])
            print(io, '\n')
        end
        return nothing
    end
    json_doc(io, opts, source_name(opts, data), t_start) do obj
        json_record(obj, "record", opts, data)
        json_object(obj, "analysis") do ana
            ana("quantity", quantity(opts))
            ana("taper", "hann")
            json_preprocessing(ana, opts)
        end
        json_spectrum(obj, sy, sx)
    end
    return nothing
end

function cmd_dynamic(io::IO, opts::Options, data::PhaseData, t_start::UInt64)
    need_samples(data, 16, "a dynamic deviation")
    any(isnan, data.x) &&
        throw(CLIError(EXIT_ANALYSIS, "a dynamic deviation needs a record without gaps; fill them with --fill-gaps"))
    N = length(data.x)
    win = opts.window > 0 ? min(opts.window, N) : SigmaTau._default_window(N)
    step = opts.step > 0 ? opts.step : max(win ÷ 2, 1)
    is_hdev = opts.dev == "dhdev"
    win >= 4 + is_hdev || throw(usage_error("--window must be $(4 + is_hdev) or more for $(opts.dev), got $win"))
    ms = tau_values(tau_mode(opts.grid), win, is_hdev ? :hdev : :adev)
    isempty(ms) && throw(CLIError(EXIT_ANALYSIS, "the window is too short for any τ"))
    res = is_hdev ? dhdev(data, ms; window=win, step=step) : dadev(data, ms; window=win, step=step)
    res.t .+= range_offset(opts, Float64(data.tau0))
    if opts.format != "json"
        print(io, "t,tau,dev\n")
        for i in eachindex(res.t), j in eachindex(res.tau)
            csv_number(io, res.t[i])
            print(io, ',')
            csv_number(io, res.tau[j])
            print(io, ',')
            csv_number(io, res.dev[i, j])
            print(io, '\n')
        end
        return nothing
    end
    json_doc(io, opts, source_name(opts, data), t_start) do obj
        json_record(obj, "record", opts, data)
        json_object(obj, "analysis") do ana
            ana("quantity", quantity(opts))
            ana("tau_mode", opts.grid)
            json_preprocessing(ana, opts)
        end
        json_dynamic(obj, res, step)
    end
    return nothing
end

function second_channel(opts::Options)
    saved = (opts.input, opts.value_col, opts.measured, opts.removed_offset, opts.removed_drift, opts.filled)
    isempty(opts.with) ? (opts.value_col = opts.value_cols[2]) : (opts.input = opts.with)
    opts.measured = falses(0)
    try
        channel_b = load_record(opts)
        return channel_b, (opts.filled, opts.removed_offset, opts.removed_drift)
    catch e
        e isa CLIError && rethrow()
        src_label = isempty(opts.with) ? "column " * string(opts.value_col) : "--with " * opts.with
        throw(CLIError(EXIT_INPUT, src_label * ": " * error_message(e)))
    finally
        opts.input, opts.value_col, opts.measured, opts.removed_offset, opts.removed_drift, opts.filled = saved
    end
end

function cmd_cross(io::IO, opts::Options, channel_a::PhaseData, t_start::UInt64)
    channel_b, prepared_b = second_channel(opts)
    need_samples(channel_a, 16, "a cross analysis")
    length(channel_a.x) == length(channel_b.x) && channel_a.tau0 == channel_b.tau0 ||
        throw(CLIError(EXIT_INPUT, "the two channels differ in length or τ₀"))
    (any(isnan, channel_a.x) || any(isnan, channel_b.x)) &&
        throw(CLIError(EXIT_ANALYSIS, "cross analysis needs records without gaps; fill them with --fill-gaps"))
    N = length(channel_a.x)
    ms = isempty(opts.m) ? tau_values(tau_mode(opts.grid), N, :adev) : opts.m
    res = cross_adev(channel_a, channel_b, ms)
    nperseg = opts.nperseg > 0 ? min(opts.nperseg, N - 1) : SigmaTau._default_nperseg(N - 1)
    spec = cross_psd_y(channel_a, channel_b; nperseg=nperseg)
    if opts.format != "json"
        print(io, "tau,covar,dev,uncertainty,dev_a,dev_b,neff\n")
        for i in eachindex(res.tau)
            csv_number(io, res.tau[i])
            print(io, ',')
            csv_number(io, res.covar[i])
            print(io, ',')
            csv_number(io, res.dev[i])
            print(io, ',')
            csv_number(io, res.uncertainty[i])
            print(io, ',')
            csv_number(io, res.dev_a[i])
            print(io, ',')
            csv_number(io, res.dev_b[i])
            print(io, ',', res.neff[i], '\n')
        end
        return nothing
    end
    json_doc(io, opts, opts.input, t_start) do obj
        isempty(opts.with) ? obj("value_cols", opts.value_cols) : obj("with", opts.with)
        json_record(obj, "record", opts, channel_a)
        prepared_a = (opts.filled, opts.removed_offset, opts.removed_drift)
        opts.filled, opts.removed_offset, opts.removed_drift = prepared_b
        json_record(obj, "record_b", opts, channel_b)
        opts.filled, opts.removed_offset, opts.removed_drift = prepared_a
        json_object(obj, "cross_adev") do ca
            ca("tau", res.tau)
            ca("covar", res.covar)
            ca("dev", res.dev)
            ca("uncertainty", res.uncertainty)
            ca("dev_a", res.dev_a)
            ca("dev_b", res.dev_b)
            ca("neff", res.neff)
        end
        json_object(obj, "cross_spectrum") do cs
            nfreq = length(spec.freq)
            cs("nperseg", spec.nperseg)
            cs("nseg", spec.nseg)
            cs("f", view(spec.freq, 2:nfreq))
            cs("sy", view(spec.psd, 2:nfreq))
            cs("floor", view(spec.floor, 2:nfreq))
            cs("sy_a", view(spec.psd_a, 2:nfreq))
            cs("sy_b", view(spec.psd_b, 2:nfreq))
        end
    end
    return nothing
end

function cmd_drift(io::IO, opts::Options, data::PhaseData, t_start::UInt64)
    need_samples(data, 3, "a drift fit")
    fit = drift_fit(data; model=Symbol(opts.model), method=Symbol(opts.method))
    src = source_name(opts, data)
    n = count(isfinite, fit.y)
    if opts.format != "json"
        print(io, CSV_DRIFT, '\n')
        csv_field(io, src)
        print(io, ',', quantity(opts), ',', opts.model, ',', opts.method)
        for k in 1:3
            print(io, ',')
            k <= length(fit.coef) && csv_number(io, fit.coef[k])
            print(io, ',')
            k <= length(fit.coef) && csv_number(io, fit.stderr[k])
        end
        print(io, ',')
        csv_number(io, fit.rate)
        print(io, ',')
        csv_number(io, fit.rate_stderr)
        print(io, ',')
        csv_number(io, fit.rms)
        print(io, ',', n, '\n')
        return nothing
    end
    json_doc(io, opts, src, t_start) do obj
        json_record(obj, "record", opts, data)
        json_object(obj, "analysis") do ana
            ana("quantity", quantity(opts))
            ana("model", opts.model)
            ana("method", opts.method)
            json_preprocessing(ana, opts)
        end
        json_object(obj, "drift") do df
            df("model", opts.model)
            df("method", opts.method)
            df("coef", fit.coef)
            df("stderr", fit.stderr)
            df("drift_per_day", fit.rate)
            df("drift_per_day_err", fit.rate_stderr)
            df("rms", fit.rms)
            df("n", n)
            if opts.series > 0
                idx = collect(1:max(1, cld(length(fit.t), opts.series)):length(fit.t))
                json_object(df, "series") do ser
                    ser("t", fit.t[idx])
                    ser("y", fit.y[idx])
                    ser("fit", fit.fit[idx])
                end
            end
        end
    end
    return nothing
end

function json_holdover_fit(obj::JsonObject, data::PhaseData, hold::HoldoverResult)
    pred = try
        pl_fit = powerlaw_fit(data)
        h_dict = Dict{Int,Float64}(zip(pl_fit.alphas, pl_fit.h))
        tau0 = Float64(data.tau0)
        limit = isnan(hold.limit) ? nothing : hold.limit
        if hold.grow > 0
            holdover(h_dict; tau0=tau0, grow=hold.grow, tau=hold.tau, drift=hold.drift,
                     anchor=hold.anchor, limit, confidence=hold.confidence)
        else
            holdover(h_dict; tau0=tau0, train=hold.train, tau=hold.tau, drift=hold.drift,
                     anchor=hold.anchor, limit, confidence=hold.confidence)
        end
    catch err
        err isa ArgumentError || rethrow()
        json_object(obj, "predicted") do out
            out("error", error_message(err))
        end
        return nothing
    end
    json_object(obj, "predicted") do out
        out("alphas", pred.alphas)
        out("noise_types", String[String(SigmaTau._noise_symbol(a)) for a in pred.alphas])
        out("sigma", pred.sigma)
        out("quantile", pred.quantile)
        json_array(out, "budget") do aio
            for j in eachindex(pred.alphas)
                j > 1 && print(aio, ',')
                json_array(aio, pred.budget[:, j])
            end
        end
        out("time_to_limit", pred.time_to_limit)
    end
    return nothing
end

function holdover_reference(data::PhaseData, hold::HoldoverResult)
    ms = Int[round(Int, t / data.tau0) for t in hold.tau]
    return hold.drift ? sqrt(20.0) .* htdev(data, ms; ci=false).dev : sqrt(6.0) .* tdev(data, ms; ci=false).dev
end

function holdover_model(data::PhaseData, train::Float64, drift::Bool)
    tau0 = Float64(data.tau0)
    ntrain = min(SigmaTau._whole_samples(train, tau0, "train"), length(data.x))
    ntrain >= KALMAN_MIN_TRAIN || throw(CLIError(EXIT_ANALYSIS, "the clock model needs a training stretch of " *
        string(KALMAN_MIN_TRAIN) * " samples or more; this one has " * string(ntrain) *
        " (--train sets it, by default a quarter of the record)"))
    pl_fit = powerlaw_fit(PhaseData(data.x[1:ntrain], data.tau0))
    model = clock_model(Dict{Int,Float64}(zip(pl_fit.alphas, pl_fit.h));
                        tau0=tau0, drift, tau_max=length(data.x) * tau0)
    return model, maximum(pl_fit.x)
end

function cmd_holdover(io::IO, opts::Options, data::PhaseData, t_start::UInt64)
    need_samples(data, 16, "a holdover test")
    tau0 = Float64(data.tau0)
    train = isnan(opts.train) ? (length(data.x) ÷ 4) * tau0 : opts.train
    limit = isnan(opts.limit) ? nothing : opts.limit
    tau = isempty(opts.taus) ? nothing : opts.taus
    fitted = opts.kalman ? holdover_model(data, train, opts.fit_drift) : nothing
    model = fitted === nothing ? nothing : fitted[1]
    # One call per predictor and stretch kind so --trim resolves each call statically.
    hold = if model !== nothing
        holdover(data, model; train, tau, limit, confidence=opts.confidence)
    elseif opts.grow > 0
        holdover(data; grow=opts.grow, tau, drift=opts.fit_drift, anchor=opts.anchor,
                 limit, confidence=opts.confidence)
    else
        holdover(data; train, tau, drift=opts.fit_drift, anchor=opts.anchor,
                 limit, confidence=opts.confidence)
    end
    src = source_name(opts, data)
    if opts.format != "json"
        print(io, CSV_HOLDOVER, '\n')
        for i in eachindex(hold.tau)
            csv_field(io, src)
            print(io, ',')
            csv_number(io, hold.grow > 0 ? hold.grow * hold.tau[i] : hold.train)
            print(io, ',')
            csv_number(io, hold.tau[i])
            print(io, ',')
            csv_number(io, hold.rms[i])
            print(io, ',')
            csv_number(io, hold.quantile[i])
            print(io, ',')
            csv_number(io, hold.worst[i])
            print(io, ',')
            csv_number(io, hold.mean[i])
            print(io, ',', hold.n[i], ',')
            csv_number(io, hold.limit)
            print(io, ',')
            csv_number(io, hold.time_to_limit)
            print(io, ',')
            model === nothing || csv_number(io, hold.claimed[i])
            print(io, '\n')
        end
        return nothing
    end
    json_doc(io, opts, src, t_start) do obj
        json_record(obj, "record", opts, data)
        json_object(obj, "analysis") do ana
            ana("quantity", quantity(opts))
            json_preprocessing(ana, opts)
        end
        json_object(obj, "holdover") do ho
            ho("train", hold.train)
            ho("grow", hold.grow)
            ho("drift", hold.drift)
            ho("anchor", hold.anchor)
            ho("confidence", hold.confidence)
            ho("tau", hold.tau)
            ho("rms", hold.rms)
            ho("quantile", hold.quantile)
            ho("worst", hold.worst)
            ho("mean", hold.mean)
            ho("n", hold.n)
            ho("reference", holdover_reference(data, hold))
            ho("limit", hold.limit)
            ho("time_to_limit", hold.time_to_limit)
            opts.fit && json_holdover_fit(ho, data, hold)
            if model !== nothing
                ho("claimed", hold.claimed)
                json_clock_model(ho, "model", model)
                ho("fit_tau_max", fitted[2])
            end
        end
    end
    return nothing
end

function run_model(io::IO, opts::Options)
    tau0 = isnan(opts.tau0) ? 1.0 : opts.tau0
    ms = tau_values(tau_mode(opts.grid), opts.synth, :mdev)
    tau = tau0 .* ms
    json_doc(io, opts, "model") do obj
        json_object(obj, "model") do mod
            mod("tau0", tau0)
            mod("n", opts.synth)
            mod("tau", tau)
            json_array(mod, "clocks") do aio
                for (i, (R, q1, q2, q3)) in enumerate(opts.models)
                    i > 1 && print(aio, ',')
                    model = ClockModel(; tau0, R, q1, q2, q3)
                    json_object(aio) do item
                        for dev in (:mdev, :adev, :mhdev) # q3 diverges for ADEV/MDEV
                            q3 > 0 && dev !== :mhdev ? item(String(dev), nothing) :
                                                       item(String(dev), powerlaw_sigma(model, tau; deviation=dev))
                        end
                    end
                end
            end
        end
    end
    return nothing
end

function read_spectrum(opts::Options)
    isfile(opts.input) || throw(CLIError(EXIT_INPUT, "no such file: " * opts.input))
    cols = try
        opts.delim == '\0' ? SigmaTau._read_cols(opts.input, opts.header, nothing, [1, opts.value_col])[1] :
                             SigmaTau._read_cols(opts.input, opts.header, opts.delim, [1, opts.value_col])[1]
    catch e
        e isa ArgumentError || rethrow()
        throw(CLIError(EXIT_INPUT, error_message(e) * "; skip the lines of a heading with --header N"))
    end
    return cols[1], cols[2]
end

function phasenoise_taus(f1::Float64, fh::Float64) # 1-2-5 per decade in [1/fh, 0.1/f1]
    taus = Float64[]
    for k in floor(Int, log10(1 / fh)):ceil(Int, log10(0.1 / f1)), mult in (1.0, 2.0, 5.0)
        t = mult * exp10(k)
        1 / fh <= t * (1 + 1e-9) && t <= 0.1 / f1 * (1 + 1e-9) && push!(taus, t)
    end
    return taus
end

function run_phasenoise(io::IO, opts::Options, t_start::UInt64)
    f, S = read_spectrum(opts)
    qty = Symbol(opts.density)
    nu0 = isnan(opts.carrier) ? 1.0 : opts.carrier # S_x and S_y ignore carrier
    band = if isempty(opts.band)
        spectrum_sigma(f, S, Float64[]; quantity=qty, f_carrier=nu0).band
    else
        (opts.band[1], opts.band[2])
    end
    taus = isempty(opts.taus) ? phasenoise_taus(band[1], band[2]) : opts.taus
    isempty(taus) &&
        throw(CLIError(EXIT_ANALYSIS, "the band spans less than a decade; give the averaging times with --tau"))
    devs, below, above = Vector{Float64}[], Vector{Float64}[], Vector{Float64}[]
    for dev in opts.devs
        res = spectrum_sigma(f, S, taus; quantity=qty, f_carrier=nu0, deviation=dev === :tdev ? :mdev : dev, band=band)
        push!(devs, dev === :tdev ? res.dev .* taus ./ sqrt(3.0) : res.dev)
        push!(below, res.below)
        push!(above, res.above)
    end
    if opts.format != "json"
        print(io, CSV_PHASENOISE, '\n')
        for (j, dev) in enumerate(opts.devs), i in eachindex(taus)
            csv_field(io, opts.input)
            print(io, ',', String(dev), ',')
            csv_number(io, taus[i])
            print(io, ',')
            csv_number(io, devs[j][i])
            print(io, ',')
            csv_number(io, below[j][i])
            print(io, ',')
            csv_number(io, above[j][i])
            print(io, '\n')
        end
        return nothing
    end
    json_doc(io, opts, opts.input, t_start) do obj
        json_object(obj, "spectrum") do spec
            spec("quantity", opts.density)
            spec("carrier", opts.carrier)
            spec("n", length(f))
            spec("band", Float64[band[1], band[2]])
            spec("f", f)
            spec("value", S)
        end
        json_array(obj, "results") do aio
            for (j, dev) in enumerate(opts.devs)
                j > 1 && print(aio, ',')
                json_object(aio) do item
                    item("deviation", String(dev))
                    item("tau", taus)
                    item("dev", devs[j])
                    item("below", below[j])
                    item("above", above[j])
                end
            end
        end
    end
    return nothing
end

function steer_prediction(model::ClockModel, gains::SteeringGains, tau::Vector{Float64})
    return try
        steer(model, gains; tau, readings=true)
    catch err
        err isa ArgumentError || rethrow()
        error_message(err)
    end
end

function rms_finite(v::AbstractVector{Float64})
    s, n = 0.0, 0
    for x in v
        isnan(x) && continue
        s += abs2(x)
        n += 1
    end
    return n == 0 ? NaN : sqrt(s / n)
end

function json_clock_model(io::IO, model::ClockModel)
    json_object(io) do out
        out("R", model.R)
        out("q1", model.q1)
        out("q2", model.q2)
        out("q3", model.q3)
        out("flicker_fm", model.flicker_fm)
        out("flicker_pm", model.flicker_pm)
    end
end

function json_clock_model(obj::JsonObject, key::String, model::ClockModel)
    json_key(obj, key)
    json_clock_model(obj.io, model)
end

function cmd_steer(io::IO, opts::Options, data::PhaseData, t_start::UInt64)
    need_samples(data, KALMAN_MIN_TRAIN + 16, "a steering replay")
    tau0, N = Float64(data.tau0), length(data.x)
    train = isnan(opts.train) ? (N ÷ 4) * tau0 : opts.train
    ntrain = SigmaTau._whole_samples(train, tau0, "train")
    ntrain <= N - 16 ||
        throw(CLIError(EXIT_ANALYSIS, "steer: the training stretch must leave 16 samples after its end"))
    interval = isnan(opts.interval) ? tau0 : opts.interval
    gains = isempty(opts.cost) ? steering_gains(opts.time_constant, interval; integral=opts.integral) :
            lqg_gains(interval; phase=opts.cost[1], frequency=opts.cost[2], steer=opts.cost[3])
    model = holdover_model(data, train, opts.fit_drift)[1]
    res = steer(data, model, gains)
    free = PhaseData(Float64[Float64(x) for x in view(data.x, ntrain + 1:N)], tau0)
    steered = PhaseData(res.steered.x[ntrain + 1:N], tau0)
    ms = isempty(opts.m) ? tau_values(tau_mode(opts.grid), N - ntrain, :adev) : opts.m
    sigma_free, sigma_steered = adev(free, ms; ci=false), adev(steered, ms; ci=false)
    pred = steer_prediction(model, gains, Float64[m * tau0 for m in ms])
    src = source_name(opts, data)
    if opts.format != "json"
        print(io, CSV_STEER, '\n')
        for i in eachindex(ms)
            csv_field(io, src)
            print(io, ',')
            csv_number(io, sigma_free.tau[i])
            print(io, ',')
            csv_number(io, sigma_free.dev[i])
            print(io, ',')
            csv_number(io, sigma_steered.dev[i])
            print(io, ',')
            pred isa SteeringPrediction && csv_number(io, pred.adev[i])
            print(io, '\n')
        end
        return nothing
    end
    poles = steering_poles(gains)
    nstep = round(Int, interval / tau0)
    json_doc(io, opts, src, t_start) do obj
        json_record(obj, "record", opts, data)
        json_object(obj, "analysis") do ana
            ana("quantity", quantity(opts))
            json_preprocessing(ana, opts)
        end
        json_object(obj, "steer") do st
            st("train", train)
            st("interval", interval)
            json_object(st, "gains") do gn
                gn("phase", gains.phase)
                gn("frequency", gains.frequency)
                gn("integral", gains.integral)
            end
            st("time_constants", poles.time_constants)
            st("frequencies", poles.frequencies)
            st("drift", model.drift)
            json_clock_model(st, "model", model)
            st("tau", sigma_free.tau)
            st("free", sigma_free.dev)
            st("steered", sigma_steered.dev)
            st("phase_rms", rms_finite(steered.x))
            st("steers_rms", rms_finite(res.steers[(ntrain ÷ nstep + 1) * nstep:nstep:N]))
            json_object(st, "predicted") do pr
                if pred isa SteeringPrediction
                    pr("phase", pred.phase)
                    pr("frequency", pred.frequency)
                    pr("steers", pred.steers)
                    pr("adev", pred.adev)
                else
                    pr("error", pred)
                end
            end
            if opts.series > 0
                idx = series_index(res.steered.x, opts.series)
                json_object(st, "series") do ser
                    ser("t", Float64[(i - 1) * tau0 for i in idx])
                    ser("steered", res.steered.x[idx])
                    ser("correction", res.correction[idx])
                end
            end
        end
    end
    return nothing
end

function synth_models(opts::Options)
    tau0 = isnan(opts.tau0) ? 1.0 : opts.tau0
    models = if isempty(opts.models)
        [ClockModel(; tau0, q1=1e-24 * 4.0^j, q2=1e-30 * 4.0^j) for j in 0:(opts.clocks > 0 ? opts.clocks : 4) - 1]
    else
        [ClockModel(; tau0, R, q1, q2, q3) for (R, q1, q2, q3) in opts.models]
    end
    length(models) >= 2 || throw(usage_error("a time scale needs two or more clocks: --clocks 2 or more, " *
                                             "or --clock-model once per clock"))
    return models
end

function synth_ensemble(opts::Options)
    comparisons, _ = simulate_ensemble(synth_models(opts), opts.synth, reference=0, rng=Random.Xoshiro(opts.seed))
    return comparisons
end

function clock_names(opts::Options)
    names = table_names(opts)
    isempty(names) && (names = rinex_names(opts))
    named = String[col <= length(names) ? names[col] : "column " * string(col) for col in opts.value_cols]
    return allunique(named) ? named : String["column " * string(col) for col in opts.value_cols]
end

function read_ensemble(opts::Options)
    saved = (opts.value_col, opts.removed_offset, opts.removed_drift)
    records = PhaseData{Float64}[]
    try
        for col in opts.value_cols
            opts.value_col = col
            push!(records, load_record(opts; unfilled=true))
        end
    catch e
        e isa CLIError && rethrow()
        throw(CLIError(EXIT_INPUT, error_message(e)))
    finally
        opts.value_col, opts.removed_offset, opts.removed_drift = saved
    end
    allequal(length(r.x) for r in records) && allequal(r.tau0 for r in records) ||
        throw(CLIError(EXIT_INPUT, "the clock columns differ in length or τ₀"))
    return ClockComparisons(records; names=clock_names(opts))
end

function run_timescale(comparisons::ClockComparisons, opts::Options, kalman::Bool)
    alg = Symbol(opts.algorithm)
    opts.flicker && !(alg === :greenhall || alg === :jones_tryon) &&
        throw(usage_error("--flicker needs --algorithm greenhall or jones_tryon"))
    if !kalman
        isempty(opts.steps) && return timescale(comparisons; algorithm=alg, wmax=opts.wmax), ClockModel[]
        return timescale(comparisons; algorithm=alg, wmax=opts.wmax, steps=Symbol(opts.steps)), ClockModel[]
    end
    k = size(comparisons.x, 2)
    k >= 3 || throw(usage_error("--algorithm $(opts.algorithm) fits a model per clock and needs three or more clocks"))
    1 <= opts.pivot <= k || throw(usage_error("--pivot must be between 1 and $k"))
    models = opts.synth > 0 && !opts.fitted ? synth_models(opts) : clock_models(comparisons; flicker=opts.flicker)
    return timescale(comparisons; algorithm=alg, models, pivot=opts.pivot, wmax=opts.wmax), models
end

function cmd_timescale(io::IO, opts::Options, ::PhaseData, t_start::UInt64)
    comparisons = opts.synth > 0 ? synth_ensemble(opts) : read_ensemble(opts)
    N, k = size(comparisons.x)
    N >= 16 || throw(CLIError(EXIT_ANALYSIS, "a timescale needs at least 16 samples"))
    kalman = opts.algorithm in ("greenhall", "jones_tryon", "stein")
    res, models = run_timescale(comparisons, opts, kalman)
    fitted = kalman && (opts.synth == 0 || opts.fitted)
    bare = String[
        comparisons.names[i]
        for i in eachindex(models) if fitted && models[i].q1 == 0 && models[i].flicker_fm == 0
    ]
    if !isempty(bare)
        opts.note = "the fit finds no white FM in " * join(bare, ", ") *
            ": the record does not resolve it, and the scale follows it; --algorithm at1 takes no model"
    end
    late = max(1, N ÷ 2):N
    wmean = [sum(res.weights[late, i]) / length(late) for i in 1:k]
    rms = Float64[]
    for i in 1:k
        err_vals = filter(isfinite, res.error[late, i])
        push!(rms, isempty(err_vals) ? NaN : sqrt(sum(abs2, err_vals) / length(err_vals)))
    end
    if opts.format != "json"
        print(io, "clock,weight,weight_mean,error_rms\n")
        for i in 1:k
            csv_field(io, comparisons.names[i])
            print(io, ',')
            csv_number(io, res.weights[end, i])
            print(io, ',')
            csv_number(io, wmean[i])
            print(io, ',')
            csv_number(io, rms[i])
            print(io, '\n')
        end
        return nothing
    end
    ms = tau_values(tau_mode(opts.grid), N, :adev)
    json_doc(io, opts, opts.synth > 0 ? "synthetic" : opts.input, t_start) do obj
        json_object(obj, "timescale") do ts
            ts("algorithm", opts.algorithm)
            ts("tau0", comparisons.tau0)
            ts("n", N)
            ts("reference", comparisons.reference)
            ts("wmax", opts.wmax)
            kalman && ts("pivot", opts.pivot)
            isempty(opts.steps) || ts("steps", opts.steps)
            if opts.flicker
                json_object(ts, "flicker") do fl
                    fl("fm", Int[length(SigmaTau._fm_taus(m)) for m in models])
                    fl("pm", Int[length(SigmaTau._pm_taus(m)) for m in models])
                end
            end
            ts("clocks", comparisons.names)
            if kalman
                ts("fitted", fitted)
                json_array(ts, "models") do aio
                    for (i, model) in enumerate(models)
                        i > 1 && print(aio, ',')
                        json_clock_model(aio, model)
                    end
                end
            end
            ts("weight", res.weights[end, :])
            ts("weight_mean", wmean)
            ts("error_rms", rms)
            json_object(ts, "adev") do ad
                scale_adev = adev(timescale_phase(res), ms; ci=false)
                ad("tau", scale_adev.tau)
                ad("scale", scale_adev.dev)
                for (key, mat) in (("clocks", res.x), ("readings", comparisons.x))
                    json_array(ad, key) do aio
                        for i in 1:k
                            i > 1 && print(aio, ',')
                            json_array(aio, adev(PhaseData(mat[:, i], comparisons.tau0), ms; ci=false).dev)
                        end
                    end
                end
            end
            if opts.series > 0
                idx = collect(1:max(1, cld(N, opts.series)):N)
                json_object(ts, "series") do ser
                    ser("t", res.t[idx])
                    ser("scale", timescale_phase(res).x[idx])
                    json_array(ser, "weights") do aio
                        for i in 1:k
                            i > 1 && print(aio, ',')
                            json_array(aio, res.weights[idx, i])
                        end
                    end
                end
            end
        end
    end
    return nothing
end

function hat_records(opts::Options)
    comparisons = opts.synth > 0 ? synth_ensemble(opts) : read_ensemble(opts)
    k = size(comparisons.x, 2)
    if opts.pairs
        opts.synth > 0 && throw(usage_error("--pairs goes with a FILE"))
        k == 3 && opts.reference ||
            throw(usage_error("--pairs takes three columns, A−B, B−C and C−A, and no --no-reference"))
        records = Matrix{PhaseData{Float64}}(undef, 3, 3)
        records[1, 2] = comparisons[1]
        records[2, 3] = comparisons[2]
        records[3, 1] = comparisons[3]
        return records, ["A", "B", "C"]
    end
    reference = opts.reference && opts.synth <= 0
    if k + reference < 3
        msg = opts.synth > 0 ?
            "hat needs three or more simulated clocks (--clocks): their reference is perfect and counts as none" :
            "--no-reference needs three or more clocks"
        throw(usage_error(msg))
    end
    records = SigmaTau._hat_records(comparisons, reference, "hat")
    return records, size(records, 1) > k ? [comparisons.names; "reference"] : comparisons.names
end

hat_record(records::Matrix{PhaseData{Float64}}, i::Int, j::Int) =
    isassigned(records, i, j) ? records[i, j] : records[j, i]

function cmd_hat(io::IO, opts::Options, ::PhaseData, t_start::UInt64)
    covariance = opts.covariance || opts.klts
    for dev in opts.devs
        String(dev) in HAT_DEVS || throw(usage_error("hat separates " * join(HAT_DEVS, ", ") * "; got " * String(dev)))
        covariance && dev !== :adev &&
            throw(usage_error((opts.klts ? "--klts" : "--covariance") * " gives ADEV; leave --devs out"))
    end
    records, names = hat_records(opts)
    k = length(names)
    opts.klts && k != 3 && throw(usage_error("--klts is for three clocks; these are " * string(k)))
    N, tau0 = length(records[1, 2].x), records[1, 2].tau0
    N >= 16 || throw(CLIError(EXIT_ANALYSIS, "a hat needs at least 16 samples"))
    opts.klts && any(any(isnan, hat_record(records, i, j).x) for i in 1:k for j in i + 1:k) &&
        throw(CLIError(EXIT_ANALYSIS, "the KLTS interval needs records without gaps; fill them with --fill-gaps"))
    mode = tau_mode(opts.grid)
    pairs = Vector{StabilityResult}[]
    clocks = Vector{StabilityResult}[]
    for dev in opts.devs
        ms = isempty(opts.m) ? tau_values(mode, N, dev) : opts.m
        measured = Matrix{StabilityResult}(undef, k, k)
        for i in 1:k, j in i + 1:k
            measured[i, j] = run_deviation(dev, hat_record(records, i, j), ms, opts, false, :auto)
        end
        push!(pairs, StabilityResult[measured[i, j] for i in 1:k for j in i + 1:k])
        push!(clocks, !covariance ? ncornered_hat(measured) :
                      groslambert(records, ms; confidence=opts.confidence, interval=opts.klts ? :klts : :chi2))
    end
    if opts.format != "json"
        print(io, CSV_HAT, '\n')
        for results in clocks, (c, res) in enumerate(results), i in eachindex(res.tau)
            csv_field(io, names[c])
            print(io, ',', String(res.deviation_type), ',')
            csv_number(io, res.tau[i])
            print(io, ',')
            csv_number(io, res.dev[i])
            print(io, ',')
            csv_number(io, res.ci[i].lo)
            print(io, ',')
            csv_number(io, res.ci[i].hi)
            print(io, ',')
            csv_number(io, res.edf[i])
            print(io, ',', res.neff[i], '\n')
        end
        return nothing
    end
    json_doc(io, opts, opts.synth > 0 ? "synthetic" : opts.input, t_start) do obj
        json_object(obj, "hat") do hat
            hat("method", covariance ? "groslambert" : "hat")
            hat("interval", opts.klts ? "klts" : "chi2")
            hat("layout", opts.pairs ? "pairs" : "reference")
            hat("tau0", tau0)
            hat("n", N)
            hat("confidence", opts.confidence)
            hat("clocks", names)
            json_array(hat, "pairs") do aio
                for i in 1:k, j in i + 1:k
                    (i, j) == (1, 2) || print(aio, ',')
                    json_array(aio, [i, j])
                end
            end
            json_array(hat, "results") do aio
                for q in eachindex(opts.devs)
                    q > 1 && print(aio, ',')
                    entry = registry_entry(opts.devs[q])
                    json_object(aio) do item
                        item("deviation", String(entry.name))
                        for (key, results) in (("clocks", clocks[q]), ("pairs", pairs[q]))
                            json_array(item, key) do rio
                                for (c, res) in enumerate(results)
                                    c > 1 && print(rio, ',')
                                    json_result(rio, res, entry.label, String(entry.axis))
                                end
                            end
                        end
                    end
                end
            end
        end
    end
    return nothing
end
