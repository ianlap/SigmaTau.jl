# Subcommand implementations: compute results, then serialize to CSV or JSON.

const UNIT_HINTS = (
    "rad" => "radians become seconds with --scaling 1/(2π·carrier in Hz)",
    "ns"  => "--scaling 1e-9 reads nanoseconds",
    "ps"  => "--scaling 1e-12 reads picoseconds",
    "ppb" => "--scaling 1e-9 reads parts per billion",
    "ppm" => "--scaling 1e-6 reads parts per million",
    "hz"  => "readings in hertz need --scaling 1/(carrier in Hz)",
)
const CSV_DRIFT = "source,quantity,model,method,a,a_err,b,b_err,c,c_err,drift_per_day,drift_per_day_err,rms,n"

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
    saved = (opts.input, opts.value_col, opts.measured, opts.removed_offset, opts.removed_drift, opts.filled, opts.freq)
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
        opts.input, opts.value_col, opts.measured, opts.removed_offset, opts.removed_drift, opts.filled, opts.freq = saved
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
