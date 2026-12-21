# CLI commands for multi-clock ensemble timescales and N-cornered hat.

const CSV_HAT = "clock,deviation,tau,dev,ci_lower,ci_upper,edf,neff"

function synth_models(opts::Options)
    tau0 = isnan(opts.tau0) ? 1.0 : opts.tau0
    models = if isempty(opts.models) # default 4-clock ladder with 4x step in noise power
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
    late = max(1, N ÷ 2):N # evaluate post-transient weights and prediction RMS over second half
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
