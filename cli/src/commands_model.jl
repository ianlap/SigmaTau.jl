# CLI commands for clock modeling, holdover, phase-noise conversion, and steering.

const KALMAN_MIN_TRAIN = 65 # MHDEV m = 1..16 requires 4*16 + 1 samples
const CSV_HOLDOVER = "source,train,tau,rms,quantile,worst,mean,n,limit,time_to_limit,claimed"
const CSV_PHASENOISE = "source,deviation,tau,dev,below,above"
const CSV_STEER = "source,tau,free,steered,predicted"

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
    return hold.drift ? sqrt(20.0) .* htdev(data, ms; ci=false).dev : sqrt(6.0) .* tdev(data, ms; ci=false).dev # TDEV/HTDEV holdover asymptote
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
            st("steers_rms", rms_finite(res.steers[(ntrain ÷ nstep + 1) * nstep:nstep:N])) # post-train steering epochs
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
