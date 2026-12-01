# RecipesBase plot recipes for SigmaTau results, spectra, models, holdover, steering, and timescales.

module SigmaTauRecipesBaseExt

using SigmaTau
using SigmaTau: StabilityResult, StabilitySuite, SpectralResult,
                DynamicStabilityResult, HatResult, ci_lower, ci_upper, estimators,
                PowerLawFit, HoldoverResult, HoldoverPrediction, SteeringResult,
                SteeringPrediction, TimescaleResult, KalmanResult, powerlaw_sigma,
                _estimator_label
using RecipesBase

const _TIME = Set(e.name for e in estimators() if e.axis === :sigma_x) # estimators in seconds

function _decade_ticks(vals)
    lo, hi = Inf, -Inf
    for v in vals
        (isfinite(v) && v > 0) || continue
        lo = min(lo, v)
        hi = max(hi, v)
    end
    lo <= hi || return :auto
    return 10.0 .^ (floor(log10(lo)):ceil(log10(hi)))
end

_ordinate_values(r::StabilityResult) = Iterators.flatten((r.dev, ci_lower(r), ci_upper(r)))
_curve_label(h::HatResult, i) = h.names[i]
_curve_label(results, i) = _estimator_label(results[i].deviation_type)
_noise_name(alpha::Integer) = String(SigmaTau._NOISE_SYMBOLS[alpha + 5])
function _level(c)
    v = round(100c; digits=1)
    return string(isinteger(v) ? Int(v) : v, " %")
end

@recipe function f(res::StabilityResult)
    xscale --> :log10
    yscale --> :log10
    xlabel --> "Averaging Time τ (s)"
    ylabel --> _estimator_label(res.deviation_type)
    label  --> _estimator_label(res.deviation_type)
    seriestype := :path
    markershape --> :circle
    markersize  --> 3
    xticks --> _decade_ticks(res.tau)
    yticks --> _decade_ticks(_ordinate_values(res))
    minorgrid --> true
    gridalpha --> 0.2
    minorgridalpha --> 0.05
    ci_band = pop!(plotattributes, :ci_band, false) # consume custom attribute
    if !isempty(res.ci)
        lo, hi = res.dev .- ci_lower(res), ci_upper(res) .- res.dev
        if ci_band
            ribbon := (lo, hi)
        else
            yerror := (lo, hi)
        end
    end
    return res.tau, res.dev
end

@recipe f(suite::StabilitySuite) = suite.results

@recipe function f(results::AbstractVector{StabilityResult})
    xscale --> :log10
    yscale --> :log10
    xlabel --> "Averaging Time τ (s)"
    xticks --> _decade_ticks(Iterators.flatten(r.tau for r in results))
    minorgrid --> true
    gridalpha --> 0.2
    minorgridalpha --> 0.05
    is_time = [r.deviation_type in _TIME for r in results]
    split = any(is_time) && !all(is_time) # separate σ_y and σ_x panels when mixed
    if split
        layout --> (1, 2)
        size --> (800, 360)
        left_margin --> (5, :mm)
        bottom_margin --> (5, :mm)
    end
    for (i, r) in enumerate(results)
        same_axis = results[is_time .== is_time[i]]
        @series begin
            split && (subplot := 1 + is_time[i])
            label --> _curve_label(results, i)
            ylabel --> (is_time[i] ? "Deviation (s)" : "Deviation")
            yticks --> _decade_ticks(Iterators.flatten(_ordinate_values(q) for q in same_axis))
            r
        end
    end
end

@recipe function f(res::DynamicStabilityResult)
    title --> _estimator_label(res.deviation_type)
    z = map(v -> (isfinite(v) && v > 0) ? log10(v) : NaN, res.dev)
    log_tau = log10.(res.tau)
    kx = floor(Int, minimum(log_tau)):ceil(Int, maximum(log_tau))
    zfin = filter(isfinite, z)
    kz = isempty(zfin) ? (0:0) : (floor(Int, minimum(zfin)):ceil(Int, maximum(zfin)))
    xlabel --> "Averaging Time τ (s)"
    ylabel --> "Time t (s)"
    xticks --> (Float64.(kx), ["1e$k" for k in kx])
    zticks --> (Float64.(kz), ["1e$k" for k in kz])
    zguide --> "σ"
    labelled = length(res.t) <= 8
    for (i, tc) in enumerate(res.t)
        @series begin
            seriestype := :path3d
            label := labelled ? "t = $(round(tc; sigdigits=4)) s" : ""
            log_tau, fill(tc, length(log_tau)), z[i, :]
        end
    end
    return nothing
end

@recipe function f(res::SpectralResult)
    xscale --> :log10
    xlabel --> "Frequency f (Hz)"
    seriestype := :path
    keep = res.freq .> 0 # drop DC bin on log frequency axis
    xticks --> _decade_ticks(res.freq[keep])
    gridalpha --> 0.2
    minorgridalpha --> 0.05
    if res.spectral_type === :L
        label  --> "ℒ(f)"
        ylabel --> "ℒ(f) (dBc/Hz)"
        xminorgrid --> true
    else
        yscale --> :log10
        label  --> string(res.spectral_type)
        ylabel --> (res.spectral_type === :Sy ? "S_y(f) (1/Hz)" : "S_x(f) (s²/Hz)")
        yticks --> _decade_ticks(res.psd[keep])
        minorgrid --> true
    end
    return res.freq[keep], res.psd[keep]
end

@recipe function f(fit::PowerLawFit)
    is_spec = fit.source in (:Sy, :Sx, :Sphi, :L)
    g = isnan(fit.tau0) ? fit.x : sin.(π .* fit.x .* fit.tau0) ./ (π * fit.tau0)
    xscale --> :log10
    yscale --> :log10
    xlabel --> (is_spec ? "Frequency f (Hz)" : "Averaging Time τ (s)")
    ylabel --> (is_spec ? "S_y(f) (1/Hz)" : _estimator_label(fit.source))
    xticks --> _decade_ticks(fit.x)
    yticks --> _decade_ticks(Iterators.flatten((fit.y, fit.fit)))
    minorgrid --> true
    gridalpha --> 0.2
    minorgridalpha --> 0.05
    @series begin
        seriestype := :scatter
        label --> "measured"
        fit.x, fit.y
    end
    @series begin
        label --> "fit"
        fit.x, fit.fit
    end
    for (alpha, h) in zip(fit.alphas, fit.h)
        h > 0 || continue
        @series begin
            linestyle --> :dash
            label --> _noise_name(alpha)
            fit.x, is_spec ? h .* g .^ alpha :
                powerlaw_sigma(Dict(alpha => h), fit.x; deviation=fit.source, tau0=fit.tau0)
        end
    end
end

@recipe function f(h::Union{HoldoverResult,HoldoverPrediction})
    xscale --> :log10
    yscale --> :log10
    xlabel --> "Holdover Time τ (s)"
    ylabel --> "Time Error (s)"
    xticks --> _decade_ticks(h.tau)
    minorgrid --> true
    gridalpha --> 0.2
    minorgridalpha --> 0.05
    curves = h isa HoldoverResult ?
        [("RMS", h.rms, :solid), (_level(h.confidence) * " of trials within", h.quantile, :solid),
         ("worst", h.worst, :dot), ("Kalman σ", h.claimed, :dash)] :
        [[("σ", h.sigma, :solid), (_level(h.confidence) * " within", h.quantile, :solid)];
         [(_noise_name(alpha), sqrt.(h.budget[:, j]), :dash) for (j, alpha) in enumerate(h.alphas)]]
    filter!(c -> !isempty(c[2]), curves)
    yticks --> _decade_ticks(Iterators.flatten(c[2] for c in curves))
    for (name, y, style) in curves
        @series begin
            seriestype := :path
            linestyle --> style
            label --> name
            h.tau, y
        end
    end
    if isfinite(h.limit)
        @series begin
            seriestype := :hline
            linestyle --> :dashdot
            color --> :gray
            label --> "limit"
            [h.limit]
        end
    end
end

@recipe function f(p::SteeringPrediction)
    xscale --> :log10
    yscale --> :log10
    xlabel --> "Averaging Time τ (s)"
    ylabel --> "ADEV"
    label --> "steered, predicted"
    xticks --> _decade_ticks(p.tau)
    yticks --> _decade_ticks(p.adev)
    minorgrid --> true
    p.tau, p.adev
end

struct _Panel
    ylabel::String         # panel y-axis label
    y::Matrix{Float64}     # series columns (N, K)
    labels::Vector{String} # legend labels per column
    band::Vector{Float64}  # optional symmetric ±band half-width
end
_Panel(ylabel, y::AbstractVector, label; band=Float64[]) = _Panel(ylabel, reshape(y, :, 1), [label], band)
_Panel(ylabel, y::AbstractMatrix, labels) = _Panel(ylabel, y, labels, Float64[])

struct _Panels
    t::Vector{Float64}     # shared time axis [s]
    panels::Vector{_Panel} # stacked subplots
end

@recipe function f(p::_Panels)
    n = length(p.panels)
    layout --> (n, 1)
    link --> :x
    size --> (700, 220n + 60)
    left_margin --> (5, :mm)
    bottom_margin --> (5, :mm)
    for (i, panel) in enumerate(p.panels), j in axes(panel.y, 2)
        @series begin
            subplot := i
            seriestype := :path
            ylabel --> panel.ylabel
            xlabel --> (i == n ? "Time (s)" : "")
            label --> panel.labels[j]
            if j == 1 && !isempty(panel.band)
                ribbon := panel.band
                fillalpha --> 0.25
            end
            p.t, panel.y[:, j]
        end
    end
end

@recipe function f(r::SteeringResult)
    legend --> false
    t = (0:length(r.correction)-1) .* r.steered.tau0
    return _Panels(t, [_Panel("Phase (s)", r.steered.x, "steered"),
                       _Panel("Frequency Correction", r.correction, "correction")])
end

@recipe function f(r::TimescaleResult)
    names = r.comparisons.names
    panels = [_Panel("Clock − Scale (s)", r.x, names)]
    all(isnan, r.weights) || push!(panels, _Panel("Weight", r.weights, fill("", length(names))))
    return _Panels(r.t, panels)
end

@recipe function f(r::KalmanResult)
    np = SigmaTau._npoly(r.model)
    freq = [2; np+1:np+length(SigmaTau._fm_taus(r.model))]
    sigma(c) = [sqrt(max(sum(view(r.P, c, c, k)), 0.0)) for k in axes(r.P, 3)]
    legend --> false
    return _Panels(r.t, [_Panel("Phase (s)", r.x[:, 1], "phase"; band=sigma([1])),
                         _Panel("Frequency", vec(sum(view(r.x, :, freq); dims=2)), "frequency"; band=sigma(freq))])
end

end # module
