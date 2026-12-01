# Self-contained HTML stability report with inline CSS and SVG log-log plots.

const PALETTE = ["#0b6fb0", "#e69f00", "#009e73", "#cc79a7", "#9e1b32", "#56b4e9", "#d55e00", "#555555"]
const PLOT_W, PLOT_H = 760, 420
const MARGIN_L, MARGIN_R, MARGIN_T, MARGIN_B = 70, 16, 14, 46
const REPORT_STYLE = """
body{font:13px/1.5 system-ui,sans-serif;color:#1d1d1f;background:#fff;margin:32px auto;max-width:900px;padding:0 16px}
h1{font-size:22px;margin:0 0 4px}h2{font-size:16px;margin:28px 0 8px;border-bottom:1px solid #ddd;padding-bottom:4px}
.meta{color:#666;margin:0 0 16px}table{border-collapse:collapse;margin:8px 0 16px;font-size:12px}
th,td{text-align:left;padding:3px 8px;border-bottom:1px solid #eee;vertical-align:top}thead th{border-bottom:1px solid #bbb}
td.n{text-align:right;font-family:ui-monospace,monospace;white-space:nowrap}caption{text-align:left;font-weight:600;padding:4px 0}
dl{display:grid;grid-template-columns:max-content 1fr;gap:2px 16px;margin:0}dt{color:#666}dd{margin:0}
pre{font:11.5px ui-monospace,monospace;background:#f6f6f6;padding:8px 10px;white-space:pre-wrap;word-break:break-all}
svg{width:100%;height:auto}.results{break-inside:avoid}
@media print{body{margin:0;max-width:none}h2{break-after:avoid}svg{break-inside:avoid}}
"""

function html_escape(io::IO, s::AbstractString)
    for c in s
        c == '&' ? print(io, "&amp;") : c == '<' ? print(io, "&lt;") : c == '>' ? print(io, "&gt;") :
        c == '"' ? print(io, "&quot;") : print(io, c)
    end
end

function shell_quote(arg::String) # POSIX shell word: bare if safe, else single-quoted
    !isempty(arg) && all(c -> isletter(c) || isdigit(c) || c in "-_.,:/=+@%", arg) && return arg
    return "'" * replace(arg, "'" => "'\\''") * "'"
end

function sci(io::IO, x::Float64, digits::Int=4) # e-notation to `digits` sig figs, "–" if non-finite
    isfinite(x) || return print(io, "–")
    x == 0 && return print(io, "0")
    exp10_val = floor(Int, log10(abs(x)))
    mant = round(x / exp10(exp10_val); digits=digits - 1)
    if abs(mant) >= 10
        mant /= 10
        exp10_val += 1
    end
    print(io, round(mant; digits=digits - 1), 'e', exp10_val)
end

function plain(io::IO, x::Float64, digits::Int=5) # plain for moderate magnitudes, else e-notation
    (isfinite(x) && x != 0 && (abs(x) >= 1e5 || abs(x) < 1e-3)) && return sci(io, x, digits)
    isfinite(x) || return print(io, "–")
    val = round(x; sigdigits=digits)
    val == round(val) && abs(val) < 1e15 ? print(io, round(Int, val)) : print(io, val)
end

function duration_text(io::IO, seconds::Float64)
    if seconds < 120
        plain(io, seconds, 3)
        print(io, " s")
    elseif seconds < 7200
        plain(io, seconds / 60, 3)
        print(io, " min")
    elseif seconds < 3 * 86400
        plain(io, seconds / 3600, 3)
        print(io, " h")
    else
        plain(io, seconds / 86400, 3)
        print(io, " d")
    end
end

struct LogScale # maps decade [lo, hi] to pixel [a, b]
    lo::Int
    hi::Int
    a::Float64
    b::Float64
end
(s::LogScale)(v::Float64) = s.a + (log10(v) - s.lo) / (s.hi - s.lo) * (s.b - s.a)

function svg_plot(io::IO, results::Vector{StabilityResult}, labels::Vector{String}, ylabel::String)
    xs = Float64[]
    ys = Float64[]
    for res in results, i in eachindex(res.tau)
        isfinite(res.dev[i]) && res.dev[i] > 0 || continue
        push!(xs, res.tau[i])
        push!(ys, res.dev[i])
        if !isempty(res.ci)
            isfinite(res.ci[i].lo) && res.ci[i].lo > 0 && push!(ys, res.ci[i].lo)
            isfinite(res.ci[i].hi) && push!(ys, res.ci[i].hi)
        end
    end
    isempty(xs) && return
    x0 = floor(Int, log10(minimum(xs)))
    x1 = max(ceil(Int, log10(maximum(xs))), x0 + 1)
    y0 = floor(Int, log10(minimum(ys)))
    y1 = max(ceil(Int, log10(maximum(ys))), y0 + 1)
    px = LogScale(x0, x1, Float64(MARGIN_L), Float64(PLOT_W - MARGIN_R))
    py = LogScale(y1, y0, Float64(MARGIN_T), Float64(PLOT_H - MARGIN_B)) # decades run upwards
    print(io, "<svg xmlns=\"http://www.w3.org/2000/svg\" viewBox=\"0 0 ", PLOT_W, ' ', PLOT_H, "\" role=\"img\" font-family=\"sans-serif\" font-size=\"12\">")
    print(io, "<rect x=\"", MARGIN_L, "\" y=\"", MARGIN_T, "\" width=\"", PLOT_W - MARGIN_L - MARGIN_R, "\" height=\"", PLOT_H - MARGIN_T - MARGIN_B, "\" fill=\"#fff\" stroke=\"#999\"/>")
    for k in x0:x1
        x = px(exp10(k))
        print(io, "<line x1=\"", x, "\" x2=\"", x, "\" y1=\"", MARGIN_T, "\" y2=\"", PLOT_H - MARGIN_B, "\" stroke=\"#e4e4e4\"/>")
        print(io, "<text x=\"", x, "\" y=\"", PLOT_H - MARGIN_B + 16, "\" text-anchor=\"middle\">10<tspan dy=\"-5\" font-size=\"9\">", k, "</tspan></text>")
    end
    for k in y0:y1
        y = py(exp10(k))
        print(io, "<line x1=\"", MARGIN_L, "\" x2=\"", PLOT_W - MARGIN_R, "\" y1=\"", y, "\" y2=\"", y, "\" stroke=\"#e4e4e4\"/>")
        print(io, "<text x=\"", MARGIN_L - 6, "\" y=\"", y + 4, "\" text-anchor=\"end\">10<tspan dy=\"-5\" font-size=\"9\">", k, "</tspan></text>")
    end
    print(io, "<text x=\"", (MARGIN_L + PLOT_W - MARGIN_R) / 2, "\" y=\"", PLOT_H - 8, "\" text-anchor=\"middle\">Averaging time τ (s)</text>")
    print(io, "<text transform=\"translate(16 ", (MARGIN_T + PLOT_H - MARGIN_B) / 2, ") rotate(-90)\" text-anchor=\"middle\">")
    html_escape(io, ylabel)
    print(io, "</text>")
    legend = IOBuffer()
    for (j, res) in enumerate(results)
        color = PALETTE[mod1(j, length(PALETTE))]
        ok = [i for i in eachindex(res.tau) if isfinite(res.dev[i]) && res.dev[i] > 0]
        isempty(ok) && continue
        if !isempty(res.ci)
            band = [i for i in ok if isfinite(res.ci[i].lo) && res.ci[i].lo > 0 && isfinite(res.ci[i].hi)]
            if length(band) > 1
                print(io, "<polygon fill=\"", color, "\" fill-opacity=\"0.15\" stroke=\"none\" points=\"")
                for i in band
                    print(io, px(res.tau[i]), ',', py(res.ci[i].hi), ' ')
                end
                for i in reverse(band)
                    print(io, px(res.tau[i]), ',', py(res.ci[i].lo), ' ')
                end
                print(io, "\"/>")
            end
        end
        print(io, "<polyline fill=\"none\" stroke=\"", color, "\" stroke-width=\"2\" points=\"")
        for i in ok
            print(io, px(res.tau[i]), ',', py(res.dev[i]), ' ')
        end
        print(io, "\"/>")
        for i in ok
            print(io, "<circle r=\"2.5\" fill=\"", color, "\" cx=\"", px(res.tau[i]), "\" cy=\"", py(res.dev[i]), "\"/>")
        end
        ly = MARGIN_T + 8 + 18j
        print(legend, "<line x1=\"", PLOT_W - MARGIN_R - 110, "\" x2=\"", PLOT_W - MARGIN_R - 88, "\" y1=\"", ly, "\" y2=\"", ly, "\" stroke=\"", color, "\" stroke-width=\"2\"/>")
        print(legend, "<text x=\"", PLOT_W - MARGIN_R - 82, "\" y=\"", ly + 4, "\">")
        html_escape(legend, labels[j])
        print(legend, "</text>")
    end
    print(io, "<rect x=\"", PLOT_W - MARGIN_R - 118, "\" y=\"", MARGIN_T + 10, "\" width=\"110\" height=\"", 18 * length(results) + 6,
          "\" fill=\"#fff\" fill-opacity=\"0.9\" stroke=\"#ccc\"/>")
    write(io, take!(legend))
    print(io, "</svg>")
end

function html_result_table(io::IO, res::StabilityResult, label::String)
    has_ci, has_edf, has_nt = !isempty(res.ci), !isempty(res.edf), !isempty(res.noise_type)
    print(io, "<table class=\"results\"><caption>")
    html_escape(io, label)
    print(io, "</caption><thead><tr><th>τ (s)</th><th>σ</th>")
    has_ci && print(io, "<th>CI low</th><th>CI high</th>")
    has_edf && print(io, "<th>EDF</th>")
    has_nt && print(io, "<th>Noise</th>")
    print(io, "<th>Terms</th></tr></thead><tbody>")
    for i in eachindex(res.tau)
        print(io, "<tr><td class=\"n\">")
        plain(io, res.tau[i])
        print(io, "</td><td class=\"n\">")
        sci(io, res.dev[i], 4)
        if has_ci
            print(io, "</td><td class=\"n\">")
            sci(io, res.ci[i].lo, 3)
            print(io, "</td><td class=\"n\">")
            sci(io, res.ci[i].hi, 3)
        end
        if has_edf
            print(io, "</td><td class=\"n\">")
            plain(io, res.edf[i], 4)
        end
        if has_nt
            print(io, "</td><td>", String(res.noise_type[i]))
        end
        print(io, "</td><td class=\"n\">", res.neff[i], "</td></tr>")
    end
    print(io, "</tbody></table>")
end

function cmd_report(io::IO, opts::Options, data::PhaseData, args::Vector{String})
    results = analysis_results(opts, data)
    isempty(results) && throw(CLIError(EXIT_ANALYSIS, "the record is too short for any τ"))
    summary = summarize(data)
    src = source_name(opts, data)
    print(io, "<!doctype html>\n<html lang=\"en\"><head><meta charset=\"utf-8\"><meta name=\"viewport\" content=\"width=device-width, initial-scale=1\">")
    print(io, "<title>Stability report</title><style>", REPORT_STYLE, "</style></head><body>\n")
    print(io, "<h1>Frequency stability report</h1><p class=\"meta\">")
    html_escape(io, src)
    print(io, " · SigmaTau ", SIGMATAU_VERSION, "</p>\n<h2>Record</h2><dl>")
    print(io, "<dt>Source</dt><dd>")
    html_escape(io, src)
    print(io, "</dd><dt>Type</dt><dd>", quantity(opts), "</dd><dt>Samples</dt><dd>", summary.n, "</dd><dt>τ<sub>0</sub></dt><dd>")
    plain(io, Float64(data.tau0), 6)
    print(io, " s</dd><dt>Span</dt><dd>")
    duration_text(io, Float64(summary.span))
    print(io, "</dd><dt>Gaps</dt><dd>", summary.gaps, "</dd>")
    opts.filled > 0 && print(io, "<dt>Filled</dt><dd>", opts.filled, " (", share_text(opts.filled, summary.n), ")</dd>")
    print(io, "<dt>Outliers (5σ)</dt><dd>", length(summary.outliers), "</dd><dt>Drift / day</dt><dd>")
    sci(io, Float64(summary.drift_per_day), 3)
    print(io, "</dd><dt>Preprocessing</dt><dd>remove drift ", opts.remove_drift,
          opts.fillgaps ? ", gaps filled" : "", opts.remove_outliers ? ", outliers removed" : "",
          opts.reference_col > 0 ? ", minus column " * string(opts.reference_col) : "")
    if !(isnan(opts.range_start) && isnan(opts.range_end))
        print(io, ", seconds ")
        isnan(opts.range_start) ? print(io, "0") : plain(io, opts.range_start, 6)
        print(io, " to ")
        isnan(opts.range_end) ? print(io, "end") : plain(io, opts.range_end, 6)
    end
    print(io, "</dd></dl>\n<h2>Analysis</h2><dl><dt>Estimators</dt><dd>")
    for (k, res) in enumerate(results)
        k > 1 && print(io, ", ")
        print(io, registry_entry(res.deviation_type).label)
    end
    print(io, "</dd><dt>τ</dt><dd>", isempty(opts.m) ? opts.grid * " grid" : "m = " * join(string.(opts.m), ", "))
    if !isnan(opts.tau_min)
        print(io, ", from ")
        plain(io, opts.tau_min, 6)
        print(io, " s")
    end
    if !isnan(opts.tau_max)
        print(io, ", up to ")
        plain(io, opts.tau_max, 6)
        print(io, " s")
    end
    print(io, "</dd><dt>Confidence</dt><dd>")
    if opts.ci
        plain(io, 100 * opts.confidence, 3)
        print(io, " % (Greenhall EDF, χ² intervals)")
    else
        print(io, "off")
    end
    print(io, "</dd><dt>Bias correction</dt><dd>", opts.bias, "</dd><dt>Noise type</dt><dd>", opts.noise, "</dd></dl>\n<h2>Stability</h2>\n")
    for (axis, ylabel) in ((:sigma_y, "σy(τ)"), (:sigma_x, "σx(τ) (s)"))
        selected = StabilityResult[r for r in results if registry_entry(r.deviation_type).axis === axis]
        isempty(selected) && continue
        svg_plot(io, selected, String[registry_entry(r.deviation_type).label for r in selected], ylabel)
        print(io, '\n')
    end
    print(io, "<h2>Results</h2>\n")
    for res in results
        html_result_table(io, res, registry_entry(res.deviation_type).label)
        print(io, '\n')
    end
    print(io, "<h2>Reproduce</h2><pre>sigmatau")
    for i in eachindex(args)
        (args[i] in ("--out", "-o") || (i > 1 && args[i - 1] in ("--out", "-o"))) && continue
        print(io, ' ')
        html_escape(io, shell_quote(args[i]))
    end
    print(io, "</pre>\n</body></html>\n")
    return nothing
end
