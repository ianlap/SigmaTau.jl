# CLI option table, argument parser, validator, and help renderer (trim-safe).

const COMMANDS = ["analyze", "check", "spectrum", "dynamic", "cross", "drift", "holdover", "steer", "timescale", "hat", "model", "phasenoise", "report", "live"]
const COMMAND_HELP = [
    ("analyze",    "FILE", "stability deviations σ(τ) with confidence intervals"),
    ("check",      "FILE", "read a record and summarize it (samples, span, gaps, outliers, drift and the statistics of its samples), with their histogram and autocorrelation on request"),
    ("spectrum",   "FILE", "Welch power spectral densities S_y(f) and S_x(f)"),
    ("dynamic",    "FILE", "dynamic ADEV or HDEV: σ(τ) in sliding windows"),
    ("cross",      "FILE --with FILE2", "two channels measuring one device: cross Allan deviation and cross-spectrum (or both channels in FILE: --column A,B)"),
    ("drift",      "FILE", "fit a frequency drift model: aging per day with its uncertainty"),
    ("holdover",   "FILE", "holdover test: the time error after a training stretch against holdover time, and the time to reach a limit"),
    ("steer",      "FILE", "steer the clock of a record to its reference in replay: σ(τ) free-running, steered and as the clock model predicts"),
    ("timescale",  "FILE --column LIST", "form a timescale from several clocks read against one reference: weights and stability"),
    ("hat",        "FILE --column LIST", "the stability of each of three or more clocks measured against one another: N-cornered hat or Groslambert covariance"),
    ("model",      "--synth N --clock-model R:Q1:Q2:Q3", "the σ(τ) that a clock noise model predicts (MDEV, ADEV and MHDEV), without a simulation"),
    ("phasenoise", "TABLE --carrier HZ", "the σ(τ) that a table of the phase noise ℒ(f), or of another spectrum, gives over its band"),
    ("live",       "SOURCE", "running σ(τ) from an instrument or the simulator, as JSON lines"),
    ("report",     "FILE", "self-contained HTML report: record, σ(τ) plots and tables (prints to PDF)"),
    ("completion", "SHELL", "print a shell completion script (bash, zsh, fish, powershell)"),
    ("version",    "",     "print the version"),
    ("help",       "[COMMAND]", "print this help, or a command's options"),
]

const SHELLS = ["bash", "zsh", "fish", "powershell"]
const FORMATS = ["table", "csv", "json"]
const INPUT_LAYOUTS = ["auto", "columns", "stable32", "timelab", "counter", "table", "bipm_utc", "rinex_clk"]
const DRIFTS = ["none", "linear", "quadratic"]
const BIASES = ["exact", "published", "stable32", "none"]
const GRIDS = ["octave", "half-octave", "quarter-octave", "decade", "half-decade", "all"]
const DYNAMIC_DEVS = ["dadev", "dhdev"]
const STEPS = ["best", "real"]
const DRIFT_MODELS = [String(m) for m in SigmaTau.DRIFT_MODELS]
const DRIFT_METHODS = [String(m) for m in SigmaTau.DRIFT_METHODS]
const TIMESCALES = ["at1", "at2", "ewfa", "greenhall", "jones_tryon", "stein"]
const NOISE_NAMES = ["WPM", "FPM", "WFM", "FFM", "RWFM", "FWFM", "RRFM"] # alpha = 2..-4
const NOISES = ["auto"; "fit"; NOISE_NAMES]
const HAT_DEVS = [String(d) for d in SigmaTau._HAT_DEVIATIONS]
const MASKS = [[String(m) for m in SigmaTau.TELECOM_MASKS]; "all"]
const QUANTITIES = ["phase", "frequency"]
const DENSITIES = ["L", "Sphi", "Sx", "Sy"]
const PHASENOISE_DEVS = [:adev, :mdev, :tdev, :hdev, :mhdev]
const RENAMED = [
    "--value-col" => "--column", "--value-cols" => "--column", "--clock" => "--column",
    "--time-col" => "--time-column", "--reference-col" => "--reference-column",
    "--model" => "--drift-model", "--noise-model" => "--clock-model", "--dev" => "--devs",
    "--detrend" => "--remove-drift", "--no-bias-correction" => "--bias none",
]

struct Opt
    long::String
    metavar::String         # "" for a boolean flag
    choices::Vector{String} # completion choices; empty = free
    path::Bool              # true if value is a file path
    help::String
    cmds::Vector{String}    # commands accepting this option
    short::String           # short alias e.g. "-o", or ""
end
Opt(long, metavar, choices, path, help, cmds) = Opt(long, metavar, choices, path, help, cmds, "")

const ANY = COMMANDS
const BATCH = filter(!=("live"), COMMANDS)        # one result per call
const CLOCK = filter(!=("phasenoise"), COMMANDS)  # record or clock model
const READS = filter(!=("model"), CLOCK)          # commands reading a record
const ALL = filter(!=("live"), READS)             # commands reading FILE or --synth
const TABULAR = filter(!=("report"), ALL)         # CSV/JSON output

const OPTS = [
    Opt("--synth", "N", String[], false, "use a synthetic N-sample record (white + random-walk FM) instead of FILE; for model, the length of the record whose averaging times it takes", filter(!=("live"), CLOCK)),
    Opt("--seed", "S", String[], false, "random seed for --synth and the live simulator (default 42)", READS),
    Opt("--clocks", "K", String[], false, "with --synth: simulate K clocks (2 to 64) against a perfect reference, each noisier than the last by a factor of 2; the analysis reads clock --column, timescale uses all K (default 4)", ALL),
    Opt("--clock-model", "R:Q1:Q2:Q3", String[], false, "with --synth: one clock's noise, white PM variance R (s²) and diffusion q1, q2, q3 (white FM, random-walk FM, random-run FM); repeat per clock, which sets the number of clocks. `model` predicts its σ(τ)", filter(!=("live"), CLOCK)),
    Opt("--phase", "", String[], false, "the values are phase in seconds (default)", READS),
    Opt("--freq", "", String[], false, "the values are fractional frequency", READS),
    Opt("--input-format", "FMT", INPUT_LAYOUTS, false, "file layout: auto (default), columns, stable32 (.phd/.frd), timelab (.tim), counter (SCPI readings), table (named columns), bipm_utc (BIPM UTC-UTC(k)), rinex_clk (RINEX clock file; pick the clock with --column)", ALL),
    Opt("--column", "COL", String[], false, "the clock's column: a 1-based number or the name in a table's first line (default 2, or in a table the column named phase / PPS / time error, else frequency); for timescale and hat, a comma list of two or more, and for cross of two; the clock of a RINEX clock file (G08, ALGO00CAN), or a list of them; with --synth --clocks, the simulated clock to read, 1 to K (default 1)", [ALL; "phasenoise"]),
    Opt("--nominal", "HZ", String[], false, "nominal frequency for readings in Hz (default: their mean, or for live the first reading, to 4 significant figures)", READS),
    Opt("--tau0", "SECONDS", String[], false, "sample interval τ₀ in seconds (default: from the file header or time column; 1 for --synth, model and live)", CLOCK),
    Opt("--time-column", "COL", String[], false, "time column, by 1-based number or name; 0 = none (default 1)", ALL),
    Opt("--reference-column", "COL", String[], false, "subtract this column, by number or name, from the clock's (clocks measured against one reference)", ALL),
    Opt("--header", "N", String[], false, "header lines to skip; '#' lines and a Stable32 header are skipped anyway", [ALL; "phasenoise"]),
    Opt("--delim", "CHAR", String[], false, "field delimiter (default: a comma where the first data line has one, a tab in a table or .tsv file, else blanks; '\\t' for tab)", [ALL; "phasenoise"]),
    Opt("--scaling", "X", String[], false, "multiply the values by X (1e-9 for nanoseconds)", ALL),
    Opt("--remove-drift", "MODE", DRIFTS, false, "fit and remove from the phase: none (default), linear (frequency offset) or quadratic (offset and linear frequency drift)", ALL),
    Opt("--fill-gaps", "", String[], false, "put the record on an even time grid and fill gaps and NaN readings", ALL),
    Opt("--keep-zeros", "", String[], false, "read the zeros of a Stable32 .phd/.frd file as readings, not gaps (quantized data)", ALL),
    Opt("--remove-outliers", "", String[], false, "replace 5σ outliers in frequency and fill them", ALL),
    Opt("--range", "A:B", String[], false, "analyze only seconds A to B from the first sample (either may be empty: 3600: or :86400)", ALL),
    Opt("--devs", "LIST", String[], false, "comma list of deviations (default adev,mdev,hdev,mhdev; for hat, adev); see below. For dynamic, one of adev (default) and hdev", ["analyze", "dynamic", "hat", "report", "live", "phasenoise"]),
    Opt("--grid", "GRID", GRIDS, false, "τ grid: octave (default), half-octave, quarter-octave, decade, half-decade, all", ["analyze", "dynamic", "cross", "steer", "hat", "report", "live"]),
    Opt("--m", "LIST", String[], false, "explicit averaging factors m (τ = m·τ₀), e.g. 1,2,4,10; replaces --grid. For check --acf, the one averaging factor of the autocorrelation (default 1)", ["analyze", "check", "cross", "steer", "hat", "report", "live"]),
    Opt("--tau-min", "SECONDS", String[], false, "leave out averaging times below SECONDS", ["analyze", "report"]),
    Opt("--tau-max", "SECONDS", String[], false, "leave out averaging times above SECONDS", ["analyze", "report"]),
    Opt("--confidence", "P", String[], false, "confidence level of the intervals (default 0.683); for holdover, the share of trials the quantile covers (default 0.95)", ["analyze", "hat", "report", "holdover"]),
    Opt("--no-ci", "", String[], false, "skip confidence intervals, EDF and noise identification", ["analyze", "report"]),
    Opt("--bias", "MODE", BIASES, false, "bias correction of the total estimators and Thêo1: exact (default), published (the published tables only), stable32 (what Stable32 applies to each) or none", ["analyze", "report"]),
    Opt("--noise", "TYPE", NOISES, false, "noise type behind the intervals and bias factors: auto (identified at each τ, the default), fit (the strongest term of the power-law model fitted to MHDEV) or one of WPM, FPM, WFM, FFM, RWFM, FWFM, RRFM for every τ", ["analyze", "report"]),
    Opt("--dead-time", "SECONDS", String[], false, "frequency readings with SECONDS unmeasured between them: divide the ADEV by the bias functions √(B2·B3). Needs --devs adev, --noise TYPE and --tau0, the averaging time of one reading", ["analyze"]),
    Opt("--spectrum", "", String[], false, "also return the spectrum (JSON only)", ["analyze"]),
    Opt("--fit", "", String[], false, "also return the power-law noise model fitted to MHDEV (JSON only); with holdover, the error that model predicts and each noise type's share", ["analyze", "holdover"]),
    Opt("--component", "NOISE:A:B", String[], false, "build the --fit model by hand: fit NOISE (WPM, FPM, WFM, FFM, RWFM, FWFM, RRFM or an α) on MHDEV between A and B seconds (either may be empty), after the components before it; repeat in order", ["analyze"]),
    Opt("--mask", "NAME", MASKS, false, "check MTIE and TDEV against an ITU-T wander mask, or all of them: G811, G8262_opt1, G8272_PRTC_A, G8272_PRTC_B, G823_SSU ..., all; JSON gains the limits and the checks, CSV a verdict on stderr", ["analyze"]),
    Opt("--nperseg", "N", String[], false, "Welch segment length (default: largest power of 2 ≤ N/4)", ["analyze", "spectrum", "cross"]),
    Opt("--with", "FILE2", String[], true, "the second channel, read with the same options as FILE; or give both channels as --column A,B of FILE", ["cross"]),
    Opt("--window", "N", String[], false, "window length in samples (default: largest power of 2 ≤ N/8)", ["dynamic"]),
    Opt("--step", "N", String[], false, "window step in samples (default window/2)", ["dynamic"]),
    Opt("--pairs", "", String[], false, "the three --column are the differences A−B, B−C and C−A, each measured on its own, not clocks read against one reference", ["hat"]),
    Opt("--no-reference", "", String[], false, "leave the reference out: the hat of the clocks' differences from one another alone (three or more clocks)", ["hat"]),
    Opt("--covariance", "", String[], false, "the Groslambert covariance of the difference records in place of the hat: ADEV, with the noise of each --pairs record's instrument kept out", ["hat"]),
    Opt("--klts", "", String[], false, "--covariance with the interval of Lantz et al. (2019), for three clocks, given also where a clock is not resolved", ["hat"]),
    Opt("--algorithm", "ALG", TIMESCALES, false, "at1 (default, inverse-variance weights), at2 (at1 with a Kalman frequency update), ewfa (equal weights), or greenhall / jones_tryon / stein (Kalman scales on clock models fitted from the data; need 3+ clocks)", ["timescale"]),
    Opt("--pivot", "K", String[], false, "clock whose reading gives the greenhall, jones_tryon or stein scale, 1 to the number of clocks (default 1)", ["timescale"]),
    Opt("--steps", "MODE", STEPS, false, "at2 only: detect clock frequency steps; best recomputes the scale from the step, real keeps the values already issued and corrects forward", ["timescale"]),
    Opt("--flicker", "", String[], false, "greenhall and jones_tryon only: keep each clock's flicker FM and flicker PM as Markov states where the fit finds them, instead of folding flicker PM into the reading noise", ["timescale"]),
    Opt("--fitted-models", "", String[], false, "with --synth, greenhall, jones_tryon and stein: fit the clock models from the simulated readings, as for a file, in place of the models the clocks were simulated from", ["timescale"]),
    Opt("--wmax", "W", String[], false, "largest weight one clock may take, 0 to 1 (default 1, no cap)", ["timescale"]),
    Opt("--train", "SECONDS", String[], false, "training stretch the frequency is learned on (default: a quarter of the record); for steer, the stretch the clock model is fitted to, with results from its end on", ["holdover", "steer"]),
    Opt("--grow", "K", String[], false, "in place of --train: a stretch K times each holdover time (2, or 3 with --fit-drift, is the test behind TDEV and HTDEV)", ["holdover"]),
    Opt("--times", "LIST", String[], false, "holdover times in seconds, e.g. 60,3600,14400 (default: the octave multiples of τ₀ up to the training stretch)", ["holdover"]),
    Opt("--tau", "LIST", String[], false, "the averaging times in seconds (default: 1, 2 and 5 in each decade from 1/f_h to 0.1/f₁, for a band from f₁ to f_h)", ["phasenoise"]),
    Opt("--fit-drift", "", String[], false, "fit a parabola to the stretch, so the frequency drift is learned and carried on (default: a line); for steer, a drift state in the clock model, steered out", ["holdover", "steer"]),
    Opt("--no-anchor", "", String[], false, "start from the fit's value at the end of the stretch, not from the last reading", ["holdover"]),
    Opt("--kalman", "", String[], false, "predict with a Kalman filter in place of the least-squares fit; its clock model is fitted to the first training stretch alone, and `claimed` is the error the filter itself expects", ["holdover"]),
    Opt("--limit", "SECONDS", String[], false, "also give the holdover time at which the error reaches SECONDS (1e-6 for a microsecond)", ["holdover"]),
    Opt("--time-constant", "SECONDS", String[], false, "time constant of a critically damped loop: gains by pole placement", ["steer"]),
    Opt("--integral", "", String[], false, "with --time-constant: a third gain, on the running sum of the phase", ["steer"]),
    Opt("--cost", "P:F:U", String[], false, "in place of --time-constant: the gains that minimize P·phase² + F·frequency² + U·steer² (LQG), e.g. 1e-3:1e-3:1e12", ["steer"]),
    Opt("--interval", "SECONDS", String[], false, "seconds between steers, a whole multiple of τ₀ (default τ₀)", ["steer"]),
    Opt("--quantity", "Q", QUANTITIES, false, "phase or frequency: the samples the statistics, --histogram and --acf describe (default: those of the record)", ["check"]),
    Opt("--histogram", "", String[], false, "the histogram of the samples; with CSV, its bins in place of the summary", ["check"]),
    Opt("--bins", "N", String[], false, "number of histogram bins (default: Scott's rule, at most 1000)", ["check"]),
    Opt("--acf", "", String[], false, "the autocorrelation of the samples at averaging factor --m; with CSV, its lags in place of the summary", ["check"]),
    Opt("--lags", "K", String[], false, "largest autocorrelation lag (default: half the series, at most 1000)", ["check"]),
    Opt("--drift-model", "MODEL", DRIFT_MODELS, false, "linear (default), quadratic, log (a·ln(1+b·t)+c) or diffusion (a+b·√(t+c))", ["drift"]),
    Opt("--method", "METHOD", DRIFT_METHODS, false, "estimator of the linear drift model: frequency_fit (default, a least-squares line through the frequency), phase_fit (a least-squares parabola through the phase), bisection (the three-point fit), second_difference (mean second difference of the phase) or four_point", ["drift"]),
    Opt("--carrier", "HZ", String[], false, "carrier frequency ν₀ in Hz, which ℒ(f) and S_φ(f) need", ["phasenoise"]),
    Opt("--density", "S", DENSITIES, false, "the spectral density that the table holds: L (default, ℒ(f) in dBc/Hz), Sphi (S_φ(f) in rad²/Hz), Sx (S_x(f) in s²/Hz) or Sy (S_y(f) in 1/Hz)", ["phasenoise"]),
    Opt("--band", "A:B", String[], false, "integrate from A to B hertz only, inside the table (default: the whole table)", ["phasenoise"]),
    Opt("--hz", "", String[], false, "readings are counter frequencies in Hz, against --nominal", ["live"]),
    Opt("--query", "CMD", String[], false, "SCPI query sent before every reading, e.g. READ? (default: READ? for tcp://, none otherwise)", ["live"]),
    Opt("--every", "N", String[], false, "write a line every N readings (default 1)", ["live"]),
    Opt("--count", "N", String[], false, "stop after N readings (default: when the source ends)", ["live"]),
    Opt("--fast", "", String[], false, "run the simulator flat out instead of one reading per τ₀", ["live"]),
    Opt("--series", "N", String[], false, "include up to N record points in the JSON (default 0)", TABULAR),
    Opt("--format", "FMT", FORMATS, false, "table (the default at a terminal: aligned, 4 significant digits), csv (the default in a pipe or with --out) or json; for model, json alone", [TABULAR; "model"; "phasenoise"]),
    Opt("--out", "PATH", String[], true, "write to PATH instead of stdout", BATCH, "-o"),
    Opt("--quiet", "", String[], false, "no informational messages on stderr", ANY, "-q"),
    Opt("--help", "", String[], false, "show this command's options", ANY),
]

mutable struct Options
    command::String
    input::String
    synth::Int
    seed::Int
    freq::Bool
    tau0::Float64                 # NaN = from file
    time_col::Int
    value_col::Int
    reference_col::Int            # 0 = none
    header::Int
    delim::Char                   # '\0' = auto
    scaling::Float64
    fillgaps::Bool
    keep_zeros::Bool
    remove_outliers::Bool
    devs::Vector{Symbol}
    grid::String
    m::Vector{Int}                # empty = use grid
    ci::Bool
    confidence::Float64
    bias::String
    noise::String
    spectrum::Bool
    nperseg::Int                  # 0 = default
    dev::String
    window::Int                   # 0 = default
    step::Int                     # 0 = window ÷ 2
    series::Int
    format::String
    out::String
    quiet::Bool
    help::Bool
    remove_drift::String
    removed_offset::Float64       # NaN = none
    removed_drift::Float64        # [1/day]
    input_format::String
    column::String                # clock by name; "" = by number
    columns::Vector{String}       # raw --column entries
    time_column::String
    reference_column::String
    nominal::Float64              # NaN = from readings
    columns_set::Bool
    measured::BitVector           # un-filled mask from format readers
    with::String                  # cross: second channel file
    phase_given::Bool
    model::String
    method::String                # drift: linear estimator
    hz::Bool
    query::String                 # "\0" = source default
    every::Int
    count::Int                    # 0 = until EOF
    fast::Bool
    range_start::Float64          # [s], NaN = open
    range_end::Float64
    tau_min::Float64              # [s], NaN = open
    tau_max::Float64
    fit::Bool
    value_cols::Vector{Int}       # timescale / hat / cross columns
    algorithm::String
    wmax::Float64
    components::Vector{Tuple{Int,Float64,Float64}} # (alpha, tau_lo, tau_hi)
    clocks::Int                   # 0 = unset
    clock::Int                    # 1-based simulated clock index
    models::Vector{NTuple{4,Float64}} # (R, q1, q2, q3) per clock
    mask::String
    pivot::Int                    # 1-based Kalman pivot clock
    steps::String                 # at2 step detection; "" = off
    train::Float64                # [s], NaN = N÷4 * tau0
    taus::Vector{Float64}         # holdover / phasenoise times [s]
    fit_drift::Bool
    anchor::Bool
    limit::Float64                # [s], NaN = none
    grow::Int                     # 0 = use --train
    kalman::Bool
    flicker::Bool
    fitted::Bool
    time_constant::Float64        # [s], NaN = unset
    integral::Bool
    cost::Vector{Float64}         # [phase, freq, steer] LQG weights
    interval::Float64             # [s], NaN = tau0
    quantity::String              # check: "" = record quantity
    histogram::Bool
    bins::Int                     # 0 = Scott's rule
    acf::Bool
    lags::Int                     # -1 = default
    pairs::Bool
    reference::Bool
    covariance::Bool
    klts::Bool
    dead_time::Float64            # [s]
    carrier::Float64              # [Hz], NaN = unset
    density::String               # L | Sphi | Sx | Sy
    band::Vector{Float64}         # [f_lo, f_hi] Hz
    note::String                  # stderr note printed after output
    filled::Int                   # samples filled by --fill-gaps
end

Options() = Options("", "", 0, 42, false, NaN, 1, 2, 0, 0, '\0', 1.0, false, false, false,
                    collect(Symbol, DEFAULT_DEVIATIONS), "octave", Int[], true,
                    Float64(DEFAULT_CONFIDENCE), "exact", "auto", false, 0, "dadev", 0, 0, 0, "", "", false, false,
                    "none", NaN, NaN, "auto", "", String[], "", "", NaN, false, falses(0), "", false, "linear", "frequency_fit",
                    false, "\0", 1, 0, false, NaN, NaN, NaN, NaN, false, Int[], "at1", 1.0,
                    Tuple{Int,Float64,Float64}[], 0, 1, NTuple{4,Float64}[], "", 1, "",
                    NaN, Float64[], false, true, NaN, 0, false, false, false,
                    NaN, false, Float64[], NaN, "", false, 0, false, -1, false, true, false, false, 0.0, NaN, "L", Float64[], "", 0)

quantity(opts::Options) = opts.freq ? "frequency" : "phase"
correct_bias(opts::Options) = opts.bias == "exact" ? true : opts.bias == "none" ? false : Symbol(opts.bias)

function find_opt(name::String)
    for opt in OPTS
        opt.long == name && return opt
    end
    return nothing
end

function long_form(arg::String)
    for opt in OPTS
        !isempty(opt.short) && opt.short == arg && return opt.long
    end
    return arg
end

function edit_distance(a::String, b::String)::Int # plain loops for --trim
    xs = collect(a)
    ys = collect(b)
    prev = collect(0:length(ys))
    cur = zeros(Int, length(ys) + 1)
    for i in eachindex(xs)
        cur[1] = i
        for j in eachindex(ys)
            cur[j + 1] = min(prev[j + 1] + 1, cur[j] + 1, prev[j] + (xs[i] == ys[j] ? 0 : 1))
        end
        prev, cur = cur, prev
    end
    return prev[length(ys) + 1]
end

function did_you_mean(name::String, names::Vector{String})::String
    for (old, new) in RENAMED
        old == name && return "; it is now " * new
    end
    bare = String(lstrip(==('-'), name))
    best = ""
    best_dist = length(bare) <= 4 ? 2 : 3
    for candidate in names
        dist = edit_distance(bare, String(lstrip(==('-'), candidate)))
        if dist < best_dist
            best = candidate
            best_dist = dist
        end
    end
    return isempty(best) ? "" : "; did you mean " * best * "?"
end

function parse_int(s::String, flag::String)
    val = tryparse(Int, s)
    val === nothing && throw(usage_error(flag * " expects an integer, got \"" * s * "\""))
    return val
end

function parse_float(s::String, flag::String)
    val = tryparse(Float64, s)
    (val === nothing || !isfinite(val)) && throw(usage_error(flag * " expects a finite number, got \"" * s * "\""))
    return val
end

function parse_noise_model!(opts::Options, s::String)
    parts = split(s, ':')
    length(parts) == 4 || throw(usage_error("--clock-model expects R:Q1:Q2:Q3, got \"" * s * "\""))
    vals = Float64[parse_float(String(p), "--clock-model") for p in parts]
    all(>=(0), vals) || throw(usage_error("--clock-model levels must not be negative"))
    push!(opts.models, (vals[1], vals[2], vals[3], vals[4]))
end

function parse_cost(s::String)
    parts = split(s, ':')
    length(parts) == 3 || throw(usage_error("--cost expects P:F:U, got \"" * s * "\""))
    vals = Float64[parse_float(String(p), "--cost") for p in parts]
    vals[1] > 0 && vals[2] >= 0 && vals[3] > 0 ||
        throw(usage_error("--cost: the phase and steer weights must be positive and the frequency weight not negative"))
    return vals
end

function parse_component!(opts::Options, s::String)
    parts = split(s, ':')
    length(parts) == 3 || throw(usage_error("--component expects NOISE:A:B, got \"" * s * "\""))
    name = String(parts[1])
    alpha = tryparse(Int, name)
    alpha === nothing && (alpha = noise_alpha(uppercase(name)))
    alpha === nothing && throw(usage_error("--component: unknown noise \"" * name * "\"; use " * join(NOISE_NAMES, ", ") * " or an α"))
    lo = isempty(parts[2]) ? NaN : parse_float(String(parts[2]), "--component")
    hi = isempty(parts[3]) ? NaN : parse_float(String(parts[3]), "--component")
    push!(opts.components, (alpha, lo, hi))
    opts.fit = true
end

function parse_band(s::String)
    parts = split(s, ':')
    length(parts) == 2 || throw(usage_error("--band expects A:B in hertz, got \"" * s * "\""))
    vals = Float64[parse_float(String(p), "--band") for p in parts]
    0 < vals[1] < vals[2] || throw(usage_error("--band expects two rising frequencies above 0 Hz"))
    return vals
end

function parse_range!(opts::Options, s::String)
    colon = findfirst(==(':'), s)
    colon === nothing && throw(usage_error("--range expects START:END in seconds, got \"" * s * "\""))
    a, b = s[1:prevind(s, colon)], s[nextind(s, colon):end]
    opts.range_start = isempty(a) ? NaN : parse_float(String(a), "--range")
    opts.range_end = isempty(b) ? NaN : parse_float(String(b), "--range")
    !isnan(opts.range_start) && !isnan(opts.range_end) && opts.range_end <= opts.range_start &&
        throw(usage_error("--range end must be after its start"))
    return opts
end

noise_alpha(s::String) = get(SigmaTau._NOISE_ALPHA, Symbol(s), nothing)

function noise_choice(s::String)
    alpha = noise_alpha(s)
    return alpha === nothing ? check_choice(s, "--noise", NOISES) : NOISE_NAMES[3 - alpha]
end

function check_choice(s::String, flag::String, choices::Vector{String})
    s in choices || throw(usage_error(flag * " must be one of " * join(choices, ", ") * ", got \"" * s * "\""))
    return s
end

estimator_names() = String[String(e.name) for e in estimators()]

function parse_devs(s::String)
    names = estimator_names()
    devs = Symbol[]
    for tok in split(s, ',')
        item = String(strip(tok))
        isempty(item) && continue
        item in DYNAMIC_DEVS &&
            throw(usage_error(item * " is a dynamic deviation; use `sigmatau dynamic --devs " * item[2:end] * "`"))
        item in names || throw(usage_error("unknown deviation \"" * item * "\"; valid: " * join(names, ", ")))
        push!(devs, Symbol(item))
    end
    isempty(devs) && throw(usage_error("--devs: no deviations given"))
    return devs
end

function dynamic_dev(s::String)
    s in ("adev", "dadev") && return "dadev"
    s in ("hdev", "dhdev") && return "dhdev"
    throw(usage_error("dynamic --devs takes one of adev and hdev, got \"" * s * "\""))
end

function parse_m(s::String)
    ms = Int[]
    for tok in split(s, ',')
        item = String(strip(tok))
        isempty(item) && continue
        val = tryparse(Int, item)
        (val === nothing || val < 1) && throw(usage_error("--m expects positive integers, got \"" * item * "\""))
        push!(ms, val)
    end
    isempty(ms) && throw(usage_error("--m: no averaging factors given"))
    return sort!(unique!(ms))
end

function parse_taus(s::String, flag::String)
    taus = Float64[]
    for tok in split(s, ',')
        val = parse_float(String(strip(tok)), flag)
        val > 0 || throw(usage_error(flag * " expects positive times in seconds"))
        push!(taus, val)
    end
    return sort!(unique!(taus))
end

function parse_delim(s::String)
    s == "\\t" && return '\t'
    length(s) == 1 || throw(usage_error("--delim expects one character, got \"" * s * "\""))
    return s[1]
end

function set_option!(opts::Options, name::String, val::String)
    if name == "--synth"
        opts.synth = parse_int(val, name)
    elseif name == "--seed"
        opts.seed = parse_int(val, name)
    elseif name == "--clocks"
        opts.clocks = parse_int(val, name)
    elseif name == "--clock-model"
        parse_noise_model!(opts, val)
    elseif name == "--tau0"
        opts.tau0 = parse_float(val, name)
    elseif name == "--input-format"
        opts.input_format = check_choice(val, name, INPUT_LAYOUTS)
    elseif name == "--column"
        opts.columns = String[strip(c) for c in split(val, ',')]
    elseif name == "--nominal"
        opts.nominal = parse_float(val, name)
    elseif name == "--time-column"
        opts.time_column = val
    elseif name == "--reference-column"
        opts.reference_column = val
    elseif name == "--header"
        opts.header = parse_int(val, name)
        opts.columns_set = true
    elseif name == "--delim"
        opts.delim = parse_delim(val)
    elseif name == "--scaling"
        opts.scaling = parse_float(val, name)
    elseif name == "--remove-drift"
        opts.remove_drift = check_choice(val, name, DRIFTS)
    elseif name == "--bias"
        opts.bias = check_choice(val, name, BIASES)
    elseif name == "--noise"
        opts.noise = noise_choice(val)
    elseif name == "--devs"
        opts.command == "dynamic" ? (opts.dev = dynamic_dev(val)) : (opts.devs = parse_devs(val))
    elseif name == "--grid"
        tau_mode(val)
        opts.grid = val
    elseif name == "--m"
        opts.m = parse_m(val)
    elseif name == "--confidence"
        opts.confidence = parse_float(val, name)
    elseif name == "--range"
        parse_range!(opts, val)
    elseif name == "--component"
        parse_component!(opts, val)
    elseif name == "--tau-min"
        opts.tau_min = parse_float(val, name)
    elseif name == "--tau-max"
        opts.tau_max = parse_float(val, name)
    elseif name == "--nperseg"
        opts.nperseg = parse_int(val, name)
    elseif name == "--window"
        opts.window = parse_int(val, name)
    elseif name == "--step"
        opts.step = parse_int(val, name)
    elseif name == "--drift-model"
        opts.model = check_choice(val, name, DRIFT_MODELS)
    elseif name == "--quantity"
        opts.quantity = check_choice(val, name, QUANTITIES)
    elseif name == "--bins"
        opts.bins = parse_int(val, name)
        opts.bins >= 1 || throw(usage_error("--bins must be 1 or more"))
    elseif name == "--lags"
        opts.lags = parse_int(val, name)
        opts.lags >= 0 || throw(usage_error("--lags must be 0 or more"))
    elseif name == "--method"
        opts.method = check_choice(val, name, DRIFT_METHODS)
    elseif name == "--train"
        opts.train = parse_float(val, name)
    elseif name == "--grow"
        opts.grow = parse_int(val, name)
    elseif name == "--times" || name == "--tau"
        opts.taus = parse_taus(val, name)
    elseif name == "--limit"
        opts.limit = parse_float(val, name)
    elseif name == "--time-constant"
        opts.time_constant = parse_float(val, name)
    elseif name == "--cost"
        opts.cost = parse_cost(val)
    elseif name == "--interval"
        opts.interval = parse_float(val, name)
    elseif name == "--carrier"
        opts.carrier = parse_float(val, name)
    elseif name == "--density"
        opts.density = check_choice(val, name, DENSITIES)
    elseif name == "--band"
        opts.band = parse_band(val)
    elseif name == "--algorithm"
        opts.algorithm = check_choice(val, name, TIMESCALES)
    elseif name == "--wmax"
        opts.wmax = parse_float(val, name)
    elseif name == "--pivot"
        opts.pivot = parse_int(val, name)
    elseif name == "--steps"
        opts.steps = check_choice(val, name, STEPS)
    elseif name == "--series"
        opts.series = parse_int(val, name)
    elseif name == "--query"
        opts.query = val
    elseif name == "--every"
        opts.every = parse_int(val, name)
    elseif name == "--count"
        opts.count = parse_int(val, name)
    elseif name == "--format"
        opts.command == "model" && val != "json" && throw(usage_error("model writes JSON only"))
        opts.format = check_choice(val, name, FORMATS)
    elseif name == "--out"
        opts.out = val
    elseif name == "--with"
        opts.with = val
    elseif name == "--mask"
        opts.mask = check_choice(val, name, MASKS)
    elseif name == "--dead-time"
        opts.dead_time = parse_float(val, name)
    else
        throw(usage_error("option " * name * " takes no value"))
    end
    return opts
end

function set_flag!(opts::Options, name::String)
    if name == "--phase"
        opts.freq = false
        opts.phase_given = true
    elseif name == "--freq"
        opts.freq = true
    elseif name == "--fill-gaps"
        opts.fillgaps = true
    elseif name == "--keep-zeros"
        opts.keep_zeros = true
    elseif name == "--remove-outliers"
        opts.remove_outliers = true
    elseif name == "--no-ci"
        opts.ci = false
    elseif name == "--spectrum"
        opts.spectrum = true
    elseif name == "--hz"
        opts.hz = true
    elseif name == "--fast"
        opts.fast = true
    elseif name == "--fit"
        opts.fit = true
    elseif name == "--histogram"
        opts.histogram = true
    elseif name == "--acf"
        opts.acf = true
    elseif name == "--fit-drift"
        opts.fit_drift = true
    elseif name == "--no-anchor"
        opts.anchor = false
    elseif name == "--kalman"
        opts.kalman = true
    elseif name == "--integral"
        opts.integral = true
    elseif name == "--flicker"
        opts.flicker = true
    elseif name == "--fitted-models"
        opts.fitted = true
    elseif name == "--pairs"
        opts.pairs = true
    elseif name == "--no-reference"
        opts.reference = false
    elseif name == "--covariance"
        opts.covariance = true
    elseif name == "--klts"
        opts.klts = true
    elseif name == "--quiet"
        opts.quiet = true
    elseif name == "--help"
        opts.help = true
    end
    return opts
end

function parse_args!(opts::Options, args::Vector{String})
    i = 2
    n = length(args)
    while i <= n
        arg = long_form(args[i])
        if arg == "-h"
            opts.help = true
        elseif startswith(arg, "--")
            eq = findfirst(==('='), arg)
            name = eq === nothing ? arg : arg[1:prevind(arg, eq)]
            opt = find_opt(name)
            opt === nothing && throw(usage_error("unknown option " * name * did_you_mean(name, String[o.long for o in OPTS if opts.command in o.cmds])))
            opts.command in opt.cmds || throw(usage_error(name * " does not apply to `" * opts.command * "`"))
            if isempty(opt.metavar)
                eq === nothing || throw(usage_error("option " * name * " takes no value"))
                set_flag!(opts, name)
            elseif eq !== nothing
                set_option!(opts, name, arg[nextind(arg, eq):end])
            else
                i < n || throw(usage_error("option " * name * " needs a value"))
                set_option!(opts, name, args[i + 1])
                i += 1
            end
        elseif startswith(arg, "-") && arg != "-"
            throw(usage_error("unknown option " * arg))
        else
            isempty(opts.input) || throw(usage_error("unexpected argument \"" * arg * "\" (one FILE per call)"))
            opts.input = arg
        end
        i += 1
    end
    opts.help && return opts
    set_columns!(opts)
    ("--phase" in args && "--freq" in args) && throw(usage_error("give only one of --phase and --freq"))
    if opts.command == "live"
        isempty(opts.input) && throw(usage_error("live: give a SOURCE: sim, tcp://HOST:PORT or a device path"))
        opts.hz && opts.freq && throw(usage_error("give only one of --freq and --hz"))
        opts.every >= 1 || throw(usage_error("--every must be 1 or more"))
        opts.count >= 0 || throw(usage_error("--count must be 0 or more"))
    elseif opts.command == "model"
        isempty(opts.input) && opts.synth > 0 && !isempty(opts.models) ||
            throw(usage_error("model: give --synth N and a clock with --clock-model R:Q1:Q2:Q3, and no FILE"))
    elseif opts.command == "phasenoise"
        isempty(opts.input) && throw(usage_error("phasenoise: give the TABLE of the spectrum (see `sigmatau help phasenoise`)"))
        opts.density in ("L", "Sphi") && isnan(opts.carrier) && throw(usage_error("phasenoise: ℒ(f) and S_φ(f) need the carrier frequency, --carrier HZ"))
        isnan(opts.carrier) || opts.carrier > 0 || throw(usage_error("--carrier must be positive"))
        all(in(PHASENOISE_DEVS), opts.devs) || throw(usage_error("phasenoise converts to " * join(String[String(d) for d in PHASENOISE_DEVS], ", ")))
    elseif isempty(opts.input) && opts.synth <= 0
        throw(usage_error(opts.command * ": give a FILE or --synth N (see `sigmatau help " * opts.command * "`)"))
    end
    !isempty(opts.input) && opts.synth > 0 && throw(usage_error("give either a FILE or --synth, not both"))
    if opts.synth <= 0
        (opts.clocks != 0 || !isempty(opts.models)) && throw(usage_error("--clocks and --clock-model go with --synth"))
    else
        nmodels = length(opts.models)
        nmodels <= 64 || throw(usage_error("--clock-model: at most 64 clocks"))
        nmodels > 0 && opts.clocks != 0 && opts.clocks != nmodels && throw(usage_error("--clocks is " * string(opts.clocks) * " but " * string(nmodels) * " --clock-model were given"))
        nmodels == 0 && opts.clocks != 0 && !(2 <= opts.clocks <= 64) && throw(usage_error("--clocks must be between 2 and 64"))
        1 <= opts.clock <= max(opts.clocks, nmodels, 1) || throw(usage_error("--column must be between 1 and the number of simulated clocks"))
        opts.clocks == 0 && nmodels == 0 && opts.clock != 1 && throw(usage_error("--column with --synth picks one of several clocks: add --clocks"))
    end
    opts.command == "cross" && (isempty(opts.with) == isempty(opts.value_cols) || opts.synth > 0) &&
        throw(usage_error("cross: give FILE and the second channel with --with FILE2, or both channels as --column A,B"))
    0 < opts.confidence < 1 || throw(usage_error("--confidence must be between 0 and 1"))
    opts.method == "frequency_fit" || opts.model == "linear" ||
        throw(usage_error("--method " * opts.method * " estimates a linear drift and goes with --drift-model linear"))
    (isnan(opts.train) || opts.train > 0) && (isnan(opts.limit) || opts.limit > 0) ||
        throw(usage_error("--train and --limit must be positive"))
    opts.grow == 0 || isnan(opts.train) && opts.grow > 1 + opts.fit_drift ||
        throw(usage_error("--grow goes without --train and is 2 or more, 3 or more with --fit-drift"))
    opts.kalman && (opts.fit || !opts.anchor || opts.grow > 0) &&
        throw(usage_error("--kalman goes with none of --fit, --no-anchor and --grow"))
    if opts.command == "steer"
        isnan(opts.time_constant) == isempty(opts.cost) && throw(usage_error("steer: give one of --time-constant SECONDS and --cost P:F:U"))
        (isnan(opts.time_constant) || opts.time_constant > 0) && (isnan(opts.interval) || opts.interval > 0) ||
            throw(usage_error("--time-constant and --interval must be positive"))
        opts.integral && isnan(opts.time_constant) && throw(usage_error("--integral goes with --time-constant"))
    end
    if opts.command == "timescale"
        0 < opts.wmax <= 1 || throw(usage_error("--wmax must be above 0 and at most 1"))
        isempty(opts.steps) || opts.algorithm == "at2" || throw(usage_error("--steps needs --algorithm at2"))
        kalman = opts.algorithm in ("greenhall", "jones_tryon", "stein")
        opts.fitted && !(kalman && opts.synth > 0) &&
            throw(usage_error("--fitted-models goes with --synth and --algorithm greenhall, jones_tryon or stein: the models of a file's clocks are always fitted"))
        opts.flicker && opts.synth > 0 && !opts.fitted &&
            throw(usage_error("--flicker fits flicker states: with --synth, add --fitted-models"))
    end
    opts.nperseg >= 0 || throw(usage_error("--nperseg must be positive"))
    opts.window >= 0 && opts.step >= 0 || throw(usage_error("--window and --step must be positive"))
    opts.series >= 0 || throw(usage_error("--series must be 0 or more"))
    opts.header >= 0 || throw(usage_error("--header must be 0 or more"))
    isnan(opts.tau0) || opts.tau0 > 0 || throw(usage_error("--tau0 must be positive"))
    isnan(opts.nominal) || opts.nominal > 0 || throw(usage_error("--nominal must be positive"))
    opts.scaling != 0 || throw(usage_error("--scaling must not be 0"))
    opts.spectrum && opts.format != "json" &&
        throw(usage_error("--spectrum adds to the JSON output; use --format json, or `sigmatau spectrum`"))
    if opts.command == "check"
        opts.bins == 0 || opts.histogram || throw(usage_error("--bins goes with --histogram"))
        (opts.lags < 0 && isempty(opts.m)) || opts.acf || throw(usage_error("--lags and --m go with --acf"))
        length(opts.m) > 1 && throw(usage_error("check --acf takes one averaging factor --m"))
        opts.histogram && opts.acf && opts.format != "json" &&
            throw(usage_error("--histogram and --acf each print a table; ask for one, or use --format json"))
    end
    opts.fit && opts.format != "json" && throw(usage_error("--fit and --component add to the JSON output; use --format json"))
    if opts.dead_time != 0
        opts.devs == [:adev] || throw(usage_error("--dead-time corrects the Allan deviation alone; give --devs adev"))
        opts.noise in ("WPM", "FPM", "WFM", "FFM", "RWFM") ||
            throw(usage_error("--dead-time needs the noise type: --noise WPM, FPM, WFM, FFM or RWFM"))
        isnan(opts.tau0) && throw(usage_error("--dead-time needs --tau0, the averaging time of one reading; a time column holds the period between readings"))
        isfinite(opts.dead_time) && opts.dead_time > -opts.tau0 || throw(usage_error("--dead-time must be above −τ₀"))
        opts.fillgaps && throw(usage_error("--dead-time needs a record without gaps, so it goes without --fill-gaps"))
    end
    return opts
end

function padded(io::IO, s::String, width::Int) # replaces Base.rpad (repeat(::Char) is not trim-safe)
    print(io, s)
    for _ in 1:(width - length(s))
        print(io, ' ')
    end
end

function print_help(io::IO)
    print(io, "sigmatau ", SIGMATAU_VERSION, ": frequency stability analysis with SigmaTau.jl\n\n")
    print(io, "Usage: sigmatau COMMAND [FILE] [options]\n\nCommands:\n")
    for (cmd, arg, desc) in COMMAND_HELP
        sig = isempty(arg) ? cmd : cmd * " " * arg
        print(io, "  ")
        if length(sig) <= 20
            padded(io, sig, 22)
        else
            print(io, sig, "\n  ")
            padded(io, "", 22)
        end
        print(io, desc, "\n")
    end
    print(io, "\nRun `sigmatau help COMMAND` for a command's options.\n")
    print(io, "Output is a table at a terminal and CSV in a pipe or with --out; --format json gives\n")
    print(io, "the versioned JSON schema.\n")
    print(io, "Exit codes: 0 ok, 1 usage, 2 input, 3 analysis, 4 output.\n\n")
    print(io, "Examples:\n")
    print(io, "  sigmatau analyze clock.dat --tau0 1 --devs adev,mdev,tdev\n")
    print(io, "  sigmatau analyze freq.txt --freq --m 1,10,100 --format json --out result.json\n")
    print(io, "  sigmatau check clock.dat --time-column 1 --column 3 --fill-gaps\n")
    print(io, "  sigmatau analyze trace.tim                      # TimeLab, τ₀ from the header\n")
    print(io, "  sigmatau spectrum --synth 65536\n")
    print(io, "  sigmatau dynamic clock.dat --devs hdev --window 4096\n")
    print(io, "  sigmatau drift ocxo.dat --freq --drift-model log\n")
    print(io, "  sigmatau holdover gpsdo.dat --train 86400 --times 3600,14400,86400 --limit 1e-6\n")
    print(io, "  sigmatau steer maser.dat --time-constant 86400 --format json\n")
    print(io, "  sigmatau hat clocks.dat --column 2,3,4 --devs adev,hdev\n")
    print(io, "  sigmatau phasenoise ocxo.csv --carrier 10e6 --devs adev,mdev\n")
    print(io, "  sigmatau live tcp://192.168.1.20:5025 --hz --nominal 10e6 --tau0 1\n")
    print(io, "  sigmatau report clock.dat --devs adev,tdev --out report.html\n")
end

function print_command_help(io::IO, cmd::String)
    if cmd == "completion"
        print(io, "Usage: sigmatau completion SHELL\n\nShells: ", join(SHELLS, ", "), "\n")
        return
    end
    for (name, arg, desc) in COMMAND_HELP
        name == cmd && print(io, "Usage: sigmatau ", name, " ", arg, " [options]\n\n", uppercasefirst(desc), ".\n")
    end
    if cmd == "live"
        print(io, "SOURCE is sim (a simulated clock), tcp://HOST:PORT (an LXI instrument's SCPI socket,\n",
              "usually port 5025) or a serial device path set up with stty. Each reading is the first\n",
              "number on a line: phase in seconds by default. Every line of output is one JSON object.\n\nOptions:\n")
    elseif cmd == "model"
        print(io, "The averaging times are the octave multiples of τ₀ that a record of N samples reaches.\n",
              "The output is JSON.\n\nOptions:\n")
    elseif cmd == "phasenoise"
        print(io, "TABLE is a whitespace, comma or tab separated table: the Fourier frequency in Hz, then the\n",
              "spectrum. Between its points the spectrum is a straight line on a log-log plot. Each result is\n",
              "the deviation of the noise inside the band of the table. `below` and `above` are what the\n",
              "spectrum would add if it went on below and above the band on the slope of its lowest and\n",
              "highest decade, as fractions of the variance found: blank, or null in JSON, where that has no\n",
              "limit, as above the band for ADEV and HDEV of white or flicker PM.\n\nOptions:\n")
    else
        print(io, "FILE is a whitespace, comma or tab separated table (time, value by default).\n\nOptions:\n")
    end
    sigs = String[]
    for opt in OPTS
        cmd in opt.cmds && push!(sigs, (isempty(opt.short) ? "" : opt.short * ", ") * (isempty(opt.metavar) ? opt.long : opt.long * " " * opt.metavar))
    end
    col_w = maximum(length, sigs) + 2
    idx = 0
    for opt in OPTS
        cmd in opt.cmds || continue
        idx += 1
        print(io, "  ")
        padded(io, sigs[idx], col_w)
        print(io, opt.help, "\n")
    end
    if cmd == "live"
        print(io, "\nDeviations: adev, mdev, hdev, mhdev\n")
    elseif cmd == "analyze" || cmd == "report"
        print(io, "\nDeviations: ", join(estimator_names(), ", "), "\n")
    elseif cmd == "hat"
        print(io, "\nDeviations: ", join(HAT_DEVS, ", "), "\n")
    elseif cmd == "phasenoise"
        print(io, "\nDeviations: ", join(String[String(d) for d in PHASENOISE_DEVS], ", "), "\n")
    end
end
