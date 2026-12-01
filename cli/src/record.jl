# Record loading from files (columns, tables, instrument formats) or synthetic generators.

const FILL_TESTED = 0.3 # warn when >30% of samples were filled

function synth_record(opts::Options)
    if length(opts.models) == 1
        R, q1, q2, q3 = opts.models[1]
        tau0 = isnan(opts.tau0) ? 1.0 : opts.tau0
        z, _ = simulate_clock(ClockModel(; tau0, R, q1, q2, q3), opts.synth; rng=Random.Xoshiro(opts.seed))
        return PhaseData(z.x, tau0; source="synthetic")
    end
    if opts.clocks >= 2 || !isempty(opts.models)
        ensemble = synth_ensemble(opts)
        return PhaseData(ensemble.x[:, opts.clock], ensemble.tau0; source="synthetic")
    end
    rng = Random.Xoshiro(opts.seed)
    N = opts.synth
    tau0 = isnan(opts.tau0) ? 1.0 : opts.tau0
    y = 1e-12 .* randn(rng, N) .+ 1e-14 .* cumsum(randn(rng, N)) # white FM + RW FM without FFTs
    return PhaseData(cumsum(y) .* tau0, tau0; source="synthetic")
end

function load_record(opts::Options; unfilled::Bool=false)
    ranged = !(isnan(opts.range_start) && isnan(opts.range_end))
    data = read_record(opts)
    keep = opts.remove_drift == "none" && !unfilled && !opts.fillgaps ? trues(0) : measured_mask(opts, length(data.x))
    if ranged
        idx = range_indices(opts, data)
        start = isnan(data.start) ? NaN : data.start + (first(idx) - 1) * data.tau0
        data = PhaseData(data.x[idx], data.tau0; source=data.source, start=start)
        isempty(keep) || (keep = keep[idx])
    end
    count_filled!(opts, keep)
    opts.remove_outliers && (data = remove_outliers(data))
    opts.remove_drift == "none" || (data = remove_drift!(opts, data, keep))
    if unfilled && !all(keep)
        data = PhaseData(ifelse.(keep, data.x, NaN), data.tau0; source=data.source, start=data.start)
    end
    return data
end

range_offset(opts::Options, tau0::Float64) =
    isnan(opts.range_start) ? 0.0 : max(0, ceil(Int, opts.range_start / tau0 - 1e-9)) * tau0

function range_indices(opts::Options, data::PhaseData)
    N = length(data.x)
    tau0 = Float64(data.tau0)
    i0 = round(Int, range_offset(opts, tau0) / tau0) + 1
    i1 = isnan(opts.range_end) ? N : min(N, floor(Int, opts.range_end / tau0 + 1e-9) + 1)
    i1 - i0 >= 1 || throw(CLIError(EXIT_ANALYSIS, "--range holds fewer than 2 samples of the record"))
    return i0:i1
end

function measured_mask(opts::Options, N::Int) # true for measured samples, false for --fill-gaps entries
    length(opts.measured) == N && return copy(opts.measured)
    keep = trues(N)
    (opts.fillgaps && opts.synth <= 0 && input_format(opts) === :columns) || return keep
    for col in (opts.value_col, opts.reference_col)
        col > 0 || continue
        kw = (time_col=opts.time_col, value_col=col, header=opts.header, scaling=1.0, fillgaps=false)
        vals = opts.freq ? read_freq(opts, kw).y : read_phase_col(opts, kw).x
        ok = opts.freq ? vcat(trues(1), isfinite.(vals)) : isfinite.(vals)
        length(ok) == N || return trues(N)
        keep .&= ok
    end
    return keep
end

function remove_drift!(opts::Options, data::PhaseData, keep::BitVector)
    x = Float64[Float64(v) for v in data.x]
    ok = keep .& isfinite.(x)
    quad = opts.remove_drift == "quadratic"
    count(ok) >= (quad ? 3 : 2) || throw(CLIError(EXIT_ANALYSIS, "too few samples to fit the drift"))
    coef = SigmaTau._index_polyfit(x, ok, quad ? 2 : 1)
    center = (length(x) - 1) / 2.0
    for i in eachindex(x)
        t = (i - 1) - center
        x[i] -= coef[1] + (coef[2] + coef[3] * t) * t
    end
    tau0 = Float64(data.tau0)
    opts.removed_offset = coef[2] / tau0 # dx/dt at record center
    opts.removed_drift = quad ? 2.0 * coef[3] / (tau0 * tau0) * 86400.0 : NaN # d²x/dt² [1/day]
    return PhaseData(x, data.tau0; source=data.source, start=data.start)
end

function read_record(opts::Options)
    opts.synth > 0 && return synth_record(opts)
    isfile(opts.input) || throw(CLIError(EXIT_INPUT, "no such file: " * opts.input))
    fmt = input_format(opts)
    isempty(opts.column) || fmt === :table || fmt === :rinex_clk || throw(usage_error(fmt === :columns ?
        "--column " * opts.column * " names a column, and this file has no column names; pick it by number, " *
        "or give --input-format table if its first line names the columns" :
        "--column applies to a table with named columns or a RINEX clock file, not to a " * String(fmt) * " file"))
    fmt === :columns || return read_instrument(opts, fmt)
    data = read_column(opts, opts.value_col)
    opts.reference_col > 0 || return data
    opts.reference_col == opts.value_col && throw(usage_error("the reference column is the clock's column"))
    ref = try
        read_column(opts, opts.reference_col)
    catch err
        err isa ArgumentError || rethrow()
        throw(CLIError(
            EXIT_INPUT,
            "--reference-column " * string(opts.reference_col) * " is not a column of this file",
        ))
    end
    length(ref.x) == length(data.x) || throw(CLIError(EXIT_INPUT, "reference and value columns differ in length"))
    return PhaseData(Float64[Float64(data.x[i]) - Float64(ref.x[i]) for i in eachindex(data.x)], data.tau0;
                     source=data.source, start=data.start)
end

function read_column(opts::Options, value_col::Int) # concrete kwargs per branch for --trim
    read_opts = (
        time_col=opts.time_col, value_col=value_col, header=opts.header,
        scaling=opts.scaling, fillgaps=opts.fillgaps,
    )
    if opts.freq
        freq_data = read_freq(opts, read_opts)
        return PhaseData(integrated(freq_data.y, freq_data.tau0), freq_data.tau0;
                         source=freq_data.source, start=freq_data.start)
    end
    return read_phase_col(opts, read_opts)
end

share_text(part::Int, total::Int) =
    100 * part < total ? "under 1 %" : string(round(Int, 100 * part / total)) * " %"

function count_filled!(opts::Options, keep::BitVector)
    opts.filled = count(!, keep)
    n = length(keep)
    if opts.filled > FILL_TESTED * n && isempty(opts.note)
        opts.note = "--fill-gaps made " * string(opts.filled) * " of the " * string(n) *
                    " samples (" * share_text(opts.filled, n) *
                    "), more than the 30 % it was tested for: the results describe the filler as much as the clock"
    end
    return opts
end

function integrated(y::Vector{Float64}, tau0::Float64)
    n_missing = count(isnan, y)
    n_missing == 0 || throw(CLIError(
        EXIT_INPUT,
        "the frequency record is missing " * string(n_missing) * " samples (" *
        share_text(n_missing, length(y)) * " of it); fill them with --fill-gaps",
    ))
    return [0.0; cumsum(y)] .* tau0
end

function read_phase_col(opts::Options, kw)
    path = opts.input
    if opts.delim == '\0'
        return isnan(opts.tau0) ? read_phase(path; kw...) : read_phase(path; tau0=opts.tau0, kw...)
    end
    return isnan(opts.tau0) ? read_phase(path; delim=opts.delim, kw...) :
                              read_phase(path; tau0=opts.tau0, delim=opts.delim, kw...)
end

function read_freq(opts::Options, kw)
    path = opts.input
    if opts.delim == '\0'
        return isnan(opts.tau0) ? read_frequency(path; kw...) : read_frequency(path; tau0=opts.tau0, kw...)
    end
    return isnan(opts.tau0) ? read_frequency(path; delim=opts.delim, kw...) :
                              read_frequency(path; tau0=opts.tau0, delim=opts.delim, kw...)
end

function input_format(opts::Options)
    opts.input_format == "auto" || return Symbol(opts.input_format)
    fmt = SigmaTau._detect_format(opts.input, opts.delim)
    fmt === :table && opts.columns_set && isempty(opts.column) && return :columns
    return fmt
end

function table_head(opts::Options) # (header_line, column_names) for table files, else (0, String[])
    (opts.synth > 0 || !isfile(opts.input)) && return (0, String[])
    fmt = opts.input_format == "auto" ? SigmaTau._detect_format(opts.input, opts.delim) : Symbol(opts.input_format)
    fmt === :table || return (0, String[])
    for (i, line) in enumerate(SigmaTau._head_lines(opts.input, 200))
        stripped = strip(line)
        (isempty(stripped) || startswith(stripped, '#')) && continue
        fields = SigmaTau._split_fields(stripped, SigmaTau._delim_for(stripped, opts.delim))
        return (i, String[strip(field) for field in fields])
    end
    return (0, String[])
end

table_names(opts::Options) = table_head(opts)[2]

function rinex_names(opts::Options) # clock names in order of first appearance
    (opts.synth > 0 || !isfile(opts.input)) && return String[]
    fmt = opts.input_format == "auto" ? SigmaTau._detect_format(opts.input, opts.delim) : Symbol(opts.input_format)
    fmt === :rinex_clk || return String[]
    names = String[]
    seen = Set{String}()
    in_body = false
    for line in eachline(opts.input)
        if !in_body
            in_body = occursin("END OF HEADER", line)
            continue
        end
        startswith(line, "AS ") || startswith(line, "AR ") || continue
        fields = split(line; keepempty=false)
        if length(fields) >= 10 && !(fields[2] in seen)
            push!(seen, fields[2])
            push!(names, fields[2])
        end
    end
    return names
end

column_list(names::Vector{String}) = join((string(i, " ", name) for (i, name) in enumerate(names)), ", ")

function require_value_cols(opts::Options)
    (opts.command == "timescale" || opts.command == "hat") &&
        opts.synth <= 0 && isempty(opts.value_cols) && isfile(opts.input) || return
    names = table_names(opts)
    throw(usage_error(opts.command * " needs --column with two or more columns, or --synth" *
                      (isempty(names) ? "" : "; the columns of this file are " * column_list(names))))
end

function set_columns!(opts::Options)
    if opts.synth > 0
        isempty(opts.columns) && return
        col = length(opts.columns) == 1 ? tryparse(Int, opts.columns[1]) : nothing
        col === nothing && throw(usage_error("with --synth, --column is the number of one simulated clock"))
        opts.clock = col
        return
    end
    multi_clock = opts.command == "timescale" || opts.command == "hat" || opts.command == "cross"
    length(opts.columns) > 1 && !multi_clock && throw(usage_error(
        "`" * opts.command * "` reads one clock: give one --column (a list is for timescale, hat and cross)",
    ))
    opts.command == "cross" && length(opts.columns) > 2 &&
        throw(usage_error("cross takes two --column, one per channel"))
    isempty(opts.columns) && isempty(opts.time_column) && isempty(opts.reference_column) && return
    isfile(opts.input) || return
    header_line, names = table_head(opts)
    is_table = !isempty(names) && !opts.columns_set
    multi_clock && isempty(names) && (names = rinex_names(opts))
    is_table && !(isempty(opts.time_column) && isempty(opts.reference_column)) &&
        throw(usage_error(
            (isempty(opts.time_column) ? "--reference-column" : "--time-column") *
            " applies to plain columns, and this file is a table read by the names of its columns;" *
            " add --header " * string(header_line) *
            " to read its rows as plain columns, in the units of the numbers",
        ))
    if length(opts.columns) == 1 && !multi_clock && isempty(opts.time_column) && isempty(opts.reference_column) &&
       tryparse(Int, opts.columns[1]) === nothing
        opts.column = opts.columns[1] # named table column or RINEX clock
        return
    end
    if !isempty(opts.time_column)
        opts.time_col = column_number(opts.time_column, "--time-column", names, 0)
        opts.columns_set = true
    end
    if !isempty(opts.reference_column)
        opts.reference_col = column_number(opts.reference_column, "--reference-column", names, 1)
    end
    cols = Int[column_number(c, "--column", names, 1) for c in opts.columns]
    isempty(cols) && return
    opts.value_col = cols[1]
    multi_clock || return
    length(cols) >= 2 && allunique(cols) || throw(usage_error("--column needs two or more different columns"))
    opts.value_cols = cols
    return
end

function column_number(spec::String, flag::String, names::Vector{String}, lowest::Int)
    col = tryparse(Int, spec)
    if col === nothing
        idx = findfirst(==(spec), names)
        idx === nothing && (idx = findfirst(name -> lowercase(name) == lowercase(spec), names))
        idx === nothing && throw(usage_error(flag * " " * spec * ": no column of that name" *
            (isempty(names) ? " (this file has no column names)" : "; the columns are " * column_list(names))))
        col = idx
    end
    col >= lowest || throw(usage_error(flag * " must be " * string(lowest) * " or more"))
    return col
end

function read_instrument(opts::Options, fmt::Symbol)
    opts.reference_col > 0 && throw(usage_error("--reference-column applies to column files only"))
    rec = try
        col = isempty(opts.column) && !isempty(opts.columns) ? opts.value_col : 0
        kind = opts.freq ? :frequency : opts.phase_given ? :phase : :auto
        SigmaTau._read_data(
            opts.input, fmt;
            tau0=opts.tau0, column=col, column_name=opts.column, nominal=opts.nominal,
            kind=kind, scaling=opts.scaling, delim=opts.delim,
            fillgaps=opts.fillgaps, keep_zeros=opts.keep_zeros,
        )
    catch e
        e isa ArgumentError || rethrow()
        throw(CLIError(EXIT_INPUT, error_message(e)))
    end
    opts.freq = !rec.phase
    # Filled frequency leaves the next phase sample unmeasured.
    opts.measured = isempty(rec.filled) ? falses(0) :
                    rec.phase ? .!rec.filled : [true; .!rec.filled]
    rec.phase && return PhaseData(rec.v, rec.tau0; source=opts.input, start=rec.start)
    return PhaseData(integrated(rec.v, rec.tau0), rec.tau0; source=opts.input, start=rec.start)
end
