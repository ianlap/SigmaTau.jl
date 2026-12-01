# Regenerate per-tau comparison tables in docs/src/explanation/validation.md.

using SigmaTau, Printf

const FIX = joinpath(@__DIR__, "..", "..", "test", "fixtures", "validation")
const PAGE = joinpath(@__DIR__, "..", "..", "docs", "src", "explanation", "validation.md")
const TABLES = [ # name => (estimator, kwargs, has_bias_correction)
    "Overlapping Allan"    => (adev,    (;),                    false),
    "Modified Allan"       => (mdev,    (;),                    false),
    "Time"                 => (tdev,    (;),                    false),
    "Overlapping Hadamard" => (hdev,    (; remove_drift=false), false),
    "Total"                => (totdev,  (;),                    true),
    "Modified Total"       => (mtotdev, (;),                    true),
    "Hadamard Total"       => (htotdev, (; remove_drift=false), true),
]

function reference(file, name)
    rows = Dict{Int,Vector{Float64}}()
    for line in Iterators.drop(eachline(joinpath(FIX, file)), 1)
        fields = split(line, ',')
        fields[1] == name && (rows[parse(Int, fields[2])] = parse.(Float64, fields[3:end]))
    end
    return rows
end

s4(v) = @sprintf("%.4e", v)
s5(v) = @sprintf("%.5e", v)
band(lo, hi) = "[$(s4(lo)), $(s4(hi))]"

function table(data, name, (est, kw, biased))
    s32 = reference("stable32out/stable32_data_full.csv", name)      # tau, N, alpha, min, sigma, max
    at = reference("allantools_out/allantools_data_full.csv", name)  # tau, N, sigma, err
    ms = sort!(collect(keys(s32)))
    res = est(data, ms; kw...)
    raw = biased ? est(data, ms; kw..., correct_bias=false) : res
    shown = est === mtotdev ? raw : res # Stable32 prints MTOTDEV uncorrected
    io = IOBuffer()
    if biased
        println(io, "| τ (s) | Stable32 | allantools | Uncorrected | Default | Stable32 interval | SigmaTau interval |")
        println(io, "|---:|:---|:---|:---|:---|:---|:---|")
    else
        println(io, "| τ (s) | Stable32 | allantools | SigmaTau | Stable32 interval | SigmaTau interval |")
        println(io, "|---:|:---|:---|:---|:---|:---|")
    end
    for (k, m) in enumerate(ms)
        lo, sigma, hi = s32[m][4:6]
        mine = biased ? "$(s5(raw.dev[k])) | $(s5(res.dev[k]))" : s5(res.dev[k])
        flag = SigmaTau._alpha_from_noise(res.noise_type[k]) == s32[m][3] ? "" : "¹" # noise type differs
        println(io, "| $m$flag | $(s4(sigma)) | $(s5(at[m][3])) | $mine | ",
                    band(lo, hi), " | ", band(shown.ci[k]...), " |")
    end
    return String(take!(io))
end

function main()
    data = read_phase(joinpath(FIX, "stable32gen.DAT"))
    page = read(PAGE, String)
    for (name, spec) in TABLES
        block = Regex("(^### \\Q$name\\E\\n(?:(?!\\|).*\\n)*?)(?:\\|.*\\n)+", "m")
        occursin(block, page) || error("no table under \"### $name\" in $PAGE")
        page = replace(page, block => SubstitutionString("\\1" * table(data, name, spec)))
    end
    write(PAGE, page)
end

main()
