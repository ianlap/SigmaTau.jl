# # Reading and saving data
#
# Measurement records usually arrive as text files: delimited columns of
# numbers, logger tables, or exports from an instrument or third-party
# tool. This tutorial writes three example files, reads each back into a
# record, inspects the parsed metadata and gap handling, and saves both a
# record and its stability results. See
# [Data and files](../reference/data.md) for the reference covering all
# readers and formats.

using SigmaTau
using Dates
using Random

dir = mktempdir()            # the files of this page go here
clock = noise_gen(PhaseData, 2048, 1.0; sigma1 = Dict(0 => 1e-11), rng = Xoshiro(1))
nothing #hide

# ## Columns of numbers
#
# The simplest format contains a time column and a sample column separated
# by spaces, commas, or tabs. The code below writes the elapsed time and
# phase of the simulated clock, both in seconds:

file = joinpath(dir, "clock.txt")
open(file, "w") do io
    for (k, x) in enumerate(clock.x)
        println(io, k - 1, "  ", x)
    end
end
foreach(println, readlines(file)[1:3])

# [`read_phase`](@ref) parses this two-column layout with no keyword
# arguments, inferring the sample interval from the step size in the time
# column:

p = read_phase(file)
p.tau0, length(p)

# Because the reader streams the file line by line, memory usage scales
# only with the number of stored samples. Keyword arguments handle other
# layouts: `value_col` and `time_col` select columns, `header` skips
# leading text lines, `scaling` converts sample units, and `tau0` sets the
# sample interval for single-column files. [`read_frequency`](@ref) reads
# fractional frequency records using the same interface.
#
# ```julia
# read_phase("log.txt"; value_col = 4, header = 1, scaling = 1e-9)  # nanoseconds
# read_frequency("samples.txt"; tau0 = 0.1)                         # one column
# ```
#
# ## Missing readings
#
# When a logger drops readings, rows are omitted from the file. Because
# the readers index each sample by its timestamp, a missing row becomes a
# `NaN` gap sample, preserving the time separation between samples on
# either side of the gap. The example below omits twelve rows:

gapfile = joinpath(dir, "gaps.txt")
open(gapfile, "w") do io
    for (k, x) in enumerate(clock.x)
        k in 1001:1012 || println(io, k - 1, "  ", x)
    end
end

g = read_phase(gapfile)
length(g), count(isnan, g.x)

# The Allan and Hadamard deviations (including modified and time forms),
# [`mtie`](@ref), and [`tierms`](@ref) skip `NaN` samples and record the
# effective number of terms used in `neff`:

adev(p, [8]).neff, adev(g, [8]).neff

# By contrast, the total, Thêo, parabolic, and dynamic estimators, as well
# as spectral estimators, require a gap-free record. See
# [Timestamps and gaps](@ref) for a summary of missing-sample behavior by
# function, and [Gaps, outliers and drift](../guide/preparing.md) for
# trade-offs between gap filling and gap-tolerant analysis.
#
# ## A table from a logger
#
# [`read_data`](@ref) handles structured files that include column headers,
# unit annotations, timestamps, or instrument headers. The example table
# below logs a 1 PPS phase offset in nanoseconds alongside temperature:

pps = noise_gen(PhaseData, 600, 1.0; sigma1 = Dict(2 => 1e-9), rng = Xoshiro(2))
table = joinpath(dir, "gpsdo.csv")
open(table, "w") do io
    println(io, "timestamp,PPS offset (ns),temperature (C)")
    for (k, x) in enumerate(pps.x)
        t = DateTime(2026, 3, 1, 12) + Second(k - 1)
        println(io, t, "Z,", round(1e9 * x; digits = 3), ",31.5")
    end
end
foreach(println, readlines(table)[1:3])

# `read_data` detects the file format automatically, selects the time and
# clock columns by header name, and scales the values to seconds based on
# the unit in the column header. The timestamps provide both the sample
# interval and the UTC start time:

q = read_data(table)
detect_format(table), q.tau0, start_time(q), q.x[1:2]

# The same function parses Stable32 `.phd` and `.frd` files, TimeLab
# `.tim` files, counter logs, BIPM UTC − UTC(k) files, and RINEX clock
# files. Consult the [`read_data`](@ref) docstring for format-specific
# rules, multi-column selection behavior, and potential parsing pitfalls.
#
# ## A first look
#
# [`summarize`](@ref) inspects a record prior to analysis, reporting its
# length, time span, missing sample count, outlier indices, and linear
# frequency drift rate per day. Calling `pairs` prints each field on its
# own line:

pairs(summarize(g))

# See [Gaps, outliers and drift](../guide/preparing.md) for record
# preprocessing workflows. Both `read_phase` and `read_frequency` also
# support detrending and gap filling during import via the `detrend` and
# `fillgaps` keyword arguments.
#
# ## Saving a record
#
# [`save`](@ref) writes a record as plain text with header comment lines
# storing the source file, sample interval, and start time:

saved = save(joinpath(dir, "pps.txt"), q)
foreach(println, readlines(saved)[1:6])

# Because the readers parse `tau0` and the start time directly from those
# header comments, the saved file reloads identically without keyword
# arguments:

back = read_phase(saved)
back.x == q.x, start_time(back) == start_time(q)

# ## Saving results
#
# A [`StabilityResult`](@ref) saves as a tab-separated table with
# descriptive header comments, making it readable by spreadsheets and
# external scripts. The first few lines contain the metadata header and
# column names:

r = adev(q)
resultfile = save(joinpath(dir, "adev.tsv"), r)
foreach(println, readlines(resultfile)[1:7])

# [`load`](@ref) reconstructs any saved record, [`StabilityResult`](@ref),
# or [`StabilitySuite`](@ref):

load(resultfile).dev == r.dev

#-

suite = stability(q)
suitefile = save(joinpath(dir, "suite.tsv"), suite; source_file = "gpsdo.csv")
load(suitefile)[:mdev].dev == suite[:mdev].dev

# Both the CLI and the Explorer read the same file formats
# ([The record](../reference/cli.md#The-record);
# [Opening a file](../explorer/data.md#Opening-a-file)).
