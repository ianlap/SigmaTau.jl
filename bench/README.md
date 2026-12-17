# Benchmarks

Three scripts time the same estimators, on the same samples and the same
averaging factors, in SigmaTau.jl, in
[allantools](https://github.com/aewallin/allantools) and in
[AllanDeviations.jl](https://github.com/JulienKluge/AllanDeviations.jl).

## Running them

```bash
julia --project=. -e 'using Pkg; Pkg.instantiate()'
julia --project=. -t auto bench/bench_sigmatau.jl 25000
pip install allantools
python bench/bench_allantools.py 25000
```

`bench_sigmatau.jl` draws a record of 25 000 phase samples, times
SigmaTau.jl on it, and writes the record to `bench/results/input_25000.txt`
and the timings to `bench/results/sigmatau_25000.json`.
`bench_allantools.py` times allantools on that record, writes
`bench/results/allantools_25000.json` and prints the tables of this page as
Markdown. The JSON files in the repository hold the timings of the tables
below, and a run replaces them.

```bash
# AllanDeviations.jl, run between the two, adds its columns to the first table
julia --project=tools/validation/allandeviations -e 'using Pkg; Pkg.instantiate()'
julia --project=tools/validation/allandeviations bench/bench_allandeviations.jl 25000

# a phase record of your own: the last column of each line, sampled at --tau0 seconds
julia --project=. -t auto bench/bench_sigmatau.jl --input phase.txt --tau0 1 --tag mine
python bench/bench_allantools.py --input phase.txt --tau0 1 --tag mine

# the tables again, from the saved timings
python bench/bench_allantools.py 25000 --report-only
```

A first argument other than `25000` sets the length of the record, and all
three scripts take it. `bench_sigmatau.jl` takes the largest averaging
factor as a second argument, 512 by default, and the other two read the
factors from its file.

## Method

Every library gets the same phase samples at τ₀ = 1 s and the averaging
factors 1, 2, 4, …, 512, and computes all ten in one call. `adev` and
`hdev` are the overlapping estimators, `oadev` and `ohdev` in allantools.

- **Record.** `randn(Xoshiro(20260601), N) .* 1e-9`: white PM, the same
  samples on every run.
- **Kernels.** SigmaTau.jl is called with `ci=false`, and the total
  deviations also with `correct_bias=false`. Each library then computes the
  deviations and nothing else: no noise identification, no bias correction
  and no confidence interval.
- **Default call.** `bench_sigmatau.jl` also times each estimator as it is
  called without keywords. That call identifies the noise at every
  averaging factor, corrects the bias of the total deviations, and computes
  the EDF and the confidence intervals. allantools has no call that does
  this work: the error it returns is the deviation divided by the square
  root of the number of terms. Its time is the same in both tables.
- **Threads.** SigmaTau.jl is started with every thread of the machine
  (`-t auto`), which `totdev`, `mtotdev` and `htotdev` use. Its other four
  kernels run on one thread, as allantools and AllanDeviations.jl do
  throughout.
- **Repeats.** A SigmaTau.jl kernel is called once, so that compilation is
  not counted, and then timed as the fastest of 20 calls, or of 3 for
  `mtotdev` and `htotdev`. The default call is timed once, after one call
  that compiles it. An allantools kernel is timed as the fastest of 5
  calls, and `mtotdev` and `htotdev`, which take minutes, once. An
  AllanDeviations.jl kernel is timed as the fastest of 20 calls, after one
  that compiles it. On a record given with `--input` every kernel is timed
  once.
- **Printing.** Times have three significant figures. A speed-up is the
  ratio of the two times as printed: a whole number from 10 up, and one
  decimal below.

## Results

Tables 1 and 2 are one run on a workstation with an AMD Ryzen 5 9600X
(6 cores, 12 threads) under Fedora 44 (Linux 7.3.8): SigmaTau.jl 0.8.0 at
commit `cd1fa9d`, Julia 1.13.4 with 12 threads, Python 3.14.10, numpy 2.4.4,
allantools 2024.06 and AllanDeviations.jl 0.3.0. The record has 25 000
samples. SigmaTau.jl was run three times (reporting the run with the
smallest sum of kernel times), and AllanDeviations.jl and allantools were
each run once.

**Table 1.** Kernels.

| Kernel | SigmaTau (12 threads) | allantools | Speed-up | AllanDeviations.jl | Speed-up |
|---|---:|---:|---:|---:|---:|
| adev | 15.6 µs | 182 µs | 12× | 91.7 µs | 5.9× |
| mdev | 36.0 µs | 906 µs | 25× | 183 µs | 5.1× |
| hdev | 21.1 µs | 245 µs | 12× | 100 µs | 4.7× |
| tdev | 36.0 µs | 893 µs | 25× | 182 µs | 5.1× |
| totdev | 7.81 µs | 557 µs | 71× | 117 µs | 15× |
| mtotdev | 7.08 ms | 116 s | 16,384× | — | — |
| htotdev | 6.38 ms | 125 s | 19,592× | — | — |

**Table 2.** The default call of SigmaTau.jl, against the allantools times
of Table 1.

| Kernel | SigmaTau kernel-only | SigmaTau default call | allantools | Speed-up (allantools ÷ default call) |
|---|---:|---:|---:|---:|
| adev | 15.6 µs | 155 µs | 182 µs | 1.2× |
| mdev | 36.0 µs | 192 µs | 906 µs | 4.7× |
| hdev | 21.1 µs | 191 µs | 245 µs | 1.3× |
| tdev | 36.0 µs | 138 µs | 893 µs | 6.5× |
| totdev | 7.81 µs | 122 µs | 557 µs | 4.6× |
| mtotdev | 7.08 ms | 8.71 ms | 116 s | 13,318× |
| htotdev | 6.38 ms | 7.47 ms | 125 s | 16,734× |

For the first five estimators the noise identification and the intervals
take 102 to 170 µs, which is more than the kernel takes, and the ratio falls
to between 1.2 and 6.5. For `mtotdev` and `htotdev` the kernel is most of
the call, and the ratio stays above 13 000.

**Thêo1.** On allantools' public phase record of a Cs 5071A against a
hydrogen maser (`tests/Cs5071A/5071A_phase.txt.gz` in the allantools
repository, downloaded and not stored here), N = 556 990 at τ₀ = 1 s,
`theo1` at the octave factors up to m = 524 288 takes 1.44 s as a kernel
(`ci=false, correct_bias=false`) and 14.0 s as the default call, each the
fastest of three calls on the same machine with 12 threads at commit
`6565d93` (SigmaTau.jl 0.6.0, Julia 1.12.6). The
default call includes the ThêoBR bias ratio, the mean over the ⌊N/6 − 3⌋
ladder of AVAR/Thêo1 terms out to half the record, with Thêo1 computed at 47
factors along it and interpolated between them, as well as the noise
identification and the intervals. allantools is not timed here.

## Reading the tables

**They are for one commit.** The tables are not timed again at each
release; Tables 1 and 2 hold for `main` at `cd1fa9d` (SigmaTau.jl 0.8.0,
Julia 1.13.4) and the Thêo1 timing above holds for `6565d93`.

**The ratios are those of one machine.** `totdev`, `mtotdev` and `htotdev`
use every thread in SigmaTau.jl and one in allantools, so their ratios
change with the number of cores. All the ratios change with the processor
and with the version of Julia.

**The modified totals.** Both libraries do work in proportion to N·m at
each averaging factor of `mtotdev` and `htotdev`. allantools runs the loop
over the subsequences, and the loop over the terms of each, in Python.
SigmaTau.jl compiles both loops, computes half of the terms of a
subsequence and takes the other half from the mirror symmetry of its
extension, and divides the subsequences among the threads.

Stable32 is compared for its results, in the
[validation](https://ianlap.github.io/SigmaTau.jl/dev/explanation/validation/)
of the package, and is not timed.
