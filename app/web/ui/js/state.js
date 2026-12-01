// Application state: one plain object plus a change signal. Code reads
// `state` directly and changes it through update(); listeners re-render.

const listeners = new Set();
let savedDelim = "tsv";
try { if (localStorage.getItem("sigmatau-delimiter") === "csv") savedDelim = "csv"; } catch {}

export const state = {
  page: "stability",
  delim: savedDelim,       // default table delimiter for copy/export: "tsv" | "csv"
  core: { ok: false, name: null },
  clocks: [],              // see newClock()
  activeClock: null,       // id of the clock the Data page shows
  reference: null,         // id of the reference clock, or null (as measured)
  devs: ["adev", "mdev", "hdev", "mhdev"],
  grid: "octave",
  ci: true,
  confidence: 0.683,
  band: true,              // intervals as a shaded band (else error bars)
  noiseId: true,           // noise-type strip and slope guides on the Stability plot
  fit: true,               // power-law model lines and the noise model table on Stability
  fitEdit: false,          // the noise model box shows the component editor
  mask: "",                // ITU-T wander mask drawn over MTIE / TDEV on Stability ("" = none)
  bias: "exact",           // bias correction of the totals and Thêo1, one of BIASES
  noise: "auto",           // noise type behind the intervals, one of NOISES
  tauMin: null,            // averaging-time limits in seconds, null = none
  tauMax: null,
  dataDrag: "zoom",        // Data plot drag: "zoom" | "range" (pick the analysis range)
  pins: [],                // pinned runs on Stability: { id, label, clocks: [{ name, slot, results }] }
  optionsOpen: false,      // options section when several clocks are loaded
  axis: "sigma_y",         // "sigma_y" | "sigma_x"
  tableDev: null,          // estimator in the per-τ table
  compareTau: null,        // τ of the "Compare at τ" table
  // Spectrum page (display settings, applied without a run)
  spec: { carrier: 10e6, carrierText: "10e6", phase: "L", avg: "log", guides: true },
  // Ensemble page: the view ("scale" | "hat" | "cross"), the time scale settings (fitted: a Kalman scale on
  // simulated clocks fits its models, in place of those the clocks were made from), what each clock's curve is
  // against ("reference" | "scale"; null = the page's choice), the settings of the hat (deviation,
  // method, whether the file's reference counts as a clock, whether three columns hold the pairs)
  // the two channels of the cross analysis (clock ids; null = the first two columns of the file)
  // and the last result ({ key, ts }, { key, hat } or { key, cross })
  ens: { view: "scale", algorithm: "at1", wmax: 1, pivot: 1, steps: "", flicker: false, fitted: false, against: null,
         hat: { dev: "adev", method: "hat", reference: true, pairs: false }, cross: { a: null, b: null }, result: null, error: null },
  // Dynamic page: estimator, window = record / frac, map or 3D waterfall
  dyn: { dev: "dadev", frac: 8, view: "map", cell: null, sliceTau: null },  // sliceTau: τ of the multi-clock comparison
  // Holdover page: training stretch = record / frac, line or parabola (drift), start from the last
  // reading (anchor), the time error limit in seconds (null = none) and the share of trials within it
  hold: { frac: 4, kalman: false, drift: false, anchor: true, limit: null, limitText: "", confidence: 0.95 },
  // Steering page: gains from a time constant in seconds (null = 1/128 of the record, with an
  // integral gain or not) or from a cost (weights on phase, frequency and steer, as typed), a steer
  // every `every` samples, the clock model fitted to the first record / frac with a drift state or
  // not, and the plot: "sigma" | "record"
  steer: { from: "time", T: null, TText: "", integral: false, cost: ["1", "0", "1e8"], every: 1, frac: 4, drift: false, view: "sigma" },
  // Live page: where the readings come from and what they are
  live: { source: "sim", address: "192.168.1.20:5025", device: "/dev/ttyUSB0", query: "READ?", deviceQuery: "", reading: "hz",
          nominal: "", tau0: 0.1, devs: ["adev", "mdev"] },
  // Synthesis page: the record and the noise of each clock to be simulated (R, q1, q2, q3 are the
  // clock-model coefficients), and the predicted stability ({ key, doc }). The two clocks are the ones
  // the Ensemble page simulates on its own.
  synth: { n: 16384, tau0: 1, seed: 42, dev: "mdev", preview: null, error: null,
    clocks: [0, 1].map((j) => ({ name: `Sim ${j + 1}`, R: 0, q1: 1e-24 * 4 ** j, q2: 1e-30 * 4 ** j, q3: 0 })) },
  dataMode: "file",        // "file" | "synth" on the Data page
  dataView: "phase",       // "phase" | "drift" | "hist" | "acf": the Data page's plot
  driftModel: "linear",    // frequency drift model fitted on the drift view
  driftMethod: "frequency_fit",   // estimator of the linear model
  driftResid: false,       // drift view shows the residuals instead of the fit
  // Histogram and Autocorrelation views: of "phase" or "frequency" (null = the record's kind),
  // the number of bins (null = Scott's rule), the normal curve, and the averaging factor m and
  // largest lag (null = the core's default) of the autocorrelation
  dist: { of: null, bins: null, normal: true, m: 1, lags: null },
  run: { state: "idle", stale: null, note: "" },  // stale: null | "record" | "inputs"
};

let nextId = 1;
export function newClock(fields = {}) {
  const used = new Set(state.clocks.map((c) => c.slot));
  let slot = 0;
  while (used.has(slot)) slot++;
  return {
    id: nextId++,
    slot,                    // color index: --s1 … --s8, then repeats
    name: "Clock",
    visible: true,
    source: { type: "synth", n: 16384, seed: 42, tau0: 1 },
    sourceInfo: "",          // one line under the file name
    kind: "phase",            // "phase" | "frequency" | "spectrum" (a table of phase noise)
    tau0: null,              // null = from the file
    time_col: 1,
    value_col: 2,
    group: null,             // clocks read from one file share a group
    against: "",             // what the file says the clocks were measured against
    header: 0,
    scaling: 1,
    drift: "none",           // drift fitted and removed: "none" | "linear" | "quadratic"
    fillgaps: false,
    range: null,             // [start, end] in seconds from the first sample, or null = all
    remove_outliers: false,
    record: null,            // record + check from the core
    result: null,            // last analysis from the core (with the spectrum)
    dynamic: null,           // last dynamic-deviation map, with its settings key
    holdover: null,          // last holdover test, with its settings key
    steer: null,             // last steering replay, with its settings key
    driftFit: null,          // last frequency drift fit, with its settings key
    hist: null,              // last statistics and histogram, with their settings key
    acf: null,               // last statistics and autocorrelation, with their settings key
    components: [],          // hand-built noise model: [{ noise, from, to }] in order; empty = automatic fit
    dead_time: null,         // seconds unmeasured between frequency readings, or null = none
    dead_noise: "WFM",       // the noise type that the dead-time correction assumes
    density: null,           // a table of phase noise (kind "spectrum"): what it holds, "L" | "Sphi" | "Sx" | "Sy",
    carrier: null,           // its carrier frequency in Hz (ℒ and S_φ),
    band: null,              // and the band of the integral, [f1, fh] in Hz, or null = the whole table
    error: null,
    ...fields,
  };
}

export function subscribe(fn) {
  listeners.add(fn);
  return () => listeners.delete(fn);
}

export function update(mutator) {
  mutator(state);
  for (const fn of listeners) fn();
}

export const referenceClock = () => state.clocks.find((c) => c.id === state.reference) ?? null;
export const isReference = (c) => c.id === state.reference;

// Column to subtract from this clock's value column: the reference clock's,
// when both come from the same file. 0 = none.
export function referenceColFor(c) {
  const r = referenceClock();
  if (!r || r === c || c.source.type !== "file" || r.group === null || r.group !== c.group) return 0;
  return r.value_col;
}

// Clocks that get analyzed and plotted: not hidden, not the reference.
export const visibleClocks = () => state.clocks.filter((c) => c.visible && !isReference(c));
// Seconds unmeasured between a clock's frequency readings, 0 where none
// apply: the correction needs a record without gaps, so not a filled one.
export const deadTime = (c) => (c.kind === "frequency" && !c.fillgaps && c.dead_time) || 0;
// A table of phase noise, read as a clock: it has σ(τ) and a spectrum, and no record in time.
export const isTable = (c) => c.kind === "spectrum";
// Clocks the pages of records take (Dynamic, Holdover, Steering): visible ones that are not tables.
export const recordClocks = () => visibleClocks().filter((c) => !isTable(c));
export const multi = () => state.clocks.length > 1;
export const activeClock = () =>
  state.clocks.find((c) => c.id === state.activeClock) ?? state.clocks[0] ?? null;

// Mark results out of date. "record" (a new or changed record) outranks
// "inputs" (estimators or options).
export function markStale(s, why) {
  if (s.run.stale !== "record") s.run.stale = why;
  s.run.gen = (s.run.gen ?? 0) + 1;      // a run started before this is out of date
}
