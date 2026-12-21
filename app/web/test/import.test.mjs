// What the import dialog guesses from a file's top: node --test app/web/test/import.test.mjs
import test from "node:test";
import assert from "node:assert/strict";

globalThis.window = {};
const { sniff, guessRoles, clockLabels, unitNotes, clockStats, timeStats, parseFactor, scaleFields, densityOf } = await import("../ui/js/import.js");

const seq = (n, f) => Array.from({ length: n }, (_, i) => f(i));
const read = (name, lines) => { const s = sniff(name, lines.join("\n") + "\n"); return { s, g: guessRoles(s) }; };

test("a clock column that only drifts upward is not the time column", () => {
  const { s, g } = read("sats.csv", ["MJD,E08 phase (s),G08 phase (s)", ...seq(30, (i) => `${60904 + i / 2880},${1e-4 + i * 1e-9},${5e-4 + i * 2e-9}`)]);
  assert.equal(s.nCols, 3);
  assert.deepEqual([g.time, g.value, g.timeUnit], [1, 2, 86400]);
});

test("a table of phase noise is told by its column names, or by sparse offsets beside levels in dBc/Hz", () => {
  const offsets = [1, 10, 100, 1e3, 1e4, 1e5];
  assert.equal(read("pn.csv", ["Offset (Hz),L(f) (dBc/Hz)", ...offsets.map((f, i) => `${f},${-100 - 13 * i}`)]).s.kindHint, "spectrum");
  assert.equal(read("pn.txt", offsets.map((f, i) => `${f} ${-100 - 13 * i}`)).s.density, "L");
  assert.deepEqual(["f,S_phi (rad^2/Hz)", "f,Sx", "f,S_y (1/Hz)"].map((n) => densityOf(n.split(","), [offsets, offsets])), ["Sphi", "Sx", "Sy"]);
  // A phase record in nanoseconds keeps its kind: its time column climbs in even steps.
  const ns = read("ns.csv", seq(400, (i) => `${i + 1},${-50 - Math.sin(i)}`)).s;
  assert.deepEqual([ns.kindHint === "spectrum", ns.density], [false, null]);
});

test("every column named for a reading is proposed as a clock, of the first one's kind", () => {
  const six = read("ens.csv", ["t (s),maser1 phase (s),maser2 phase (s),cs1 phase (s)", ...seq(30, (i) => `${i},${1e-9 * i},${2e-9 * i * i},${3e-9 * Math.sin(i)}`)]);
  assert.deepEqual([six.g.time, six.g.value, six.g.values], [1, 2, [2, 3, 4]]);
  const utc = read("labs.csv", ["MJD,UTC-UTC(NIST) (ns),UTC-UTC(PTB) (ns)", ...seq(30, (i) => `${50814 + 5 * i},${(i * 7) % 5},${(i * 3) % 4}`)]);
  assert.deepEqual([utc.g.values, utc.g.scaling], [[2, 3], 1e-9]);
  const mixed = read("m.csv", ["t,A phase (s),B freq,C phase (s)", ...seq(30, (i) => `${i},${1e-9 * i},${1e-12 * (i % 3)},${2e-9 * i}`)]);
  assert.deepEqual(mixed.g.values, [2, 4]);
  const units = read("u.csv", ["t (s),A phase (ns),B phase (s),C phase (ns)", ...seq(30, (i) => `${i},${1e-9 * i},${2e-9 * Math.sin(i)},${3 * Math.cos(i)}`)]);
  assert.deepEqual([units.g.values, units.g.scaling], [[2, 4], 1e-9]);
  const flag = read("f.dat", ["# t  ratio  flag", ...seq(30, (i) => `${59646 + i / 86400}\t${(i % 3 - 1) * 1e-15}\t1`)]);
  assert.deepEqual(flag.g.values, [2]);
  assert.deepEqual(read("plain.csv", seq(20, (i) => `${i},${1e-9 * Math.cos(i)},${3e-9 * Math.sin(i)}`)).g.values, [2]);
});

test("MJD in a column headed t is days; seconds of day at 10 Hz stay seconds", () => {
  const mjd = read("r.dat", ["# t  ratio  flag", ...seq(30, (i) => `${(59638.801389 + i / 86400).toFixed(6)} ${-7e-15 + i * 1e-17} 1`)]);
  assert.deepEqual([mjd.g.time, mjd.g.timeUnit], [1, 86400]);
  const sod = read("s.csv", ["t,phase", ...seq(30, (i) => `${(43200 + i / 10).toFixed(1)},${1e-9 * i}`)]);
  assert.deepEqual([sod.g.time, sod.g.timeUnit], [1, 1]);
});

test("a blank-separated file named .csv is split on blanks", () => {
  const { s, g } = read("phase.csv", seq(20, (i) => `${i} ${35 + i / 10}`));
  assert.equal(s.nCols, 2);
  assert.equal(s.delimName, "whitespace-separated");
  assert.deepEqual([g.time, g.value], [1, 2]);
});

test("a comma-separated file with any extension is split on commas", () => {
  const { s, g } = read("phase.txt", seq(20, (i) => `${i},${1e-9 * i}`));
  assert.equal(s.nCols, 2);
  assert.equal(s.delimName, "comma-separated");
  assert.deepEqual([g.time, g.value], [1, 2]);
});

test("a one-column file gets its sample interval from a 'data interval' note", () => {
  const { s, g } = read("p.txt", ["# data interval 1.0 s", ...seq(20, (i) => `${1e-9 * i}`)]);
  assert.equal(s.tau0Hint, 1);
  assert.equal(g.time, 0);
});

test("units come from the column name", () => {
  const { g } = read("utc.csv", ["MJD,UTC-UTC(NIST) (ns)", ...seq(20, (i) => `${50814 + 5 * i},${(i * 7) % 5}`)]);
  assert.equal(g.scaling, 1e-9);
});

test("readings far below a nanosecond are frequency, and a comment line can name the columns", () => {
  const { s, g } = read("ratio.dat", ["# t  ratio  flag", ...seq(20, (i) => `${59646 + i / 86400}\t${(i % 3 - 1) * 1e-15}\t1`)]);
  assert.deepEqual(s.names, ["t", "ratio", "flag"]);
  assert.equal(s.kindHint, "frequency");
  assert.deepEqual([g.time, g.value], [1, 2]);
});

test("a typed scale is a number or a short expression, nothing else", () => {
  assert.equal(parseFactor("1e-9"), 1e-9);
  assert.equal(parseFactor(" 2 * (3 + 4) / 7 - .5"), 1.5);
  assert.equal(parseFactor("500000"), 5e5);
  assert.ok(Math.abs(parseFactor("1/(2*pi*518.295836590863e12)") / 3.0709e-16 - 1) < 1e-4);
  for (const bad of ["", "-1", "0", "abc", "process.exit()", "1/0", "2**", "1/*2*/", "2**3", "(1", "1)", "1 2", "1e"]) assert.ok(Number.isNaN(parseFactor(bad)), bad);
});

test("reopening a clock with a typed scale keeps it in the factor field", () => {
  assert.deepEqual(scaleFields("phase", 1e-9), { scaling: 1e-9, factor: "" });
  assert.deepEqual(scaleFields("phase", 3.07e-16), { scaling: 1, factor: "3.07e-16" });
  assert.deepEqual(scaleFields("frequency", 1e-9, "5e5"), { scaling: 1e-9, factor: "5e5" });
  assert.equal(parseFactor(scaleFields("phase", 3.07e-16).factor), 3.07e-16);
});

test("a BIPM UTC - UTC(k) file is recognized by its header despite the '+/-' columns", () => {
  const rows = seq(30, (i) => `${50814 + 5 * i}   ${i % 4}.5   +/-   0.2   2.1   2.1   `);
  const s = sniff("utc-lab", ["  MJD  [UTC-UTC(LAB )]/ns  uA/ns  uB/ns  u/ns  \r", "\r", ...rows, "\x1a"].join("\n"));
  assert.equal(s.format, "bipm_utc");
  assert.deepEqual([s.nCols, s.nRows, s.names[1], s.kindHint, s.bad], [2, 30, "UTC-UTC(LAB) (ns)", "phase", null]);
  assert.deepEqual([guessRoles(s).time, guessRoles(s).value, guessRoles(s).timeUnit, guessRoles(s).scaling], [1, 2, 86400, 1e-9]);
});

test("a BIPM rapid UTC file is recognized by its '#' heading despite a remark", () => {
  const rows = seq(10, (i) => `${60000 + i}       ${i}.5${i === 4 ? "    # -22.2   # erroneous value" : ""}`);
  const s = sniff("utcr-lab", ["# MJD  [UTCr-UTC(LAB)]/ns", ...rows, "", "# notes"].join("\n"));
  assert.deepEqual([s.format, s.formatLabel, s.nRows, s.names[1], s.bad], ["bipm_utc", "BIPM UTCr − UTC(LAB)", 10, "UTCr-UTC(LAB) (ns)", null]);
  assert.deepEqual([guessRoles(s).time, guessRoles(s).value, guessRoles(s).timeUnit, guessRoles(s).scaling], [1, 2, 86400, 1e-9]);
});

test("a RINEX clock file lists its clocks and takes the clock's own epochs", () => {
  const rec = (kind, n, min, sec, x) => `${kind} ${n} 2025 08 17 00 ${String(min).padStart(2, "0")} ${String(sec).padStart(2, "0")}.000000  2   ${x}E-07  2.5E-11`;
  const lines = ["     3.04                 C                    M                   RINEX VERSION / TYPE", "                                                            END OF HEADER"];
  for (let k = 0; k < 8; k++) {
    const m = k >> 1, sec = (k & 1) * 30;
    lines.push(rec("AS", "G08", m, sec, 1 + k));
    if (!sec && m % 2 === 0) lines.push(rec("AR", "ALGO00CAN", m, 0, 2 + m));
  }
  const { s, g } = read("clk.clk", lines);
  assert.equal(s.format, "rinex_clk");
  assert.deepEqual(s.names, ["MJD", "ALGO00CAN", "G08"]);
  assert.equal(s.nRows, 8);
  assert.deepEqual(s.clocks, ["station · 2 epochs", "satellite · 8 epochs"]);
  assert.deepEqual([g.time, g.timeUnit], [1, 86400]);
  assert.equal(s.columns[0][1] - s.columns[0][0] > 0, true);
  assert.equal(s.columns[2][5], 6e-7);
  // Each clock on its own grid: the station every 2 min, the satellite every 30 s.
  assert.deepEqual(clockStats(s, 1, [2, 3], 86400).map((p) => [p.ts.tau0, p.n]), [[120, 2], [30, 8]]);
});

test("exact timestamps keep their own step on a short record", () => {
  assert.equal(timeStats(seq(10, (i) => 86400 * i)).tau0, 86400);       // not 86000
  assert.equal(timeStats([0.89, 4.03, 7.18]).tau0, 3.14);                  // ties as the reader rounds
  assert.equal(timeStats(seq(30, (i) => 1 + i / 86400).map((x) => Math.round(x * 1e6) / 1e6), 86400).tau0, 1);
});

test("a RINEX clock bias with a D exponent is read", () => {
  const { s } = read("old.clk", ["     2.00           C                   G                   RINEX VERSION / TYPE", "                                                            END OF HEADER",
    "AS G01  2025 08 17 23 59 30.000000  2   -.123000000000D-03  .250000000000D-10"]);
  assert.equal(s.columns[1][0], -1.23e-4);
});

test("a session saved with the on/off bias setting opens with its menu value", async () => {
  const { applySession } = await import("../ui/js/session.js");
  const s = {};
  applySession(s, { settings: { bias: false } });
  assert.equal(s.bias, "none");
});

test("a clock is named for its column without the unit and the word for the reading", () => {
  assert.deepEqual(clockLabels(["maser1 phase (s)", "maser2 phase (s)"]), ["maser1", "maser2"]);
  assert.deepEqual(clockLabels(["UTC-UTC(NIST) (ns)", "UTC-UTC(PTB) (ns)"]), ["UTC-UTC(NIST)", "UTC-UTC(PTB)"]);
  assert.deepEqual(clockLabels(["A freq", "B freq"]), ["A", "B"]);
  assert.deepEqual(clockLabels(["phase (s)"]), ["phase"]);
  assert.deepEqual(clockLabels(["x phase (s)", "x phase (ns)"]), ["x phase (s)", "x phase (ns)"]);   // names that would meet keep their headings
});

test("the unit notes follow the size of the readings and the words in the names", () => {
  const walk = seq(100, (i) => 3 * i * Math.sin(i));
  const rad = unitNotes({ names: ["nist-yb-phase-rad.csv", "phase"], kind: "phase", scale: 1, columns: [walk] });
  assert.equal(rad.length, 2);
  assert.match(rad[0], /says rad/);
  assert.match(rad[1], /moves by .* s/);
  assert.deepEqual(unitNotes({ names: ["nist-yb-phase-rad.csv"], kind: "phase", scale: 1e-3, columns: [walk] }), []);   // a stated scale is trusted
  assert.deepEqual(unitNotes({ names: ["clean.csv", "UTC phase"], kind: "phase", scale: 1, columns: [seq(100, (i) => 1e-9 * i)] }), []);
  assert.match(unitNotes({ names: ["osc.csv", "freq"], kind: "frequency", scale: 1, columns: [seq(100, () => 1.0001)] })[0], /fractional frequency reaches/);
  assert.deepEqual(unitNotes({ names: ["ens.csv", "maser1 phase (s)"], kind: "phase", scale: 1, columns: [seq(100, (i) => 1e-9 * i)] }), []);   // "ens" is not "ns"
});

test("range selection only listens to relayout on the phase view", async () => {
  const { state } = await import("../ui/js/state.js");
  const prev = { doc: globalThis.document, ro: globalThis.ResizeObserver, gcs: globalThis.getComputedStyle, plotly: window.Plotly };
  const handlers = {};
  const stubEl = () => ({ innerHTML: "", textContent: "", hidden: false, style: {}, dataset: {}, classList: { toggle() {} },
    on: (ev, fn) => { handlers[ev] = fn; }, addEventListener() {}, querySelector: () => stubEl(), querySelectorAll: () => [] });
  const plotEl = stubEl();
  const root = { ...stubEl(), querySelector: (sel) => (sel === "[data-ref=plot]" ? plotEl : stubEl()) };
  const relayouts = [];
  window.Plotly = { react() {}, relayout: (_el, u) => relayouts.push(u), Plots: { resize() {} } };
  globalThis.document = { activeElement: null, documentElement: {} };
  globalThis.ResizeObserver = class { observe() {} };
  globalThis.getComputedStyle = () => ({ getPropertyValue: () => "" });
  const savedState = { clocks: state.clocks, activeClock: state.activeClock, dataDrag: state.dataDrag, dataView: state.dataView };
  try {
    const clock = { id: 1, name: "c1", slot: 0, kind: "phase", source: { type: "synth", n: 100, tau0: 1, seed: 1 }, range: null,
      record: { n: 100, tau0: 1, kind: "phase", series: { t: seq(100, (i) => i), x: seq(100, (i) => 1e-9 * i) },
        check: { samples: 100, span_s: 99, gaps: 0, filled: 0, outliers: 0, drift_per_day: 0, outlier_t: [], outlier_x: [] } } };
    state.clocks = [clock]; state.activeClock = 1; state.dataDrag = "range"; state.dataView = "phase";
    const { mount } = await import("../ui/js/pages/data.js");
    mount(root, { status() {} });
    await new Promise((r) => setImmediate(r));
    assert.equal(typeof handlers.plotly_relayout, "function");
    for (const view of ["drift", "hist", "acf"]) {
      state.dataView = view;
      handlers.plotly_relayout({ "xaxis.range[0]": 10, "xaxis.range[1]": 50 });
      assert.equal(clock.range, null, view);
    }
    state.dataView = "phase";
    handlers.plotly_relayout({ "xaxis.range[0]": 10, "xaxis.range[1]": 50 });
    assert.deepEqual(clock.range, [10, 50]);
    assert.equal(relayouts.length, 1);
  } finally {
    Object.assign(state, savedState);
    globalThis.document = prev.doc; globalThis.ResizeObserver = prev.ro; globalThis.getComputedStyle = prev.gcs; window.Plotly = prev.plotly;
  }
});

test("range sample count rounds floating-point endpoints", async () => {
  const { state } = await import("../ui/js/state.js");
  const { holdoverKey } = await import("../ui/js/core.js");
  const prevFrac = state.hold.frac;
  try {
    state.hold.frac = 1;
    // (0.6 - 0) / 0.1 === 5.999999999999999: 7 samples, not 6.
    const clock = { kind: "phase", source: { type: "synth", n: 100, tau0: 0.1, seed: 1 }, range: [0, 0.6], record: { n: 100, tau0: 0.1 } };
    const { args } = JSON.parse(holdoverKey(clock));
    const train = Number(args[args.indexOf("--train") + 1]);
    assert.ok(Math.abs(train - 0.7) < 1e-12, `expected 0.7, got ${train}`);
  } finally {
    state.hold.frac = prevFrac;
  }
});

test("kHz, MHz and GHz column units match Hz handling", () => {
  assert.deepEqual(clockLabels(["osc1 (kHz)", "osc2 (MHz)", "osc3 [GHz]"]), ["osc1", "osc2", "osc3"]);
  for (const unit of ["kHz", "MHz", "GHz"]) {
    const notes = unitNotes({ names: ["osc.csv", `freq (${unit})`], kind: "frequency", scale: 1, columns: [seq(20, () => 1e-12)] });
    assert.match(notes[0] ?? "", new RegExp(`says ${unit.toLowerCase()}`));
  }
});
