// The import dialog: shows the top of a file, lets the user say which column
// is time and which is the value, the record type, units and τ0, and returns
// the reader settings for the core. openImport() resolves to null on cancel.
import { sniff, guessRoles, clockLabels, unitNotes, clockStats, thin, parseFactor, scaleFields, PHASE_UNITS, FREQ_UNITS, TIME_UNITS } from "./import.js";
import { escapeHtml as h, thousands, duration, interval, num, hertz, share, FILL_TESTED } from "./format.js";
import { seriesColor, hexAlpha } from "./plot.js";

const FILE_ICON = `<svg width="22" height="26" viewBox="0 0 22 26" fill="none" stroke="currentColor" stroke-width="1.8" aria-hidden="true"><path d="M3 2h10l6 6v16H3z"/><path d="M13 2v6h6"/></svg>`;

// Settings are remembered per file format: same extension, column count
// and column names.
const formatKey = (s) => `sigmatau.import.${s.name.toLowerCase().split(".").pop()}.${s.nCols}.${s.names.join("|")}`;
function remembered(s) {
  try { return JSON.parse(localStorage.getItem(formatKey(s)) ?? "null"); } catch { return null; }
}
function remember(s, st) {
  try {
    if (!st.remember) { localStorage.removeItem(formatKey(s)); return; }
    localStorage.setItem(formatKey(s), JSON.stringify({ kind: st.kind, time_col: st.time, timeUnit: st.timeUnit, value_cols: st.values, scaling: st.scaling, factor: st.factor, tau0: st.tau0In, against: st.against, keep_zeros: st.keepZeros,
      density: st.density, carrier: st.carrierIn }));
  } catch { /* storage off: nothing to remember */ }
}

// The spectral densities a table of phase noise may hold, as the core's --density names them.
export const DENSITIES = [["L", "ℒ(f) in dBc/Hz"], ["Sphi", "S_φ(f) in rad²/Hz"], ["Sx", "S_x(f) in s²/Hz"], ["Sy", "S_y(f) in 1/Hz"]];

// `prev`: settings of the clocks being re-imported (Import settings…); it
// always shows the dialog. `pick`: the names of the clocks to propose (an
// example file), which also shows it. Otherwise settings remembered for files
// like this one load the file without asking.
export function openImport(file, prev = null, pick = null) {
  const dlg = document.getElementById("import-dialog");
  const s = sniff(file.name, file.text);
  const guess = guessRoles(s);
  const mem = prev || pick ? null : remembered(s);
  const named = pick?.map((n) => s.names.findIndex((m) => m?.toLowerCase() === n.toLowerCase()) + 1).filter((c) => c > 0) ?? [];
  if (named.length) guess.values = named;
  const p = prev ?? mem;
  const kind0 = s.kindHint ?? p?.kind ?? "phase";
  const st = {
    kind: kind0,
    time: p?.time_col ?? guess.time,          // 0 = no time column
    timeUnit: p?.timeUnit ?? guess.timeUnit,
    values: (p?.value_cols ?? guess.values).filter((c) => c >= 1 && c <= Math.max(1, s.nCols)),
    tau0In: p?.tau0 ?? s.tau0Hint ?? "",     // no guess: without a time column τ0 must be given
    against: p?.against ?? "",
    keepZeros: p?.keep_zeros ?? false,          // Stable32 file: zeros are readings, not gaps
    ...scaleFields(kind0, p?.scaling ?? guess.scaling ?? 1, p?.factor ?? ""),  // factor: a typed scale, which replaces the unit choice
    remember: true,
    labels: { ...(prev?.clockNames ?? {}) },   // column → the name typed for its clock
    // A phase-noise table: the density its second column holds and the carrier in Hz, as typed.
    density: p?.density ?? s.density ?? "L",
    carrierIn: p?.carrier ? String(p.carrier) : "",
  };
  if (!st.values.length) st.values = [guess.value];
  st.values = st.values.filter((c) => c !== st.time);
  if (!st.values.length) { st.time = 0; st.values = [guess.value]; }
  const fromMemory = !!mem;
  // In a clock list the first clock is only a default: the first click picks instead of adding.
  let picked = !!p || named.length > 0;

  // `ts` and `tau0` of the first clock; `per`, each clock's stats (their own grids in a RINEX file).
  const derived = () => {
    const per = clockStats(s, st.time, st.values, st.timeUnit), ts = per[0].ts;
    const tau0 = ts && ts.tau0 > 0 ? ts.tau0 : Number(st.tau0In);
    const sum = (k) => per.reduce((a, p) => a + (p.ts?.[k] ?? 0), 0);
    // A Stable32 file marks a gap with 0, except the end points of phase data.
    const zeros = s.format !== "stable32" ? 0 : st.values.reduce((a, c) => a + (s.columns[c - 1] ?? [])
      .filter((x, i, v) => x === 0 && !(st.kind === "phase" && (i === 0 || i === v.length - 1))).length, 0);
    const slots = per.reduce((a, p) => a + (p.ts ? Math.round(p.ts.span / p.ts.tau0) + 1 : 0), 0);
    return { ts, tau0, per, gaps: sum("gaps"), missing: sum("missing"), slots, zeros };
  };
  const colName = (c) => s.names[c - 1] || `column ${c}`;
  // What a clock is called when nothing is typed: its column name, or the file's name for a single clock.
  const defaultNames = () => (st.values.length > 1 ? clockLabels(st.values.map(colName)) : [file.name.replace(/\.[^.]+$/, "")]);
  const defaultName = (c) => defaultNames()[Math.max(0, st.values.indexOf(c))];
  const carrier = () => Number(st.carrierIn.replace(/\s/g, ""));
  const needsCarrier = () => st.density === "L" || st.density === "Sphi";
  // A table: rising offsets in column 1, and the carrier where the density needs it.
  const tableError = () => {
    const f = s.columns[0] ?? [], c = st.values[0];
    if (c === 1 || !(f[0] > 0) || !f.every((x, i) => i === 0 || x > f[i - 1])) return "The first column must hold the offset frequencies in Hz, rising, and another column the spectrum.";
    return needsCarrier() && !(carrier() > 0) ? "Enter the carrier frequency: ℒ(f) and S_φ(f) need it." : "";
  };
  const tableSettings = () => ({
    kind: "spectrum", format: null, time_col: 1, timeUnit: 1, value_cols: [st.values[0]],
    names: [s.names[st.values[0] - 1] || null], shortNames: [null], labels: [(st.labels[st.values[0]] ?? "").trim() || null],
    against: "", header: s.header, scaling: 1, tau0: null, gaps: 0, keep_zeros: false, blanks: 0,
    density: st.density, carrier: needsCarrier() ? carrier() : null,
    sourceInfo: `${s.delimName.replace("-separated", "")} · phase-noise table, ${DENSITIES.find(([d]) => d === st.density)[1]}${needsCarrier() ? ` · carrier ${hertz(carrier())}` : ""}`,
    unitName: "", remembered: fromMemory && !prev,
  });
  const settings = () => {
    if (st.kind === "spectrum") return tableSettings();
    const { tau0, gaps, zeros } = derived();
    const units = st.kind === "phase" ? PHASE_UNITS : FREQ_UNITS;
    return {
      kind: st.kind,
      format: s.format,
      time_col: st.time,
      timeUnit: st.timeUnit,
      value_cols: [...st.values],
      names: st.values.map((c) => s.names[c - 1] || null),
      shortNames: clockLabels(st.values.map((c) => s.names[c - 1] || "")).map((n) => n || null),
      labels: st.values.map((c) => (st.labels[c] ?? "").trim() || null),
      against: st.against.trim(),
      header: s.header,
      scaling: parseFactor(st.factor) || st.scaling,
      tau0,
      gaps,
      keep_zeros: st.keepZeros,
      // NaN readings (SCPI 9.91E+37, Stable32 zeros), which a frequency record must have filled
      blanks: st.values.reduce((a, c) => a + (s.columns[c - 1] ?? []).filter((x) => !Number.isFinite(x) || x === 9.91e37).length, 0)
        + (st.kind === "frequency" && !st.keepZeros ? zeros : 0),
      // (the clocks of a RINEX file differ in τ₀: the Data page gives each its own)
      sourceInfo: `${s.formatLabel ?? (s.stable32 ? "Stable32 file" : s.delimName.replace("-separated", ""))} · ${st.kind}${s.clocks ? "" : ` · τ₀ ${interval(tau0)}`}` +
        (s.comments + s.header ? ` · ${s.comments + s.header} header line${s.comments + s.header > 1 ? "s" : ""} read automatically` : ""),
      unitName: parseFactor(st.factor) ? `readings × ${num(parseFactor(st.factor), 4)}` : (units.find(([f]) => f === st.scaling) ?? units[0])[1],
      remembered: fromMemory && !prev,
    };
  };

  // Remembered format: load straight away when the file still makes sense
  // and no Stable32 zero would silently become a gap.
  if (fromMemory && !prev && s.nCols && !s.bad && (st.kind === "spectrum" ? !tableError() : derived().tau0 > 0 && (!derived().zeros || st.keepZeros))) return Promise.resolve(settings());

  return new Promise((resolve) => {
    const finish = (out) => { dlg.close(); resolve(out); };

    const render = () => {
      if (st.kind === "spectrum") return renderTable();
      const { ts, tau0, per, gaps, missing, slots, zeros } = derived();
      const units = st.kind === "phase" ? PHASE_UNITS : FREQ_UNITS;
      if (!units.some(([f]) => f === st.scaling)) st.scaling = 1;
      const factor = parseFactor(st.factor);
      const unitName = factor ? `readings × ${num(factor, 4)}` : units.find(([f]) => f === st.scaling)[1];
      const role = (c) => (c === st.time ? "time" : st.values.includes(c) ? "value" : "ignore");
      const several = st.values.length > 1;
      const color = (c) => seriesColor(st.values.indexOf(c));

      const pills = Array.from({ length: s.nCols }, (_, i) => {
        const c = i + 1, r = role(c);
        const timeOpts = TIME_UNITS.map(([f, l]) =>
          `<option value="time:${f}" ${r === "time" && f === st.timeUnit ? "selected" : ""}>${l} ▾</option>`).join("");
        return `<select class="${r}" data-col="${c}" aria-label="Column ${c} holds" ${r === "value" ? `style="background:${color(c)};border-color:${color(c)}"` : ""}>
          <option value="ignore" ${r === "ignore" ? "selected" : ""}>Ignore ▾</option>
          ${timeOpts}
          <option value="value" ${r === "value" ? "selected" : ""}>Clock: ${h(colName(c))} ▾</option>
        </select>`;
      }).join("");

      const cls = (c) => (role(c) === "ignore" ? "" : role(c));
      const tint = (c, a) => (role(c) === "value" ? ` style="background:${hexAlpha(color(c), a)}${a > 0.15 ? `;color:${color(c)}` : ""}"` : "");
      const topRows = s.top.map(({ ln, text }) => {
        if (ln === s.namesLine) {
          return `<tr class="names"><td class="ln">${ln}</td>${s.names.map((n, i) =>
            `<td class="${cls(i + 1)}"${tint(i + 1, 0.2)} data-col="${i + 1}" title="Click to add or drop this column as a clock">${h(n)}</td>`).join("")}</tr>`;
        }
        return `<tr class="comment"><td class="ln">${ln}</td><td colspan="${Math.max(1, s.nCols)}">${h(text)}</td></tr>`;
      }).join("");
      const bodyRows = s.rows.map(({ ln, f }) =>
        `<tr><td class="ln">${ln}</td>${Array.from({ length: s.nCols }, (_, i) =>
          `<td class="${cls(i + 1)}"${tint(i + 1, 0.1)}>${h(f[i] ?? "")}</td>`).join("")}</tr>`).join("");
      const more = s.nRows - s.rows.length;

      const counts = per.map((p) => p.n), lo = Math.min(...counts), hi = Math.max(...counts);
      const taus = [...new Set(per.filter((p) => p.ts?.tau0 > 0).map((p) => p.ts.tau0).sort((a, b) => a - b).map((t) => num(t, 4)))];
      const spanS = ts ? Math.max(...per.map((p) => p.ts?.span ?? 0)) : tau0 * (s.nRows - 1);
      const summary = s.nCols
        ? `${several ? `${st.values.length} clocks · ${lo === hi ? `${thousands(hi)} samples each` : `${thousands(lo)} to ${thousands(hi)} samples`}` : `${thousands(hi)} samples`} · ${duration(spanS)} · ${st.kind === "phase" ? "phase" : "frequency"} in ${unitName}${st.against.trim() ? ` · vs ${h(st.against.trim())}` : ""}`
        : "";
      const err = !s.nCols ? "No numeric rows found in this file."
        : s.bad ? `Line ${s.bad} is not numeric. The core will refuse the file.`
        : !(tau0 > 0) ? "Enter the sample interval τ₀: this file has no time column."
        : st.factor.trim() && !factor ? "The scale factor is not a positive number." : "";

      // One normalized line per clock column.
      const lines = st.values.map((c, k) => {
        const pts = thin(s.columns[c - 1] ?? [], 200).filter((p) => Number.isFinite(p[1]));
        if (pts.length < 2) return "";
        const ys = pts.map((p) => p[1]);
        const lo = Math.min(...ys), hi = Math.max(...ys), x1 = pts[pts.length - 1][0] || 1;
        const sy = (y) => (hi > lo ? 80 - ((y - lo) / (hi - lo)) * 64 : 48);
        return `<polyline fill="none" stroke="${seriesColor(k)}" stroke-width="1.6" vector-effect="non-scaling-stroke" points="${pts.map((p) => `${(12 + (p[0] / x1) * 306).toFixed(1)},${sy(p[1]).toFixed(1)}`).join(" ")}"/>`;
      }).join("");
      const spark = lines ? `<svg viewBox="0 0 330 92" preserveAspectRatio="none" width="100%" height="100%">${lines}</svg>` : "";

      const gap = gaps
        ? `<div class="gap-card"><b>${thousands(gaps)} gap${gaps > 1 ? "s" : ""} in the ${s.clocks ? "clock epochs" : "time column"}</b>${thousands(missing)} missing sample${missing === 1 ? "" : "s"}, ${share(missing, slots)} of the span. ${st.kind === "phase"
          ? "They stay in the record as gaps. <i>Fill gaps by reflection</i> on the Data page fills them, for the estimators that need a complete record."
          : `A frequency record cannot be read with gaps, so <i>Fill gaps by reflection</i> is on for it on the Data page${missing > FILL_TESTED * slots
            ? `: the filler makes ${share(missing, slots)} of what is analyzed, more than the 30 % it was tested for, and the results describe it as much as the clock.` : "."}`}</div>`
        : "";
      const notes = unitNotes({ names: [file.name, ...st.values.map(colName)], kind: st.kind, scale: factor || st.scaling, columns: st.values.map((c) => s.columns[c - 1] ?? []) });
      const unitCard = notes.length
        ? `<div class="gap-card"><b>Check the unit</b>${h(notes.join(" "))} Choose the unit or type a scale factor above.</div>`
        : "";
      const zeroCard = zeros
        ? `<div class="gap-card"><b>${thousands(zeros)} zero reading${zeros > 1 ? "s" : ""}</b>Stable32 marks a gap with 0${st.keepZeros ? `; ${zeros > 1 ? "they are" : "it is"} kept as ${zeros > 1 ? "readings" : "a reading"} here` : `, so ${zeros > 1 ? "they are" : "it is"} read as ${zeros > 1 ? "gaps" : "a gap"}`}.
            <label class="check"><input type="checkbox" id="imp-keep-zeros" ${st.keepZeros ? "checked" : ""}>Keep zeros as readings (a quantized record)</label></div>`
        : "";
      const tauLine = ts && ts.tau0 > 0
        ? `<div class="tau-line"><span class="mono">${taus.join(" and ")} s</span><span class="ok">✓ ${taus.length > 1 ? "each clock from its own epochs" : `from the time column${per.every((p) => p.ts?.even) ? ", evenly spaced" : ", grid step"}`}</span></div>`
        : `<div class="tau-line"><input type="number" id="imp-tau0" min="0" step="any" value="${h(st.tau0In)}" aria-label="Sample interval in seconds"> <span class="muted small">s${s.tau0Hint ? " · from the file header" : " · no time column"}</span></div>`;

      dlg.innerHTML = `
        <div class="imp-head">${FILE_ICON}
          <div><b>Import ${h(s.name)}</b><span class="muted small">${thousands(s.lines)} lines · ${s.formatLabel ?? `${s.delimName}${s.stable32 ? " · Stable32 file" : ""}`}</span></div>
          <span class="grow"></span><span>${s.clocks ? "Click a clock to pick it, then more to add them" : "Click a column heading to choose what it holds"}</span>
        </div>
        <div class="imp-body">
          <div class="imp-main">
            ${s.clocks ? `<input type="search" id="imp-find" class="wide-input" placeholder="Find a clock, e.g. G08 or ALGO" aria-label="Find a clock">
            <div class="preview"><table class="clock-list"><tbody>${s.clocks.map((info, i) =>
              `<tr class="names" data-find="${h(s.names[i + 1].toLowerCase())}"><td class="${cls(i + 2)}"${tint(i + 2, 0.2)} data-col="${i + 2}" tabindex="0" role="checkbox" aria-checked="${role(i + 2) === "value"}" title="${picked ? "Click to add or drop this clock" : "Click to pick this clock"}">${h(s.names[i + 1])}</td><td class="muted">${h(info)}</td></tr>`).join("")}</tbody></table></div>`
            : `            <div class="roles" style="grid-template-columns: repeat(${Math.max(1, s.nCols)}, minmax(0, 1fr))">${pills}</div>
            <div class="preview"><table>
              <colgroup><col style="width:44px">${"<col>".repeat(Math.max(1, s.nCols))}</colgroup>
              ${topRows}${bodyRows}
              ${more > 0 ? `<tr><td class="more" colspan="${s.nCols + 1}">… ${thousands(more)} more rows</td></tr>` : ""}
            </table></div>`}
            <div class="imp-notes">
              ${s.comments ? `<span>Skipped: lines starting with #</span>` : ""}
              ${s.namesLine ? `<span>Column names from line ${s.namesLine}</span>` : s.header ? `<span>${s.header} header line${s.header > 1 ? "s" : ""} skipped</span>` : ""}
            </div>
          </div>
          <div class="imp-side">
            ${s.format === "table" ? `<div><label class="lbl">Record type</label>
              <div class="seg" role="group"><button type="button" data-kind="phase" class="${st.kind === "phase" ? "on" : ""}" aria-pressed="${st.kind === "phase"}">Phase (time error)</button><button type="button" data-kind="frequency" class="${st.kind === "frequency" ? "on" : ""}" aria-pressed="${st.kind === "frequency"}">Fractional frequency</button></div>
              <div class="muted small" style="margin-top:6px">Units come from the column name, such as (ns) or ppb.</div></div>`
            : s.format ? `<div><label class="lbl">Record type</label>
              <div class="muted small">${h(s.formatLabel)}: read as ${st.kind === "phase" ? "phase in seconds" : "fractional frequency"}${s.format === "counter" && st.kind === "frequency" ? " against the nominal frequency (the mean reading to 4 significant figures)" : ""}.</div></div>`
            : `<div><label class="lbl">Record type</label>${kindSeg()}</div>
            <div><label class="lbl" for="imp-units">${st.kind === "phase" ? "Phase units" : "Frequency units"}</label>
              <select id="imp-units">${units.map(([f, l]) => `<option value="${f}" ${f === st.scaling ? "selected" : ""}>${l}</option>`).join("")}</select>
              <input type="text" id="imp-factor" class="wide-input" placeholder="or a factor, e.g. 1/(2*pi*5e14) for radians" value="${h(st.factor)}" aria-label="Scale factor" style="margin-top:6px">
              ${st.factor.trim() && !factor ? `<div class="muted small err" style="margin-top:4px">Not a positive number.</div>` : ""}</div>`}
            <div><label class="lbl">Sample interval τ<sub>0</sub></label>${tauLine}</div>
            ${unitCard}${gap}${zeroCard}
            <div><label class="lbl" for="imp-against">Measured against</label>
              <input type="text" id="imp-against" class="wide-input" placeholder="e.g. H-maser" value="${h(st.against)}">
              <div class="muted small" style="margin-top:6px">You can switch the reference to any clock later, in the Clocks list.</div></div>
            <div><label class="lbl">${several ? "Clock names" : "Clock name"}</label>
              <div class="name-list">${st.values.map((c) => `<label class="name-row"><span class="clock-dot" style="background:${color(c)}"></span>
                <input type="text" data-name="${c}" placeholder="${h(defaultName(c))}" value="${h(st.labels[c] ?? "")}" aria-label="Name of the clock in column ${c}"></label>`).join("")}</div></div>
            <div><label class="lbl">${several ? `${st.values.length} clocks from this file` : `Preview of ${h(colName(st.values[0]))}`}</label><div class="mini-plot">${spark}</div></div>
            <label class="check"><input type="checkbox" id="imp-remember" ${st.remember ? "checked" : ""}>Remember for files like this</label>
          </div>
        </div>
        <div class="imp-foot">
          <span class="summary">${err ? `<span class="err">${h(err)}</span>` : h(summary)}</span>
          <button class="btn" type="button" data-act="cancel">Cancel</button>
          <button class="btn btn-primary" type="button" data-act="load" ${err ? "disabled" : ""}>${several ? `Load ${st.values.length} clocks` : "Load record"}</button>
        </div>`;
    };

    // The record types of a file of plain columns; two or more columns may hold a table of phase noise.
    const kindSeg = () => `<div class="seg kind-seg" role="group">${[["phase", "Phase (time error)"], ["frequency", "Fractional frequency"], ...(s.nCols >= 2 ? [["spectrum", "Phase noise"]] : [])]
      .map(([k, l]) => `<button type="button" data-kind="${k}" class="${st.kind === k ? "on" : ""}" aria-pressed="${st.kind === k}">${l}</button>`).join("")}</div>`;

    // A table of phase noise: offsets in column 1, the spectrum in the column picked.
    const renderTable = () => {
      if (st.values[0] === 1 || !st.values.length) st.values = [2];
      st.values = st.values.slice(0, 1);
      const v = st.values[0], f = s.columns[0] ?? [], err = s.bad ? `Line ${s.bad} is not numeric. The core will refuse the file.` : tableError();
      const pills = Array.from({ length: s.nCols }, (_, i) => i + 1).map((c) => c === 1
        ? `<select class="time" data-col="1" aria-label="Column 1 holds" disabled><option>Offset f (Hz)</option></select>`
        : `<select class="${c === v ? "value" : ""}" data-col="${c}" aria-label="Column ${c} holds" ${c === v ? `style="background:${seriesColor(0)};border-color:${seriesColor(0)}"` : ""}>
            <option value="ignore" ${c === v ? "" : "selected"}>Ignore ▾</option><option value="value" ${c === v ? "selected" : ""}>Spectrum: ${h(colName(c))} ▾</option></select>`).join("");
      const cell = (c, x) => `<td class="${c === 1 ? "time" : c === v ? "value" : ""}">${h(x ?? "")}</td>`;
      const rows = s.rows.map(({ ln, f: r }) => `<tr><td class="ln">${ln}</td>${Array.from({ length: s.nCols }, (_, i) => cell(i + 1, r[i])).join("")}</tr>`).join("");
      const names = s.namesLine ? `<tr class="names"><td class="ln">${s.namesLine}</td>${s.names.map((n, i) => cell(i + 1, n)).join("")}</tr>` : "";
      const pts = (s.columns[v - 1] ?? []).map((y, i) => [Math.log10(f[i]), y]).filter(([x, y]) => Number.isFinite(x) && Number.isFinite(y));
      const ys = pts.map((p) => p[1]), xs = pts.map((p) => p[0]);
      const [y0, y1, x0, x1] = [Math.min(...ys), Math.max(...ys), Math.min(...xs), Math.max(...xs)];
      const spark = pts.length > 1 ? `<svg viewBox="0 0 330 92" preserveAspectRatio="none" width="100%" height="100%"><polyline fill="none" stroke="${seriesColor(0)}" stroke-width="1.6" vector-effect="non-scaling-stroke" points="${pts.map(([x, y]) =>
        `${(12 + ((x - x0) / (x1 - x0 || 1)) * 306).toFixed(1)},${(y1 > y0 ? 80 - ((y - y0) / (y1 - y0)) * 64 : 48).toFixed(1)}`).join(" ")}"/></svg>` : "";
      dlg.innerHTML = `
        <div class="imp-head">${FILE_ICON}
          <div><b>Import ${h(s.name)}</b><span class="muted small">${thousands(s.lines)} lines · ${s.delimName}</span></div>
          <span class="grow"></span><span>Click a column heading to choose what it holds</span>
        </div>
        <div class="imp-body">
          <div class="imp-main">
            <div class="roles" style="grid-template-columns: repeat(${s.nCols}, minmax(0, 1fr))">${pills}</div>
            <div class="preview"><table><colgroup><col style="width:44px">${"<col>".repeat(s.nCols)}</colgroup>${names}${rows}
              ${s.nRows > s.rows.length ? `<tr><td class="more" colspan="${s.nCols + 1}">… ${thousands(s.nRows - s.rows.length)} more rows</td></tr>` : ""}</table></div>
            <div class="imp-notes">${s.namesLine ? `<span>Column names from line ${s.namesLine}</span>` : ""}</div>
          </div>
          <div class="imp-side">
            <div><label class="lbl">Record type</label>${kindSeg()}
              <div class="muted small" style="margin-top:6px">A table of a spectrum, read by the offset frequency. Stability gives the σ(τ) it integrates to; Spectrum draws it.</div></div>
            <div><label class="lbl" for="imp-density">The column holds</label>
              <select id="imp-density">${DENSITIES.map(([d, l]) => `<option value="${d}" ${d === st.density ? "selected" : ""}>${l}</option>`).join("")}</select></div>
            ${needsCarrier() ? `<div><label class="lbl" for="imp-carrier">Carrier frequency ν<sub>0</sub></label>
              <div class="tau-line"><input type="text" id="imp-carrier" inputmode="decimal" placeholder="e.g. 10e6" value="${h(st.carrierIn)}"> <span class="muted small">Hz</span></div></div>` : ""}
            <div><label class="lbl">Clock name</label>
              <div class="name-list"><label class="name-row"><span class="clock-dot" style="background:${seriesColor(0)}"></span>
                <input type="text" data-name="${v}" placeholder="${h(file.name.replace(/\.[^.]+$/, ""))}" value="${h(st.labels[v] ?? "")}" aria-label="Name of the clock"></label></div></div>
            <div><label class="lbl">Preview of ${h(colName(v))}</label><div class="mini-plot">${spark}</div></div>
            <label class="check"><input type="checkbox" id="imp-remember" ${st.remember ? "checked" : ""}>Remember for files like this</label>
          </div>
        </div>
        <div class="imp-foot">
          <span class="summary">${err ? `<span class="err">${h(err)}</span>` : h(`${thousands(f.length)} offsets from ${num(f[0], 4)} Hz to ${num(f[f.length - 1], 4)} Hz`)}</span>
          <button class="btn" type="button" data-act="cancel">Cancel</button>
          <button class="btn btn-primary" type="button" data-act="load" ${err ? "disabled" : ""}>Load table</button>
        </div>`;
    };

    const toggleCol = (c, restoreFocus = false) => {
      if (s.clocks && !picked) st.values = [c];
      else if (st.values.includes(c)) { if (st.values.length > 1) st.values = st.values.filter((v) => v !== c); }
      else { st.values.push(c); st.values.sort((a, b) => a - b); if (st.time === c) st.time = 0; }
      picked = true;
      render();
      if (restoreFocus) dlg.querySelector(`tr.names td[data-col="${c}"]`)?.focus();
    };
    dlg.onclick = (e) => {
      const kind = e.target.closest("[data-kind]")?.dataset.kind;
      if (kind) { st.kind = kind; render(); return; }
      const col = e.target.closest("tr.names td[data-col]")?.dataset.col;
      if (col) { toggleCol(Number(col)); return; }
      const act = e.target.closest("[data-act]")?.dataset.act;
      if (act === "cancel") finish(null);
      if (act === "load") {
        remember(s, st);
        finish(settings());
      }
    };
    dlg.onkeydown = (e) => {
      if (e.key !== "Enter" && e.key !== " ") return;
      const col = e.target.closest("tr.names td[data-col]")?.dataset.col;
      if (!col) return;
      e.preventDefault();
      toggleCol(Number(col), true);
    };
    dlg.onchange = (e) => {
      const t = e.target;
      if (t.dataset.col && st.kind === "spectrum") {
        if (t.value === "value") st.values = [Number(t.dataset.col)];
        render();
      } else if (t.dataset.col) {
        const c = Number(t.dataset.col), v = t.value;
        if (v === "value") { if (!st.values.includes(c)) st.values.push(c); if (st.time === c) st.time = 0; }
        else if (v.startsWith("time:")) {
          st.time = c; st.timeUnit = Number(v.slice(5));
          st.values = st.values.filter((x) => x !== c);
          if (!st.values.length) st.values = [Array.from({ length: s.nCols }, (_, i) => i + 1).find((x) => x !== c) ?? 1];
        } else {
          if (st.time === c) st.time = 0;
          if (st.values.includes(c) && st.values.length > 1) st.values = st.values.filter((x) => x !== c);
        }
        st.values.sort((a, b) => a - b);
        render();
      } else if (t.id === "imp-units") { st.scaling = Number(t.value); st.factor = ""; render(); }
      else if (t.id === "imp-factor") { st.factor = t.value; render(); }
      else if (t.id === "imp-remember") st.remember = t.checked;
      else if (t.id === "imp-density") { st.density = t.value; render(); }
      else if (t.id === "imp-keep-zeros") { st.keepZeros = t.checked; render(); }
    };
    dlg.oninput = (e) => {
      if (e.target.id === "imp-against") { st.against = e.target.value; return; }
      if (e.target.dataset.name) { st.labels[Number(e.target.dataset.name)] = e.target.value; return; }
      if (e.target.id === "imp-find") {
        const q = e.target.value.trim().toLowerCase();
        for (const r of dlg.querySelectorAll("tr[data-find]")) r.hidden = !r.dataset.find.includes(q);
        return;
      }
      if (e.target.id === "imp-carrier") {   // the field keeps its focus: only the foot changes
        st.carrierIn = e.target.value;
        const f = s.columns[0] ?? [], err = s.bad ? `Line ${s.bad} is not numeric. The core will refuse the file.` : tableError();
        dlg.querySelector("[data-act=load]").disabled = !!err;
        dlg.querySelector(".imp-foot .summary").innerHTML = err
          ? `<span class="err">${h(err)}</span>`
          : h(`${thousands(f.length)} offsets from ${num(f[0], 4)} Hz to ${num(f[f.length - 1], 4)} Hz`);
        return;
      }
      if (e.target.id === "imp-tau0") {
        st.tau0In = e.target.value;
        const { tau0 } = derived();
        dlg.querySelector("[data-act=load]").disabled = !(tau0 > 0);
        if (tau0 > 0) dlg.querySelector(".imp-foot .err")?.remove();
      }
    };
    dlg.oncancel = (e) => { e.preventDefault(); finish(null); };

    render();
    dlg.showModal();
  });
}
