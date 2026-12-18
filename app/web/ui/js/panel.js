// The side panel: clocks (when there are several), then what the page uses:
// its own settings, or the estimators, options and the Run button. One clock: color = estimator. Several: color = clock and
// line style = estimator.
import { state, update, markStale, multi, isReference, referenceColFor } from "./state.js";
import { byId, GRIDS, CONFIDENCES, BIASES, NOISES, gridName } from "./estimators.js";
import { seriesColor, strokeSvg } from "./plot.js";
import { escapeHtml as h, thousands } from "./format.js";
import { openPicker } from "./picker.js";

let handlers = { run() {}, cancel() {}, addClock() {}, selectClock() {}, setReference() {}, removeClock() {} };
export function initPanel(h) {
  handlers = { ...handlers, ...h };
  const side = document.getElementById("side");
  side.addEventListener("click", onClick);
  side.addEventListener("change", onChange);
}

const confLabel = (c) => (CONFIDENCES.find(([v]) => v === c) ?? [c, `${c * 100} %`])[1];

function clockRows() {
  return state.clocks.map((c) => {
    const n = c.record?.n;
    const ref = isReference(c);
    const against = !ref && state.reference !== null && referenceColFor(c) ? "vs reference" : "";
    const sub = ref ? "reference" : [c.source.type === "file" ? c.source.name : "synthetic", n ? `${thousands(n)} pts` : c.error ? "error" : "…", against].filter(Boolean).join(" · ");
    return `<div class="row clock-row ${c.id === state.activeClock ? "active" : ""} ${c.visible ? "" : "hidden-clock"}" data-clock="${c.id}">
      <button class="row-main" type="button" aria-current="${c.id === state.activeClock}"><span class="clock-dot" style="background:${seriesColor(c.slot)}"></span>
        <span class="clock-text"><b>${h(c.name)}</b><span>${h(sub)}</span></span></button>
      <span class="row-btns">${ref ? `<span class="ref-tag" title="Reference clock">ref</span>` : `<button class="eye" type="button" data-eye="${c.id}" aria-label="${c.visible ? "Hide" : "Show"} ${h(c.name)}" title="${c.visible ? "Hide" : "Show"} ${h(c.name)} on the plots" aria-pressed="${c.visible}">${c.visible ? "◉" : "○"}</button>`}
        <button class="row-x" type="button" data-remove-clock="${c.id}" aria-label="Remove ${h(c.name)}" title="Remove ${h(c.name)}${c.source.type === "synth" && c.source.clocks > 1 ? " (the other simulated clocks are simulated again)" : ""}">×</button></span>
    </div>`;
  }).join("");
}

// "As measured" or any clock that shares its original reference and time
// stamps with others: today, clocks read from the same file.
function referenceSelect() {
  const against = [...new Set(state.clocks.map((c) => c.against).filter(Boolean))];
  const groupSize = (g) => state.clocks.filter((c) => c.group !== null && c.group === g).length;
  const opts = state.clocks.map((c) => {
    const ok = c.source.type === "file" && groupSize(c.group) > 1;
    return `<option value="${c.id}" ${c.id === state.reference ? "selected" : ""} ${ok ? "" : "disabled"}>${h(c.name)}${ok ? "" : " (no shared reference)"}</option>`;
  }).join("");
  const r = state.clocks.find((c) => c.id === state.reference);
  const others = r ? state.clocks.filter((c) => c !== r && c.group !== r.group).length : 0;
  return `<div class="ref-block">
    <label class="opt" title="Only clocks measured together, in one file, share a reference and time stamps"><span>Reference</span>
      <select class="wide" data-ref-select><option value="">As measured${against.length === 1 ? ` (vs ${h(against[0])})` : ""}</option>${opts}</select></label>
    ${others ? `<div class="muted small">${others} clock${others > 1 ? "s" : ""} from other files stay as measured.</div>` : ""}
  </div>`;
}

function estimatorRows(several) {
  return state.devs.map((id, i) => {
    const e = byId[id];
    const mark = several ? strokeSvg(i, "var(--ink)", 26) : `<span class="swatch" style="background:${seriesColor(i)}"></span>`;
    return `<div class="row"><span class="row-main">${mark}<span class="row-name">${e.label}</span>${several ? "" : `<span class="row-family">${e.family}</span>`}</span>
      <button class="row-x" type="button" data-remove="${id}" aria-label="Remove ${e.label}" title="Remove ${e.label}">×</button></div>`;
  }).join("");
}

function options() {
  return `<div class="opts">
    <label class="opt"><span>τ grid</span><select class="wide" data-opt="grid">${GRIDS.map(([v, l]) => `<option value="${v}" ${v === state.grid ? "selected" : ""}>${l}</option>`).join("")}</select></label>
    <div class="opt"><label class="check"><input type="checkbox" data-opt="ci" ${state.ci ? "checked" : ""}>Confidence intervals</label>
      <select class="narrow" data-opt="confidence" aria-label="Confidence level" ${state.ci ? "" : "disabled"}>${CONFIDENCES.map(([v, l]) => `<option value="${v}" ${v === state.confidence ? "selected" : ""}>${l}</option>`).join("")}</select></div>
    <div class="opt" title="Leave out averaging times outside these limits (seconds); empty = no limit"><span>τ range (s)</span>
      <span class="tau-range"><input type="number" min="0" step="any" placeholder="min" data-opt="tauMin" value="${state.tauMin ?? ""}" aria-label="Smallest τ in seconds">
      <span class="muted">–</span><input type="number" min="0" step="any" placeholder="max" data-opt="tauMax" value="${state.tauMax ?? ""}" aria-label="Largest τ in seconds"></span></div>
    <label class="opt" title="Bias correction of TOTDEV, MTOTDEV, HTOTDEV, MHTOTDEV, TTOTDEV and Thêo1 for the identified noise type: exact, the published tables only, what Stable32 applies to each, or none"><span>Bias correction</span><select class="wide" data-opt="bias">${BIASES.map(([v, l]) => `<option value="${v}" ${v === state.bias ? "selected" : ""}>${l}</option>`).join("")}</select></label>
    <label class="opt" title="Noise type that sets the intervals and the bias factors: identified at each τ, the strongest term of the power-law model fitted to MHDEV, or one type you state for every τ"><span>Noise type</span><select class="wide" data-opt="noise">${NOISES.map(([v, l]) => `<option value="${v}" ${v === state.noise ? "selected" : ""}>${l}</option>`).join("")}</select></label>
    <label class="opt" title="Default delimiter for copied and exported result tables"><span>Table delimiter</span><select class="wide" data-opt="delim"><option value="tsv" ${state.delim === "tsv" ? "selected" : ""}>TSV (tab)</option><option value="csv" ${state.delim === "csv" ? "selected" : ""}>CSV (comma)</option></select></label>
  </div>`;
}

// What the page uses: its own settings (`controls`, on the pages that own the
// panel), the estimators and options (`analysis`) and Run (`run`). The clocks
// show whenever there are several. Returns false when nothing is left to show.
export function renderPanel({ controls = null, analysis = false, run: runs = false } = {}) {
  const side = document.getElementById("side");
  const several = multi();
  const nDev = state.devs.length;
  const run = state.run;
  // The panel is drawn again on every change: the field being edited keeps the focus.
  const active = side.contains(document.activeElement) ? document.activeElement : null;
  const focusSel = active?.dataset?.opt ? `[data-opt="${CSS.escape(active.dataset.opt)}"]`
    : active?.dataset?.ctl ? `[data-ctl="${CSS.escape(active.dataset.ctl)}"]${active.dataset.v !== undefined ? `[data-v="${CSS.escape(active.dataset.v)}"]` : ""}`
    : null;
  const selStart = active && "selectionStart" in active ? active.selectionStart : null;
  const selEnd = active && "selectionEnd" in active ? active.selectionEnd : null;
  const stale = run.stale && state.clocks.some((c) => c.record);
  const running = run.state === "running";
  if (!several && !controls && !analysis) { side.innerHTML = ""; return false; }
  const runLabel = running ? "Cancel"
    : run.stale === "record" && state.clocks.some((c) => c.result) ? "New record, run analysis" : "Run analysis";

  const scroll = side.querySelector(".side-scroll");
  const top = scroll ? scroll.scrollTop : 0;
  side.innerHTML = `
    <div class="side-scroll">
      ${several ? `
      <section><div class="side-head"><h2>Clocks</h2><span class="note">color = clock</span></div></section>
      <div class="rows">${clockRows()}</div>
      ${referenceSelect()}
      <button class="btn-dashed" type="button" data-act="add-clock">+ Add clock</button>
      ${controls || analysis ? `<div class="rule"></div>` : ""}` : ""}
      ${controls ? `<div class="page-ctl">${controls}</div>` : !analysis ? "" : `
      <div class="side-head"><h2>Estimators</h2><span class="note">${several ? "line style = estimator" : `${nDev} selected`}</span></div>
      <div class="rows">${estimatorRows(several)}</div>
      <button class="btn-dashed" type="button" data-act="pick">+ Add estimator</button>
      <div class="rule"></div>
      ${several ? `
        <button class="opts-toggle" type="button" data-act="opts" aria-expanded="${state.optionsOpen}"><h2>Options</h2>
          <span class="note">${gridName(state.grid).toLowerCase()} τ · ${state.ci ? `${confLabel(state.confidence)} CI` : "no CI"} ${state.optionsOpen ? "▾" : "▸"}</span></button>
        ${state.optionsOpen ? options() : ""}`
      : `<h2>Options</h2>${options()}`}`}
    </div>
    ${runs ? `<div class="side-foot">
      <button class="run-btn ${running ? "cancel" : ""}" type="button" data-act="run" ${running || (state.clocks.length && nDev) ? "" : "disabled"}
        title="${running ? "Stop the analysis (F5 or Esc)" : "Run the analysis (F5)"}">
        ${stale && !running ? `<span class="stale-dot" aria-hidden="true"></span>` : ""}${runLabel}<kbd>${running ? "Esc" : "F5"}</kbd></button>
      <div class="run-note">${h(run.note || "")}</div>
    </div>` : ""}`;
  const ns = side.querySelector(".side-scroll");
  if (ns) ns.scrollTop = top;
  const restore = focusSel ? side.querySelector(focusSel) : null;
  if (restore) {
    restore.focus();
    if (selStart !== null && "setSelectionRange" in restore) {
      try { restore.setSelectionRange(selStart, selEnd ?? selStart); } catch { /* type omits selection */ }
    }
  }
  return true;
}

// The τ grid and confidence level belong to every page that uses them: the
// pages without the options show them among their own settings.
const choice = (ctl, list, value, label, cls, title) => `<label class="${cls}" title="${title}"><span>${label}</span><select data-ctl="${ctl}">${list.map(([v, l]) =>
  `<option value="${v}" ${v === value ? "selected" : ""}>${l}</option>`).join("")}</select></label>`;
export const gridField = (cls = "tool-field") => choice("grid", GRIDS, state.grid, "τ grid", cls, "The τ grid, shared with the Stability page");
export const confidenceField = (cls = "tool-field") => choice("ci-level", CONFIDENCES, state.confidence, "Confidence", cls, "The confidence level, shared with the Stability page");
export function onSharedControl(t) {
  if (t.dataset.ctl === "grid") update((s) => { s.grid = t.value; markStale(s, "inputs"); });
  if (t.dataset.ctl === "ci-level") update((s) => { s.confidence = Number(t.value); markStale(s, "inputs"); });
}

function onClick(e) {
  const t = e.target;
  const eye = t.closest("[data-eye]");
  if (eye) {
    const id = Number(eye.dataset.eye);
    update((s) => { const c = s.clocks.find((k) => k.id === id); c.visible = !c.visible; });
    return;
  }
  const rc = t.closest("[data-remove-clock]");
  if (rc) { handlers.removeClock(Number(rc.dataset.removeClock)); return; }
  const rm = t.closest("[data-remove]");
  if (rm) {
    update((s) => { s.devs = s.devs.filter((d) => d !== rm.dataset.remove); markStale(s, "inputs"); });
    return;
  }
  const row = t.closest("[data-clock]");
  if (row) { handlers.selectClock(Number(row.dataset.clock)); return; }
  const act = t.closest("[data-act]")?.dataset.act;
  if (act === "pick") openPicker();
  else if (act === "run") (state.run.state === "running" ? handlers.cancel : handlers.run)();
  else if (act === "add-clock") handlers.addClock();
  else if (act === "opts") update((s) => { s.optionsOpen = !s.optionsOpen; });
}

function onChange(e) {
  if ("refSelect" in e.target.dataset) { handlers.setReference(e.target.value ? Number(e.target.value) : null); return; }
  const opt = e.target.dataset.opt;
  if (!opt) return;
  const v = e.target.type === "checkbox" ? e.target.checked : e.target.value;
  const apply = () => update((s) => {
    if (opt === "grid") { s.grid = v; markStale(s, "inputs"); }
    if (opt === "confidence") { s.confidence = Number(v); markStale(s, "inputs"); }
    if (opt === "ci") { s.ci = v; markStale(s, "inputs"); }
    if (opt === "bias" || opt === "noise") { s[opt] = v; markStale(s, "inputs"); }
    if (opt === "tauMin" || opt === "tauMax") { s[opt] = Number(v) > 0 ? Number(v) : null; markStale(s, "inputs"); }
    if (opt === "delim") { s.delim = v === "csv" ? "csv" : "tsv"; try { localStorage.setItem("sigmatau-delimiter", s.delim); } catch {} }
  });
  // A typed value changes as the field is left: redraw once the focus has moved on.
  if (e.target.type === "number") setTimeout(apply);
  else apply();
}
