// Spearhead Analyze: Overview and Data Explorer for one completed recording of this visitor.
//
// The server (analyze_view.py, recording_analysis.py) owns every number: metrics, plot reductions,
// exact cursor values, interval statistics and CSV. This component only asks for what is on
// screen and draws it. Requests are bounded (one per interaction, debounced) and stale replies are
// dropped by id; there is no per-frame network traffic and nothing is drawn while hidden.
// Times are seconds on the analysis clock (simulation time minus t0, see the time origin note).

const COLORS = ["#68e0d1", "#ffbc78", "#97aaff", "#ef92be", "#92db91", "#f1e490"];
const GROUPS = ["Flight", "Attitude", "Rates", "Propulsion"];
// Presets from the approved prototype. A preset is offered only when every signal exists in this
// recording: absent RATE data or another sensor instance is never substituted.
const PRESETS = {
  "Attitude tracking": [["ATT.DesRoll", "ATT.Roll", "FDM.Roll"], ["ATT.DesPitch", "ATT.Pitch", "FDM.Pitch"]],
  "Rate tracking": [["RATE.RDes", "RATE.R", "FDM.Roll rate"], ["RATE.PDes", "RATE.P", "FDM.Pitch rate"], ["RATE.YDes", "RATE.Y", "FDM.Yaw rate"]],
  "Transition": [["FDM.TAS", "FDM.Groundspeed"], ["FDM.Altitude"], ["RCOU.C3", "RCOU.C5", "RCOU.C6", "RCOU.C7", "RCOU.C8"]],
  "Lift balance": [["RCOU.C5", "RCOU.C6", "RCOU.C7", "RCOU.C8"], ["FDM.Roll", "FDM.Pitch"]],
  "Vibration": [["VIBE[0].VibeX", "VIBE[0].VibeY", "VIBE[0].VibeZ"], ["VIBE[1].VibeX", "VIBE[1].VibeY", "VIBE[1].VibeZ"]],
  "Estimator": [["ATT.Roll", "XKF1[0].Roll", "FDM.Roll"], ["ATT.Pitch", "XKF1[0].Pitch", "FDM.Pitch"]],
  "Pusher": [["FDM.Pusher current"], ["FDM.Pusher thrust"], ["RCOU.C3"]],
  "Aerodynamics": [["FDM.Angle of attack", "FDM.Sideslip"], ["FDM.TAS"]],
};
// Defaults only; the server publishes its own limits with the catalog (max_signals, max_per_plot).
const MAX_PER_PLOT = 6;
const MAX_SIGNALS = 24;

function sourceStatus(outcome) {
  return outcome.passed && outcome.integrity?.state === "timing_compromised" ? "qualified" : outcome.status || "";
}
function el(tag, cls, text) {
  const e = document.createElement(tag);
  if (cls) e.className = cls;
  if (text !== undefined) e.textContent = text;
  return e;
}
function button(text, cls, title) {
  const b = el("button", cls, text);
  b.type = "button";
  if (title) { b.title = title; b.setAttribute("aria-label", title); }
  return b;
}
const finite = (v) => typeof v === "number" && Number.isFinite(v);
function fmt(v, digits = 3) {
  if (!finite(v)) return "—";
  const a = Math.abs(v);
  if (a >= 1e5 || (a > 0 && a < 1e-3)) return v.toExponential(2);
  return String(+v.toFixed(digits));
}
function clamp(v, lo, hi) { return Math.min(hi, Math.max(lo, v)); }
function niceTicks(lo, hi, n) {
  const span = hi - lo || 1, raw = span / n, mag = 10 ** Math.floor(Math.log10(raw));
  const step = [1, 2, 2.5, 5, 10].map((m) => m * mag).find((s) => s >= raw) || raw;
  const out = [];
  for (let v = Math.ceil(lo / step) * step; v <= hi + step * 1e-6; v += step) out.push(+v.toFixed(10));
  return out;
}

// Pure helpers exported for tests.
function rangeOf(series, left, right) {
  let lo = Infinity, hi = -Infinity;
  for (const s of series) {
    if (!s || !s.t) continue;
    for (let i = 0; i < s.t.length; i++) {
      const t = s.t[i], y = s.y[i];
      if (t === null || y === null || t < left || t > right) continue;
      if (y < lo) lo = y;
      if (y > hi) hi = y;
    }
  }
  return lo === Infinity ? null : [lo, hi];
}
function canOverlay(a, b) {
  // One plot holds one unit on one time base: the FDM clock (FDM and verified logs) or a single
  // log's own unverified clock. Fields whose unit metadata is incomplete overlay with nothing, and
  // ArduPilot's unconfirmed ('?') multipliers only with each other.
  return !!a && !!b && a.unit === b.unit && a.time_base === b.time_base && !!a.overlay && a.overlay === b.overlay;
}
function placeSignal(panes, sel, signal, catalog, maxPerPlot = MAX_PER_PLOT) {
  const info = catalog[signal];
  const pane = panes[sel] || [];
  if (!pane.length) { panes[sel] = [signal]; return sel; }
  if (pane.length >= maxPerPlot || !canOverlay(catalog[pane[0]], info)) { panes.push([signal]); return panes.length - 1; }
  pane.push(signal);
  return sel;
}
function presetPanes(preset, catalog, maxPerPlot = MAX_PER_PLOT) {
  // A preset plot whose signals cannot share a unit and time base is split, never overlaid.
  const panes = [];
  for (const p of preset) {
    let current = [];
    for (const sig of p) {
      if (current.length && (current.length >= maxPerPlot || !canOverlay(catalog[current[0]], catalog[sig]))) { panes.push(current); current = []; }
      current.push(sig);
    }
    panes.push(current);
  }
  return panes;
}
function linkedToFdm(signals, catalog) {
  // View A in Fly maps A to FDM time; every plotted signal must be on the FDM clock for that.
  return signals.every((n) => (catalog[n] || {}).time_base === "fdm");
}
// What the page says while an index is prepared: the server's measured job state, never an
// estimate. A percentage appears only when the worker reports bytes done of a known total.
const PHASES = { start: "Preparing flight analysis", truth: "Reading flight recording", telemetry: "Preparing flight plots",
                 dataflash: "Indexing DataFlash signals" };
function preparingText(status) {
  const st = status || {};
  if (st.state === "queued") {
    return st.ahead > 0 ? `Waiting for ${st.ahead === 1 ? "another recording" : `${st.ahead} other recordings`} to finish processing…`
                        : "Preparing flight analysis…";
  }
  if (st.state === "running") {
    const pct = finite(st.done) && finite(st.total) && st.total > 0 ? `  ·  ${Math.min(99, Math.floor(100 * st.done / st.total))}%` : "";
    return `${PHASES[st.phase] || PHASES.start}${pct}…`;
  }
  return "Preparing flight analysis…";
}
// The log's integrity note: an incomplete final record is always reported, with its size. The
// likely cause is mentioned, qualified, only when the evidence fits it (a file of whole 4 KiB blocks).
function logNote(l) {
  let text = `${l.file}: ${l.records} records`;
  if (l.truncated) {
    const t = l.tail || {};
    text += finite(t.bytes) ? `, last record incomplete (${t.type ? t.type + " " : ""}${t.bytes}${finite(t.length) ? ` of ${t.length}` : ""} bytes, not used)` : ", last record truncated";
    if (finite(l.bytes) && l.bytes % 4096 === 0) text += ". The file ends on a 4 KiB boundary, consistent with SITL stopping before ArduPilot wrote its last partial 4 KiB block";
  }
  if (l.skipped_bytes) text += `, ${l.skipped_bytes} corrupt bytes skipped`;
  return text;
}
function clockNote(a) {
  if (a.status === "verified") {
    return `clock verified against FDM truth (lag ${fmt(1000 * a.applied_lag_s, 1)} ms applied, identified by SIM ${Object.entries(a.channels || {}).filter(([, c]) => c.informative).map(([k]) => k).join(", ")}; attitude ${fmt(a.attitude_rms_deg, 4)}° RMS)`;
  }
  const after = "Its signals stay on the log's own clock (TimeUS − t0, no lag applied), are not overlaid with FDM or other logs, and View A in Fly is off while they are plotted";
  if (a.reason_kind === "insufficient_motion") {
    return `clock kept separate: this flight has too little attitude and position change to measure the lag between the log and FDM time, as expected for steady flight such as a straight-and-level hold. ${after}`;
  }
  return `clock NOT verified: ${a.reason || "unverified"}. ${after}`;
}
function availablePresets(catalog) {
  return Object.entries(PRESETS).filter(([, panes]) => panes.flat().every((s) => catalog[s])).map(([name]) => name);
}

export default {
  template: `<section class="fa-root" aria-label="Flight analysis"></section>`,
  props: ["config"],
  mounted() {
    this.ids = {};
    this.seq = 0;
    this.s = { run: null, panel: "overview", group: "Flight", cursor: 0, overview: null, groupData: null, exact: null,
               catalog: null, flat: {}, panes: [[]], sel: 0, L: 0, R: 60, A: 0, B: 10, anchor: 0, plots: {}, stats: null,
               preset: "", find: "" };
    this.build();
    this.setPanel("overview");
    this.applyConfig();
    this.resizer = new ResizeObserver(() => this.redraw());
    this.resizer.observe(this.$el);
  },
  unmounted() {
    this.resizer?.disconnect();
    clearTimeout(this.timers?.exact); clearTimeout(this.timers?.plot); clearTimeout(this.timers?.stats);
  },
  watch: { config() { this.applyConfig(); } },
  methods: {
    // ------------------------------------------------------------------ requests
    ask(kind, args = {}) {
      const id = ++this.seq;
      this.ids[kind] = id;
      this.$emit("request", { id, kind, run: this.s.run, ...args });
      return id;
    },
    later(name, fn, ms) {
      this.timers = this.timers || {};
      clearTimeout(this.timers[name]);
      this.timers[name] = setTimeout(fn, ms);
    },
    receive(id, kind, payload) {
      if (this.ids[kind] !== undefined && id < this.ids[kind]) return;     // a newer request is pending
      if (payload && payload.error) { this.showError(kind, payload.error); return; }
      if (kind === "overview") this.onOverview(payload);
      else if (kind === "group") { this.s.groupData = payload; this.drawOverview(); this.requestExact(); }
      else if (kind === "exact") { this.s.exact = payload; this.drawOverview(); }
      else if (kind === "catalog") this.onCatalog(payload);
      else if (kind === "plot") { this.s.plots = payload.series; this.drawExplorer(); }
      else if (kind === "stats") { this.s.stats = payload; this.renderStats(); this.drawExplorer(); }
      else if (kind === "csv") this.download(payload);
      else if (kind === "fly") this.status(payload.message || "");
    },
    showError(kind, text) {
      if (kind === "catalog") { this.s.catalogAsked = false; this.s.catalogPreparing = false; }  // reopening retries
      if (kind === "overview") this.s.preparing = false;
      if (kind === "overview" || kind === "group") { this.ov.message.hidden = false; this.ov.message.textContent = text; }
      if (kind === "catalog" || kind === "plot" || kind === "stats") { this.ex.message.hidden = false; this.ex.message.textContent = text; }
      this.status(text);
    },
    status(text) { this.live.textContent = text; },
    warn(text) { if (!this.ex) return; this.ex.warning.hidden = !text; this.ex.warning.textContent = text; if (text) this.status(text); },
    download(payload) {
      if (!payload.url) return;
      const a = el("a");
      a.href = payload.url;
      a.download = payload.filename || "spearhead.csv";
      document.body.appendChild(a);
      a.click();
      a.remove();
      this.status(`Export started: ${payload.filename}`);
    },

    // ------------------------------------------------------------------ layout
    build() {
      const root = this.$el;
      root.replaceChildren();
      this.live = el("div", "fa-sr"); this.live.setAttribute("aria-live", "polite"); root.appendChild(this.live);
      const head = el("div", "fa-head");
      head.appendChild(el("h1", "fa-title", "Flight analysis"));
      this.runSelect = el("select", "fa-select"); this.runSelect.setAttribute("aria-label", "Recording");
      this.runSelect.onchange = () => this.selectRun(this.runSelect.value);
      head.appendChild(this.runSelect);
      this.meta = el("span", "fa-meta"); head.appendChild(this.meta);
      this.csv = button("↓  Export CSV", "fa-button fa-push", "Export CSV"); this.csv.onclick = () => this.exportCsv();
      head.appendChild(this.csv);
      root.appendChild(head);
      const tabs = el("div", "fa-tabs"); tabs.setAttribute("role", "tablist");
      this.tabOv = button("Overview", "fa-tab"); this.tabEx = button("Data Explorer", "fa-tab");
      for (const [b, name] of [[this.tabOv, "overview"], [this.tabEx, "explorer"]]) {
        b.setAttribute("role", "tab"); b.onclick = () => this.setPanel(name);
      }
      this.source = el("span", "fa-source");
      tabs.append(this.tabOv, this.tabEx, this.source);
      root.appendChild(tabs);
      this.empty = el("div", "fa-empty"); root.appendChild(this.empty);
      root.appendChild(this.buildOverview());
      root.appendChild(this.buildExplorer());
      this.tools = el("div", "fa-tools"); root.appendChild(this.tools);
    },
    buildOverview() {
      const ov = this.ov = {};
      const box = ov.box = el("div", "fa-overview");
      ov.message = el("div", "fa-message"); ov.message.hidden = true; box.appendChild(ov.message);
      ov.metrics = el("div", "fa-metrics"); box.appendChild(ov.metrics);
      const deck = el("div", "fa-deck");
      const panel = el("div", "fa-panel fa-history");
      const row = el("div", "fa-row");
      row.appendChild(el("h2", "", "Time history"));
      ov.groups = el("div", "fa-row fa-group fa-push");
      ov.groups.setAttribute("role", "group"); ov.groups.setAttribute("aria-label", "Signal group");
      for (const name of GROUPS) {
        const b = button(name, "fa-button"); b.onclick = () => { this.s.group = name; this.requestGroup(); this.markGroups(); };
        ov.groups.appendChild(b);
      }
      row.appendChild(ov.groups);
      panel.appendChild(row);
      ov.canvas = el("canvas", "fa-chart"); ov.canvas.tabIndex = 0;
      ov.canvas.setAttribute("role", "slider");
      ov.canvas.setAttribute("aria-label", "Time history cursor; arrow keys step one sample, Shift+arrow one second");
      this.listenOverviewCanvas(ov.canvas);
      panel.appendChild(ov.canvas);
      ov.modes = el("div", "fa-modes"); ov.modes.setAttribute("aria-hidden", "true"); panel.appendChild(ov.modes);
      const foot = el("div", "fa-foot");
      ov.time = el("strong", "fa-time", "—");
      ov.slider = el("input"); ov.slider.type = "range"; ov.slider.setAttribute("aria-label", "Cursor time");
      ov.slider.oninput = () => this.setCursor(+ov.slider.value);
      ov.fly = button("View in Fly →", "fa-button fa-primary"); ov.fly.onclick = () => this.viewInFly(this.s.cursor);
      foot.append(ov.time, ov.slider, ov.fly);
      panel.appendChild(foot);
      ov.flyNote = el("p", "fa-note"); panel.appendChild(ov.flyNote);
      deck.appendChild(panel);
      const rail = el("div", "fa-rail");
      ov.checks = el("div", "fa-panel"); ov.modeList = el("div", "fa-panel"); ov.flags = el("div", "fa-panel");
      rail.append(ov.checks, ov.modeList, ov.flags);
      deck.appendChild(rail);
      box.appendChild(deck);
      ov.origin = el("p", "fa-note fa-origin"); box.appendChild(ov.origin);
      return box;
    },
    buildExplorer() {
      const ex = this.ex = {};
      const box = ex.box = el("div", "fa-explorer");
      ex.message = el("div", "fa-message"); ex.message.hidden = true; box.appendChild(ex.message);
      const grid = el("div", "fa-xgrid");
      const lib = el("div", "fa-lib");
      const libHead = el("div", "fa-row");
      libHead.appendChild(el("h2", "", "Signals"));
      ex.count = el("small", "fa-push"); libHead.appendChild(ex.count);
      lib.appendChild(libHead);
      ex.find = el("input", "fa-find"); ex.find.type = "search"; ex.find.placeholder = "Search fields, e.g. RATE";
      ex.find.setAttribute("aria-label", "Search signals"); ex.find.oninput = () => { this.s.find = ex.find.value; this.renderTree(); };
      lib.appendChild(ex.find);
      ex.tree = el("div", "fa-tree");
      ex.tree.onchange = (e) => this.toggleSignal(e.target.value, e.target.checked);
      lib.appendChild(ex.tree);
      grid.appendChild(lib);
      const work = el("div", "fa-work");
      const tools = el("div", "fa-row fa-xtools");
      ex.preset = el("select", "fa-select"); ex.preset.setAttribute("aria-label", "Preset");
      ex.preset.onchange = () => this.applyPreset(ex.preset.value);
      const add = button("+ Plot", "fa-button", "Add an empty plot"); add.onclick = () => { this.s.panes.push([]); this.s.sel = this.s.panes.length - 1; this.s.preset = ""; this.renderPlots(); };
      const fit = button("Fit A–B", "fa-button", "Zoom to the A–B interval"); fit.onclick = () => this.zoom(Math.min(this.s.A, this.s.B), Math.max(this.s.A, this.s.B));
      const full = button("Full range", "fa-button", "Reset the time range"); full.onclick = () => this.zoom(this.window()[0], this.window()[1]);
      const left = button("◀", "fa-button", "Pan earlier"); left.onclick = () => this.pan(-.25);
      const right = button("▶", "fa-button", "Pan later"); right.onclick = () => this.pan(.25);
      ex.fly = button("View A in Fly →", "fa-button fa-fly fa-push"); ex.fly.onclick = () => this.viewInFly(this.s.A, true);
      tools.append(ex.preset, add, fit, full, left, right, ex.fly);
      work.appendChild(tools);
      ex.warning = el("p", "fa-warn"); ex.warning.setAttribute("role", "status"); ex.warning.hidden = true; work.appendChild(ex.warning);
      ex.align = el("p", "fa-note fa-align"); work.appendChild(ex.align);
      ex.plots = el("div", "fa-plots"); work.appendChild(ex.plots);
      const cursor = el("div", "fa-row fa-cursor");
      ex.a = button("A", "fa-button", "Place A with the next click"); ex.b = button("B", "fa-button", "Place B with the next click");
      ex.a.onclick = () => { this.s.anchor = 0; this.renderCursor(); };
      ex.b.onclick = () => { this.s.anchor = 1; this.renderCursor(); };
      ex.delta = el("span", "fa-mono");
      cursor.append(ex.a, ex.b, ex.delta, el("small", "fa-push fa-hint", "Click to place · Shift + click for B · Drag to zoom · ← → pan when a plot has focus"));
      work.appendChild(cursor);
      const table = el("div", "fa-stats");
      ex.table = el("table");
      table.appendChild(ex.table);
      work.appendChild(table);
      ex.info = el("p", "fa-note"); work.appendChild(ex.info);
      grid.appendChild(work);
      box.appendChild(grid);
      return box;
    },

    // ------------------------------------------------------------------ config and runs
    applyConfig() {
      const c = this.config || {};
      const runs = c.runs || [];
      const options = runs.map((r) => { const o = el("option", "", r.label); o.value = r.id; return o; });
      this.runSelect.replaceChildren(...options);
      this.runSelect.disabled = this.csv.disabled = !runs.length;
      this.empty.hidden = !!runs.length;
      this.empty.textContent = c.empty || "No completed recordings yet. Fly a plan, then analyze it here.";
      this.ov.box.hidden = this.ex.box.hidden = !runs.length;
      this.tools.replaceChildren();
      if (c.tools && c.tools.length) {
        this.tools.appendChild(el("span", "fa-tools-title", "LOCAL TOOLS"));
        this.tools.appendChild(el("small", "", "Model-only results, not SITL recordings"));
        for (const t of c.tools) { const a = el("a", "", t.label + " ↗"); a.href = t.href; this.tools.appendChild(a); }
      }
      const wanted = c.run && runs.some((r) => r.id === c.run) ? c.run : (runs.some((r) => r.id === this.s.run) ? this.s.run : runs[0]?.id);
      if (wanted) this.runSelect.value = wanted;
      if (wanted && wanted !== this.s.run) this.selectRun(wanted, c.cursor);
      else if (wanted && finite(c.cursor) && c.cursorStamp !== this.cursorStamp) { this.setCursor(c.cursor); }
      this.cursorStamp = c.cursorStamp;
      this.updateFly();
      if (c.panel && c.panelStamp !== this.panelStamp) { this.panelStamp = c.panelStamp; this.setPanel(c.panel); }
    },
    selectRun(run, cursor) {
      this.s = { ...this.s, run, overview: null, groupData: null, exact: null, catalog: null, flat: {}, plots: {}, stats: null,
                 panes: [[]], sel: 0, cursor: finite(cursor) ? cursor : 0, preparing: false, catalogPreparing: false,
                 catalogAsked: this.s.panel === "explorer" };
      this.ov.message.hidden = this.ex.message.hidden = true;
      this.clearOverview(); this.meta.textContent = "Reading recording…"; this.source.textContent = "";
      this.status("Reading recording");
      this.ask("overview");
      if (this.s.panel === "explorer") this.ask("catalog");
    },
    clearOverview() {
      // Nothing of the previously selected recording stays on screen next to the new one's outcome.
      const ov = this.ov;
      ov.metrics.replaceChildren(); ov.modes.replaceChildren(); ov.checks.replaceChildren(); ov.modeList.replaceChildren();
      ov.flags.replaceChildren(); ov.origin.textContent = ""; ov.time.textContent = "—";
      ov.canvas.width = ov.canvas.width;                    // clears the drawing
      this.ex.plots.replaceChildren(); this.ex.table.replaceChildren(); this.ex.align.textContent = "";
    },
    setPanel(name) {
      this.s.panel = name;
      this.tabOv.classList.toggle("fa-on", name === "overview"); this.tabEx.classList.toggle("fa-on", name === "explorer");
      this.tabOv.setAttribute("aria-selected", String(name === "overview")); this.tabEx.setAttribute("aria-selected", String(name === "explorer"));
      this.ov.box.classList.toggle("fa-hidden", name !== "overview"); this.ex.box.classList.toggle("fa-hidden", name !== "explorer");
      this.csv.textContent = name === "explorer" ? "↓  Export A–B CSV" : "↓  Export CSV";
      // The DataFlash catalog is read only when the Explorer is opened.
      if (name === "explorer" && this.s.run && !this.s.catalog && !this.s.catalogAsked) {
        this.ex.message.hidden = false; this.ex.message.textContent = "Preparing flight analysis…";
        this.s.catalogAsked = true; this.ask("catalog");
      }
      this.$emit("panel", name);
      this.redraw();
    },
    updateFly() {
      const fly = (this.config || {}).fly || {};
      for (const b of [this.ov.fly, this.ex.fly]) { b.disabled = !fly.ok; b.title = fly.ok ? "Open this recording in Fly, frozen at this sample" : fly.reason || ""; }
      if (fly.ok && this.s.catalog && !linkedToFdm(this.signals(), this.s.flat)) {
        this.ex.fly.disabled = true;
        this.ex.fly.title = "A plotted log's clock is not verified against FDM time, so A cannot be linked to Fly; remove its signals";
      }
      this.ov.flyNote.textContent = fly.ok ? "" : fly.reason || "";
    },
    window() {
      const w = this.s.overview?.window;
      return w ? [w.start_s, w.end_s] : [0, 1];
    },

    // ------------------------------------------------------------------ overview
    onOverview(o) {
      if (o.preparing) { this.onPreparing(o); return; }
      if (this.s.preparing) this.status("Analysis ready");
      this.s.preparing = false;
      this.s.overview = o;
      const [w0, w1] = this.window();
      this.s.cursor = clamp(this.s.cursor, w0, w1);
      this.s.L = w0; this.s.R = w1; this.s.A = clamp(this.s.cursor, w0, w1); this.s.B = Math.min(w1, this.s.A + 10);
      const rec = o.recording || {};
      this.meta.textContent = `${rec.aircraft || "Aircraft not recorded"}  ·  SITL recording  /  ${fmt(w1 - w0, 1)} s  /  ${o.samples} samples`
        + (finite(o.sample_interval_s) ? `  ·  ${fmt(1 / o.sample_interval_s, 0)} Hz FDM` : "")
        + `  ·  ${rec.air || "air not recorded"}` + (rec.wind ? `  ·  ${rec.wind}` : "");
      const out = o.outcome || {};
      this.source.textContent = `FDM truth${o.dataflash_logs ? " + DataFlash" : " only"}  ·  ${out.label || "—"}`;
      this.source.dataset.status = sourceStatus(out);
      this.ov.slider.min = w0; this.ov.slider.max = w1; this.ov.slider.step = o.sample_interval_s || .01;
      this.renderMetrics(); this.renderChecks(); this.renderModes(); this.markGroups();
      this.ov.origin.textContent = `Time origin: t = 0 at ${fmt(o.t0_s, 3)} s simulation time (${o.time_origin}). `
        + `Analysis window ${fmt(w0, 2)}–${fmt(w1, 2)} s. Extrema use every valid native sample in the window.`
        + (o.gaps && o.gaps.length ? ` ${o.gaps.length} gap(s) in the FDM record are drawn as breaks.` : " No gaps in the FDM record.")
        + (o.bad_lines ? ` ${o.bad_lines} unreadable truth line(s) were skipped.` : "");
      this.status(`Recording ${this.s.run}: ${out.label || ""}`);
      this.requestGroup();
      if (this.s.panel === "explorer") this.drawExplorer();
    },
    onPreparing(o) {
      // The recorded outcome is shown at once; the rest of the Overview follows the index.
      const text = preparingText(o.status), first = !this.s.preparing;
      this.s.preparing = true;
      this.meta.textContent = text;
      if (o.summary) {
        const rec = o.summary.recording || {}, out = o.summary.outcome || {};
        this.source.textContent = `${rec.aircraft || "Aircraft not recorded"}  ·  ${out.label || "—"}`;
        this.source.dataset.status = sourceStatus(out);
        if (first) this.renderChecks(out);
      }
      if (first || o.status?.state !== "running") this.status(text);       // phase changes, not every percent
    },
    renderMetrics() {
      const m = this.s.overview.metrics || [];
      this.ov.metrics.replaceChildren(...m.map((x) => {
        const d = el("div", "fa-metric");
        d.appendChild(el("small", "", x.label));
        const strong = el("strong", "", x.value === null ? "unavailable" : fmt(x.value, 2));
        if (x.value !== null) strong.appendChild(el("small", "", " " + x.unit));
        d.appendChild(strong);
        const sub = el("small", "fa-sub", x.value === null ? "not recorded" : `at ${fmt(x.time_s, 2)} s · ${x.source}`);
        d.appendChild(sub);
        if (x.value !== null) { d.tabIndex = 0; d.title = "Jump to this sample"; d.onclick = () => this.setCursor(x.time_s); d.onkeydown = (e) => { if (e.key === "Enter") this.setCursor(x.time_s); }; }
        return d;
      }));
    },
    renderChecks(outcome) {
      const out = outcome || this.s.overview.outcome || {};
      const box = this.ov.checks;
      box.replaceChildren(el("h2", "", "Recorded outcome"));
      const timing = out.integrity || {}, compromised = timing.state === "timing_compromised";
      const badge = el("p", `fa-outcome fa-${compromised && out.passed ? "qualified" : out.status}`, out.label || "—"); box.appendChild(badge);
      if (timing.qualification) box.appendChild(el("p", "fa-warn", "! " + timing.qualification));
      const checks = Object.entries(out.checks || {});
      if (!checks.length) box.appendChild(el("p", "", "No individual check flags in this report."));
      for (const [k, v] of checks) box.appendChild(el("p", v ? "fa-ok" : "fa-bad", (v ? "✓ " : "✕ ") + k.replaceAll("_", " ")));
      if (out.acceptance) {
        const more = el("details", "fa-note"); more.append(el("summary", "", "Acceptance criterion"), el("p", "", out.acceptance));
        box.appendChild(more);
      }
      for (const e of out.errors || []) box.appendChild(el("p", "fa-bad", e));
      for (const w of out.warnings || []) box.appendChild(el("p", "fa-warn", "! " + w));
      if (timing.text && !compromised) box.appendChild(el("p", timing.state === "timing_warnings" ? "fa-warn" : "fa-note", timing.text));
      if ((out.timeline || []).length) {
        const more = el("details", "fa-note"); more.append(el("summary", "", "Event timeline"));
        for (const row of out.timeline) more.appendChild(el("p", "", `${fmt(row.time_s, 2)} s · ${row.event}`));
        box.appendChild(more);
      }
      box.appendChild(el("p", "fa-note", "The verdict is the runner's report; nothing here is recomputed."));
    },
    renderModes() {
      const o = this.s.overview, [w0, w1] = this.window();
      const modes = o.modes || [];
      const box = this.ov.modeList;
      box.replaceChildren(el("h2", "", "Flight modes"));
      const inWindow = modes.filter((m, i) => m.time_s <= w1 && (modes[i + 1]?.time_s ?? Infinity) > w0);
      inWindow.forEach((m, k) => {
        const start = Math.max(m.time_s, w0);
        const b = button("", "fa-event");
        b.append(Object.assign(el("i"), { style: `background:${COLORS[k % 3]}` }), document.createTextNode(m.name), el("span", "", `${fmt(start, 2)} s`));
        b.title = "Jump to the first sample in this mode";
        b.onclick = () => this.setCursor(start);
        box.appendChild(b);
      });
      if (!inWindow.length) box.appendChild(el("p", "", "No HEARTBEAT mode data in this recording."));
      const hb = o.heartbeats || {};
      box.appendChild(el("p", "fa-note", `Confirmed modes from the firmware's HEARTBEAT (${hb.count || 0} messages`
        + (finite(hb.median_interval_s) ? `, every ${fmt(hb.median_interval_s, 2)} s` : "") + `). Requested modes are marked ▾ on the timeline; a request is not a confirmation.`));
      const flags = this.ov.flags;
      flags.replaceChildren(el("h2", "", "Model coverage & failure"));
      for (const f of o.flags || []) {
        if (!f.recorded) { flags.appendChild(el("p", "", `${f.name} · not recorded`)); continue; }
        if (f.first_s === null) { flags.appendChild(el("p", "fa-ok", `✓ ${f.name} · none in the analysis window` + (f.before_window ? " (set before t0)" : ""))); continue; }
        const b = button("", "fa-event");
        b.append(Object.assign(el("i"), { style: `background:${f.name === "Failure active" ? "#ff8a7e" : COLORS[1]}` }), document.createTextNode(f.name),
          el("span", "", `${fmt(f.first_s, 2)} s`));
        b.title = "Jump to the first sample"; b.onclick = () => this.setCursor(f.first_s);
        flags.appendChild(b);
      }
      flags.appendChild(el("p", "fa-note", "Flags describe the simulation model and its inputs. They do not determine the recorded result."));
    },
    markGroups() { [...this.ov.groups.children].forEach((b) => b.classList.toggle("fa-on", b.textContent === this.s.group)); },
    requestGroup() {
      if (!this.s.overview) return;
      const [w0, w1] = this.window();
      this.ask("group", { group: this.s.group, left: w0, right: w1, width: Math.max(300, this.ov.canvas.clientWidth || 900) });
    },
    requestExact() {
      this.later("exact", () => this.ask("exact", { group: this.s.group, at: this.s.cursor }), 140);
    },
    setCursor(t) {
      if (!this.s.overview) return;
      const [w0, w1] = this.window();
      this.s.cursor = clamp(t, w0, w1);
      this.s.A = this.s.cursor;
      this.s.exact = null;
      this.drawOverview();
      this.requestExact();
      if (this.s.panel === "explorer") { this.renderCursor(); this.drawExplorer(); this.requestStats(); }
    },
    listenOverviewCanvas(canvas) {
      const toTime = (e) => {
        const r = canvas.getBoundingClientRect(), [w0, w1] = this.window(), L = 56, R = 16;
        return w0 + clamp((e.clientX - r.left - L) / (r.width - L - R), 0, 1) * (w1 - w0);
      };
      canvas.onpointerdown = (e) => { canvas.setPointerCapture(e.pointerId); this.setCursor(toTime(e)); };
      canvas.onpointermove = (e) => { if (e.buttons === 1) this.setCursor(toTime(e)); };
      canvas.onkeydown = (e) => {
        const dt = this.s.overview?.sample_interval_s || .01, [w0, w1] = this.window();
        const step = { ArrowLeft: -dt, ArrowRight: dt, PageUp: -10, PageDown: 10 }[e.key];
        if (step !== undefined) { e.preventDefault(); this.setCursor(this.s.cursor + (e.shiftKey && Math.abs(step) < 1 ? Math.sign(step) : step)); }
        if (e.key === "Home") { e.preventDefault(); this.setCursor(w0); }
        if (e.key === "End") { e.preventDefault(); this.setCursor(w1); }
      };
    },
    drawOverview() {
      const ov = this.ov, data = this.s.groupData, o = this.s.overview;
      if (!o || this.s.panel !== "overview" || !ov.canvas.isConnected || !ov.canvas.clientWidth) return;
      const c = ov.canvas, W = c.clientWidth, H = c.clientHeight, D = Math.min(devicePixelRatio || 1, 2);
      c.width = W * D; c.height = H * D;
      const g = c.getContext("2d"); g.scale(D, D); g.clearRect(0, 0, W, H);
      const [w0, w1] = this.window(), L = 56, R = 16, x = (t) => L + (W - L - R) * (t - w0) / (w1 - w0 || 1);
      const signals = data?.signals || [], h = (H - 26) / Math.max(1, signals.length || 3);
      g.font = "12px system-ui";
      for (const t of niceTicks(w0, w1, W < 500 ? 3 : 6)) {
        g.strokeStyle = "#203142"; g.beginPath(); g.moveTo(x(t), 30); g.lineTo(x(t), H - 26); g.stroke();
        g.fillStyle = "#91a7bc"; g.textAlign = "center"; g.fillText(`${+t.toFixed(1)}s`, x(t), H - 8);
      }
      const summary = [];
      signals.forEach((name, k) => {
        const s = data.series[name] || {}, color = COLORS[k], top = k * h + 34, bot = (k + 1) * h - 6;
        g.fillStyle = color; g.textAlign = "left"; g.font = "600 13px system-ui"; g.fillText(name, 4, k * h + 18);
        const exact = this.s.exact?.values?.[name];
        let text = "—";
        if (exact) text = `${finite(exact.value) && Math.abs(exact.value) < 1e5 ? exact.value.toFixed(3) : fmt(exact.value)} ${s.unit || ""}`;
        else if (exact === null && this.s.exact) text = "no sample";
        g.textAlign = "right"; g.font = "600 14px ui-monospace, monospace"; g.fillText(text, W - R, k * h + 18);
        summary.push(`${name} ${text}`);
        const range = rangeOf([s], w0, w1);
        if (!range) { g.fillStyle = "#90a7bc"; g.textAlign = "center"; g.font = "12px system-ui"; g.fillText(s.missing ? "not recorded" : "no samples", (L + W - R) / 2, (top + bot) / 2); return; }
        let [lo, hi] = range; if (hi === lo) { lo -= .5; hi += .5; }
        const y = (v) => bot - (v - lo) / (hi - lo) * (bot - top);
        g.font = "11px ui-monospace, monospace"; g.fillStyle = "#90a7bc"; g.textAlign = "right";
        for (const f of [0, .5, 1]) {
          const v = hi - f * (hi - lo), py = top + f * (bot - top);
          g.strokeStyle = "#243444"; g.beginPath(); g.moveTo(L, py); g.lineTo(W - R, py); g.stroke();
          g.fillText(fmt(v, hi - lo < 1 ? 2 : 1), L - 6, py + 4);
        }
        g.strokeStyle = color; g.lineWidth = 1.7; g.beginPath();
        let move = true;
        for (let i = 0; i < s.t.length; i++) {
          if (s.t[i] === null) { move = true; continue; }
          const px = x(s.t[i]), py = y(s.y[i]);
          if (move) { g.moveTo(px, py); move = false; } else g.lineTo(px, py);
        }
        g.stroke(); g.lineWidth = 1;
        // Soft area under each unbroken stretch, as in the approved design (drawn from the same points).
        const shade = g.createLinearGradient(0, top, 0, bot);
        shade.addColorStop(0, color + "30"); shade.addColorStop(1, color + "00");
        g.fillStyle = shade;
        for (let i = 0; i < s.t.length;) {
          while (i < s.t.length && s.t[i] === null) i++;
          const start = i;
          while (i < s.t.length && s.t[i] !== null) i++;
          if (i - start < 2) continue;
          g.beginPath(); g.moveTo(x(s.t[start]), bot);
          for (let j = start; j < i; j++) g.lineTo(x(s.t[j]), y(s.y[j]));
          g.lineTo(x(s.t[i - 1]), bot); g.closePath(); g.fill();
        }
        const cx = x(this.s.cursor);
        g.setLineDash([4, 3]); g.strokeStyle = "#d0e4f0"; g.beginPath(); g.moveTo(cx, top); g.lineTo(cx, bot); g.stroke(); g.setLineDash([]);
        if (exact) { g.fillStyle = color; g.beginPath(); g.arc(x(exact.time_s), y(exact.value), 4, 0, 7); g.fill(); }
      });
      ov.time.textContent = `${fmt(this.s.cursor, 3)} s`;
      ov.slider.value = this.s.cursor;
      c.setAttribute("aria-valuetext", `t = ${fmt(this.s.cursor, 3)} s; ${summary.join("; ")}`);
      this.drawModeStrip(x, W, R);
    },
    drawModeStrip(x, W, R) {
      const o = this.s.overview, [w0, w1] = this.window(), strip = this.ov.modes;
      strip.replaceChildren();
      const modes = o.modes || [];
      modes.forEach((m, k) => {
        const start = Math.max(m.time_s, w0), end = Math.min(modes[k + 1]?.time_s ?? w1, w1);
        if (end <= w0 || start >= w1) return;
        const seg = el("span", "fa-seg", m.name); seg.title = `${m.name} from ${fmt(m.time_s, 2)} s (confirmed)`;
        seg.style.left = `${x(start)}px`; seg.style.width = `${Math.max(2, x(end) - x(start))}px`;
        seg.style.borderColor = COLORS[k % 3];
        strip.appendChild(seg);
      });
      for (const r of o.requested_modes || []) {
        if (r.time_s < w0 || r.time_s > w1) continue;
        const tick = el("i", "fa-req", "▾"); tick.style.left = `${x(r.time_s)}px`; tick.title = `${r.name} requested at ${fmt(r.time_s, 2)} s`;
        strip.appendChild(tick);
      }
      const fail = (o.flags || []).find((f) => f.name === "Failure active" && f.first_s !== null);
      if (fail && fail.first_s >= w0 && fail.first_s <= w1) {
        const tick = el("i", "fa-fail", "✕"); tick.style.left = `${x(fail.first_s)}px`; tick.title = `Failure active from ${fmt(fail.first_s, 3)} s (FDM)`;
        strip.appendChild(tick);
      }
    },

    // ------------------------------------------------------------------ explorer
    onCatalog(cat) {
      if (cat.preparing) {
        const text = preparingText(cat.status), first = !this.s.catalogPreparing;
        this.s.catalogPreparing = true;
        this.ex.message.hidden = false; this.ex.message.textContent = text;
        if (first || cat.status?.state !== "running") this.status(text);
        return;
      }
      if (this.s.catalogPreparing) this.status("DataFlash signals ready");
      this.s.catalogPreparing = false;
      this.ex.message.hidden = true;
      this.s.catalog = cat;
      const flat = {};
      for (const g of cat.groups) {
        for (const f of g.fields) flat[`${g.group}.${f.name}`] = { ...f, group: g.group, source: g.source, count: g.count, time_base: g.time_base, log: g.log };
      }
      this.s.flat = flat;
      this.maxSignals = cat.max_signals || MAX_SIGNALS;
      this.maxPerPlot = cat.max_per_plot || MAX_PER_PLOT;
      const nLog = Object.values(flat).filter((f) => f.source === "DataFlash").length;
      const out = this.s.overview?.outcome || {};
      this.source.textContent = (nLog ? `DataFlash + FDM  ·  ${nLog} log fields` : "FDM only") + `  ·  ${out.label || ""}`;
      const notes = [];
      if (!cat.logs.length) notes.push("No DataFlash log in this recording: FDM signals only.");
      for (const l of cat.logs) {
        const a = l.alignment || {};
        if (l.status === "unreadable" || l.status === "unsupported") notes.push(`${l.file}: ${l.status} (${l.error}).`);
        else notes.push(`${logNote(l)}; ${clockNote(a)}.`);
      }
      if (cat.logs.length > 1) notes.push("Several logs: each is shown separately; none is merged or substituted.");
      this.ex.align.textContent = notes.join(" ");
      const presets = availablePresets(flat);
      const custom = el("option", "", "Custom plots"); custom.value = ""; custom.disabled = true;
      this.ex.preset.replaceChildren(custom, ...presets.map((n) => { const o = el("option", "", n); o.value = n; return o; }));
      this.ex.info.textContent = "Time from t0 (see Overview). A and B show the nearest native sample within half a gap tolerance (it can lie just outside the interval); statistics use every native sample inside the interval, "
        + "NaN excluded; circular signals (headings) use a circular mean and no RMS; state signals count changes. Plots keep each pixel's minimum and maximum and break at gaps; nothing is interpolated. "
        + "CSV exports native samples with full float precision (Python repr).";
      if (presets.length) this.applyPreset(presets[0]); else { this.s.panes = [["FDM.Roll"], ["FDM.Pitch"]]; this.renderPlots(); }
      this.warn("");
      this.renderTree();
    },
    renderTree() {
      const flat = this.s.flat, q = this.s.find.toLowerCase().trim(), tree = this.ex.tree;
      const groups = this.s.catalog?.groups || [];
      const selected = new Set(this.s.panes[this.s.sel] || []);
      const plotted = new Set(this.s.panes.flat());
      let size = 0, lastSource = "";
      const nodes = [];
      for (const g of groups) {
        const names = g.fields.map((f) => `${g.group}.${f.name}`).filter((n) => n.toLowerCase().includes(q));
        size += names.length;
        if (!names.length) continue;
        if (g.source !== lastSource) { nodes.push(el("h4", "", g.source === "FDM" ? "FDM · recorded truth & model" : "ArduPilot · DataFlash")); lastSource = g.source; }
        // As in the approved design: groups start closed; a search, or a plotted signal, opens its group.
        const d = el("details"); d.open = !!q || names.some((n) => plotted.has(n)) || !!this.openGroups?.has(g.group);
        d.ontoggle = () => { this.openGroups = this.openGroups || new Set(); if (d.open) this.openGroups.add(g.group); else this.openGroups.delete(g.group); };
        const sum = el("summary", "", g.group); sum.appendChild(el("small", "", String(names.length))); d.appendChild(sum);
        for (const n of names) {
          const f = flat[n], label = el("label"), box = el("input");
          box.type = "checkbox"; box.value = n; box.checked = selected.has(n);
          label.append(box, document.createTextNode(n.slice(g.group.length + 1)), el("small", "", f.unit + (f.kind === "state" ? " state" : f.kind === "circular" ? " circular" : "")));
          const units = f.scale ? ` · logged in ${f.pymavlink_unit}, shown ×${f.scale} in ${f.unit || f.unit_raw}` : f.unit_raw ? ` · log unit ${f.unit_raw}` : "";
          const status = f.unit_status && !["ok", "dimensionless"].includes(f.unit_status) ? ` · unit ${f.unit_status}: kept as logged, not overlaid with other units` : "";
          const clock = f.time_base && f.time_base !== "fdm" ? " · own log clock (not verified against FDM)" : "";
          label.title = `${n} · ${f.origin}${f.description ? " · " + f.description : ""}${units}${status}${clock}`;
          d.appendChild(label);
        }
        nodes.push(d);
      }
      tree.replaceChildren(...(size ? nodes : [el("p", "", "No matching signals")]));
      const chosen = this.signals().length, max = this.maxSignals || MAX_SIGNALS;
      this.ex.count.textContent = `${size} ${size === 1 ? "field" : "fields"} · ${chosen}/${max} selected`;
      this.ex.count.classList.toggle("fa-at-limit", chosen >= max);
    },
    toggleSignal(name, on) {
      if (!this.s.flat[name]) return;
      this.s.preset = ""; this.ex.preset.value = "";
      const pane = this.s.panes[this.s.sel] || (this.s.panes[this.s.sel] = []);
      if (!on) { this.s.panes.forEach((p) => { const i = p.indexOf(name); if (i >= 0) p.splice(i, 1); }); }
      else if (!this.s.panes.flat().includes(name)) {
        const max = this.maxSignals || MAX_SIGNALS;
        if (this.signals().length >= max) { this.warn(`At most ${max} signals at a time; remove one to add ${name}.`); this.renderTree(); return; }
        this.s.sel = placeSignal(this.s.panes, this.s.sel, name, this.s.flat, this.maxPerPlot || MAX_PER_PLOT);
      }
      this.warn("");
      this.renderPlots();
    },
    applyPreset(name) {
      if (!PRESETS[name]) return;
      const max = this.maxSignals || MAX_SIGNALS;
      if (new Set(PRESETS[name].flat()).size > max) { this.warn(`${name} needs more than ${max} signals.`); this.ex.preset.value = this.s.preset; return; }
      this.s.preset = name; this.ex.preset.value = name;
      this.s.panes = presetPanes(PRESETS[name], this.s.flat, this.maxPerPlot || MAX_PER_PLOT); this.s.sel = 0;
      this.warn("");
      this.renderPlots();
    },
    renderPlots() {
      const ex = this.ex;
      if (!this.s.panes.length) this.s.panes = [[]];
      ex.plots.replaceChildren(...this.s.panes.map((pane, k) => {
        const box = el("div", "fa-plot" + (k === this.s.sel ? " fa-focus" : ""));
        const row = el("div", "fa-row");
        const pick = button(`Plot ${k + 1}`, "fa-chip", `Select plot ${k + 1} for new signals`); pick.onclick = () => { this.s.sel = k; this.renderPlots(); this.renderTree(); };
        row.appendChild(pick);
        const base = (this.s.flat[pane[0]] || {}).time_base;
        if (base && base !== "fdm") {
          const clock = el("span", "fa-clock", `own clock: ${base.slice(4)} TimeUS − t0, not verified against FDM`);
          clock.title = "This log's clock could not be verified against FDM time: no lag applied, not overlaid with FDM or other logs, not linked to Fly";
          row.appendChild(clock);
        }
        pane.forEach((n, i) => {
          const b = button(`━ ${n} ×`, "fa-chip", `Remove ${n}`); b.style.color = COLORS[i];
          b.onclick = () => { pane.splice(i, 1); this.s.preset = ""; this.renderPlots(); this.renderTree(); };
          row.appendChild(b);
        });
        const close = button("×", "fa-chip fa-push", `Remove plot ${k + 1}`);
        close.onclick = () => { this.s.panes.splice(k, 1); this.s.sel = clamp(this.s.sel, 0, Math.max(0, this.s.panes.length - 1)); this.renderPlots(); this.renderTree(); };
        row.appendChild(close);
        box.appendChild(row);
        const canvas = el("canvas"); canvas.tabIndex = 0; canvas.setAttribute("aria-label", `Plot ${k + 1}: ${pane.join(", ") || "empty"}`);
        this.listenPlot(canvas, k);
        box.appendChild(canvas);
        return box;
      }));
      this.renderTree();
      this.renderCursor();
      this.updateFly();
      this.requestPlots();
      this.requestStats();
    },
    signals() { return [...new Set(this.s.panes.flat())]; },
    requestPlots() {
      if (!this.s.catalog) return;
      this.later("plot", () => {
        const width = Math.max(300, this.ex.plots.clientWidth || 900);
        this.ask("plot", { signals: this.signals(), left: this.s.L, right: this.s.R, width });
      }, 90);
    },
    requestStats() {
      if (!this.s.catalog) return;
      this.later("stats", () => this.ask("stats", { signals: this.signals(), a: this.s.A, b: this.s.B }), 160);
    },
    zoom(lo, hi) {
      const [w0, w1] = this.window();
      if (!(hi - lo > 1e-3)) return;
      this.s.L = clamp(lo, w0, w1); this.s.R = clamp(hi, w0, w1);
      if (this.s.R - this.s.L < 1e-3) { this.s.L = w0; this.s.R = w1; }
      this.drawExplorer(); this.requestPlots();
    },
    pan(fraction) {
      const [w0, w1] = this.window(), span = this.s.R - this.s.L;
      let L = this.s.L + fraction * span;
      L = clamp(L, w0, Math.max(w0, w1 - span));
      this.zoom(L, L + span);
    },
    listenPlot(canvas, k) {
      const time = (e) => {
        const r = canvas.getBoundingClientRect();
        return this.s.L + clamp((e.clientX - r.left - 63) / (r.width - 81), 0, 1) * (this.s.R - this.s.L);
      };
      let start = null;
      canvas.onpointerdown = (e) => { start = time(e); canvas.setPointerCapture(e.pointerId); };
      canvas.onpointercancel = () => { start = null; };
      canvas.onpointerup = (e) => {
        if (start === null) return;
        const t = time(e);
        this.s.sel = k;
        if (Math.abs(t - start) > Math.max(.03, (this.s.R - this.s.L) * .012)) this.zoom(Math.min(t, start), Math.max(t, start));
        else if (e.shiftKey || this.s.anchor) { this.s.B = t; this.renderCursor(); this.drawExplorer(); this.requestStats(); }
        else { this.s.A = t; this.renderCursor(); this.drawExplorer(); this.requestStats(); }
        start = null;
        [...this.ex.plots.children].forEach((p, i) => p.classList.toggle("fa-focus", i === k));
      };
      canvas.onkeydown = (e) => {
        if (e.key === "ArrowLeft" || e.key === "ArrowRight") { e.preventDefault(); this.pan(e.key === "ArrowLeft" ? -.1 : .1); }
        if (e.key === "+" || e.key === "=") { e.preventDefault(); const m = (this.s.L + this.s.R) / 2, h = (this.s.R - this.s.L) / 4; this.zoom(m - h, m + h); }
        if (e.key === "-") { e.preventDefault(); const m = (this.s.L + this.s.R) / 2, h = this.s.R - this.s.L; this.zoom(m - h, m + h); }
        if (e.key === "a" || e.key === "A") { this.s.A = (this.s.L + this.s.R) / 2; this.renderCursor(); this.drawExplorer(); this.requestStats(); }
        if (e.key === "b" || e.key === "B") { this.s.B = (this.s.L + this.s.R) / 2; this.renderCursor(); this.drawExplorer(); this.requestStats(); }
      };
    },
    renderCursor() {
      const ex = this.ex;
      ex.a.textContent = `A  ${this.s.A.toFixed(3)} s`; ex.b.textContent = `B  ${this.s.B.toFixed(3)} s`;
      ex.a.classList.toggle("fa-on", !this.s.anchor); ex.b.classList.toggle("fa-on", !!this.s.anchor);
      ex.delta.textContent = `Δt ${Math.abs(this.s.B - this.s.A).toFixed(3)} s`;
    },
    renderStats() {
      const st = this.s.stats?.stats || {};
      const head = el("tr");
      for (const h of ["Signal", "A", "B", "Min", "Max", "Mean", "RMS", "Samples"]) head.appendChild(el("th", "", h));
      const rows = [head];
      this.s.panes.forEach((pane, k) => pane.forEach((n, i) => {
        const s = st[n], tr = el("tr");
        const name = el("td", "", `${k + 1} · ${n} `); name.style.color = COLORS[i];
        const info = this.s.flat[n] || {};
        name.appendChild(el("small", "", (info.unit || "") + (info.time_base && info.time_base !== "fdm" ? " · own log clock" : "")));
        tr.appendChild(name);
        const cell = (v, title) => { const td = el("td", "", typeof v === "string" ? v : fmt(v)); if (title) td.title = title; return td; };
        const at = (p) => p ? cell(p.value, `${n} at ${fmt(p.time_s, 4)} s (source time ${p.source_time} ${p.source_unit})`) : cell("—", "no sample within tolerance");
        if (!s) { tr.append(cell("…"), cell("…"), cell("…"), cell("…"), cell("…"), cell("…"), cell("…")); }
        else tr.append(at(s.a), at(s.b), cell(s.min), cell(s.max), cell(s.kind === "state" ? `${s.changes} changes` : s.mean, s.kind === "circular" ? "circular mean" : ""),
          cell(s.kind === "value" ? s.rms : "n/a", s.kind !== "value" ? "not meaningful for this signal type" : ""),
          cell(String(s.samples) + (s.missing ? ` (+${s.missing} NaN)` : "") + (s.duplicates ? ` · ${s.duplicates} dup` : "")));
        rows.push(tr);
      }));
      this.ex.table.replaceChildren(...rows);
    },
    drawExplorer() {
      if (this.s.panel !== "explorer" || !this.s.catalog) return;
      const plots = [...this.ex.plots.querySelectorAll("canvas")];
      const o = this.s.overview || {}, modes = o.modes || [];
      const fail = (o.flags || []).find((f) => f.name === "Failure active" && f.first_s !== null);
      plots.forEach((c, k) => {
        const W = c.clientWidth, H = c.clientHeight, D = Math.min(devicePixelRatio || 1, 2);
        if (!W) return;
        c.width = W * D; c.height = H * D;
        const g = c.getContext("2d"); g.scale(D, D); g.font = "11px ui-monospace, monospace";
        const L = this.s.L, R = this.s.R, x = (t) => 63 + (W - 81) * (t - L) / (R - L || 1);
        const line = (x0, y0, x1, y1, color) => { g.strokeStyle = color; g.beginPath(); g.moveTo(x0, y0); g.lineTo(x1, y1); g.stroke(); };
        const txt = (s, px, py, color = "#94aabf", align = "center") => { g.textAlign = align; g.fillStyle = color; g.fillText(s, px, py); };
        const pane = this.s.panes[k] || [];
        const series = pane.map((n) => this.s.plots[n]);
        const range = rangeOf(series, L, R);
        if (!range) { txt(pane.length ? (series.some((s) => s && s.missing) ? "Signal not in this recording" : "No samples in this interval") : "Select a field from Signals", W / 2, H / 2); return; }
        let [lo, hi] = range; const pad = (hi - lo) * .09 || .5; lo -= pad; hi += pad;
        const y = (v) => 18 + (H - 43) * (hi - v) / (hi - lo);
        for (const t of niceTicks(L, R, W > 660 ? 8 : W > 400 ? 5 : 3)) { line(x(t), 17, x(t), H - 25, "#1c2a38"); txt(`${+t.toFixed(3)}s`, x(t), H - 7); }
        for (const v of niceTicks(lo, hi, 4)) { line(63, y(v), W - 18, y(v), "#213241"); txt(fmt(v), 56, y(v) + 4, "#94aabf", "right"); }
        txt((this.s.flat[pane[0]] || {}).unit || "raw", 56, 11, "#99b3ce", "right");
        g.save(); g.beginPath(); g.rect(63, 0, W - 81, H - 21); g.clip();
        g.fillStyle = "#76d7f00c"; g.fillRect(x(Math.min(this.s.A, this.s.B)), 17, Math.abs(x(this.s.B) - x(this.s.A)), H - 42);
        // Mode edges and failure onset are FDM-clock events: drawn only on FDM-clock plots.
        const fdmClock = (this.s.flat[pane[0]] || {}).time_base === "fdm";
        (fdmClock ? modes : []).forEach((m, i) => {
          if (!i || m.time_s < L || m.time_s > R) return;
          g.setLineDash([3, 5]); line(x(m.time_s), 17, x(m.time_s), H - 25, "#52667b"); g.setLineDash([]);
          const w = g.measureText(m.name).width, px = x(m.time_s);
          const spot = [px + 4, px - w - 4].find((z) => z > 63 && z + w < W - 18 && [x(this.s.A), x(this.s.B)].every((u) => z > u + 9 || z + w < u - 9));
          if (spot !== undefined) txt(m.name, spot, 12, "#819ab0", "left");
        });
        if (fdmClock && fail && fail.first_s >= L && fail.first_s <= R) { line(x(fail.first_s), 17, x(fail.first_s), H - 25, "#ff8a7e"); txt("failure", x(fail.first_s) + 4, 26, "#ff8a7e", "left"); }
        series.forEach((s, i) => {
          if (!s || !s.t) return;
          g.strokeStyle = COLORS[i]; g.fillStyle = COLORS[i]; g.lineWidth = 1.5; g.beginPath();
          let move = true, prev = null;
          for (let j = 0; j < s.t.length; j++) {
            if (s.t[j] === null) { move = true; continue; }
            const px = x(s.t[j]), py = y(s.y[j]);
            if (move) { g.moveTo(px, py); if (s.t[j + 1] === null || j === s.t.length - 1) g.fillRect(px - 1, py - 1, 2, 2); move = false; }
            else if (s.kind === "state") { g.lineTo(px, prev); g.lineTo(px, py); }        // steps, never ramps
            else g.lineTo(px, py);
            prev = py;
          }
          g.stroke(); g.lineWidth = 1;
        });
        [this.s.A, this.s.B].forEach((t, j) => {
          const color = j ? "#f4cc87" : "#9aece5";
          line(x(t), 17, x(t), H - 25, color); g.fillStyle = color; g.fillRect(x(t) - 8, 0, 16, 15); txt(j ? "B" : "A", x(t), 11, "#08101b");
        });
        // The exact native samples read at A and B (from the statistics reply), not plot points.
        const st = this.s.stats?.stats || {};
        pane.forEach((n, i) => ["a", "b"].forEach((key) => {
          const p = st[n]?.[key];
          if (!p || !finite(p.value) || p.time_s < L || p.time_s > R) return;
          g.fillStyle = COLORS[i]; g.strokeStyle = "#08101b"; g.beginPath(); g.arc(x(p.time_s), y(p.value), 3.5, 0, 7); g.fill(); g.stroke();
        }));
        g.restore();
      });
    },

    // ------------------------------------------------------------------ actions
    exportCsv() {
      if (!this.s.run) return;
      if (this.s.panel === "explorer") {
        const signals = this.signals();
        if (!signals.length) { this.status("Select signals to export."); return; }
        this.ask("csv", { signals, a: this.s.A, b: this.s.B });
      } else {
        const [w0, w1] = this.window();
        this.ask("csv", { signals: null, a: w0, b: w1 });
      }
    },
    viewInFly(t, fromExplorer = false) {
      if (!(this.config || {}).fly?.ok) { this.status((this.config || {}).fly?.reason || "View in Fly is not available"); return; }
      if (fromExplorer && !linkedToFdm(this.signals(), this.s.flat)) { this.warn(this.ex.fly.title); return; }
      this.ask("fly", { at: t });
    },
    redraw() {
      if (!this.$el.clientWidth) return;            // hidden (another Flight Deck view): draw nothing
      if (this.s.panel === "overview") { if (this.s.overview && this.s.groupData) this.drawOverview(); }
      else { this.drawExplorer(); this.requestPlots(); }
    },
  },
};

export { sourceStatus, rangeOf, placeSignal, presetPanes, canOverlay, linkedToFdm, availablePresets, niceTicks, fmt, PRESETS, MAX_SIGNALS,
         preparingText, logNote, clockNote };
