// Spearhead Analyze: Overview for one completed recording of this visitor.
//
// The server (analyze_view.py, recording_analysis.py) owns every number: metrics, plot reductions,
// exact cursor values, interval statistics and CSV. This component only asks for what is on
// screen and draws it. Requests are bounded (one per interaction, debounced) and stale replies are
// dropped by id; there is no per-frame network traffic and nothing is drawn while hidden.
// Times are seconds on the analysis clock (simulation time minus t0, see the time origin note).

const COLORS = ["#68e0d1", "#ffbc78", "#97aaff", "#ef92be", "#92db91", "#f1e490"];
const GROUPS = ["Flight", "Attitude", "Rates", "Propulsion"];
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
export default {
  template: `<section class="fa-root" aria-label="Flight analysis"></section>`,
  props: ["config"],
  mounted() {
    this.ids = {};
    this.seq = 0;
    this.s = { run: null, panel: "overview", group: "Flight", cursor: 0, overview: null, groupData: null, exact: null };
    this.build();
    this.setPanel("overview");
    this.applyConfig();
    this.resizer = new ResizeObserver(() => this.redraw());
    this.resizer.observe(this.$el);
  },
  unmounted() {
    this.resizer?.disconnect();
    clearTimeout(this.timers?.exact);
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
      else if (kind === "csv") this.download(payload);
      else if (kind === "fly") this.status(payload.message || "");
    },
    showError(kind, text) {
      if (kind === "overview" || kind === "group") { this.ov.message.hidden = false; this.ov.message.textContent = text; }
      this.status(text);
    },
    status(text) { this.live.textContent = text; },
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
      this.tabOv = button("Overview", "fa-tab");
      this.tabOv.setAttribute("role", "tab"); this.tabOv.onclick = () => this.setPanel("overview");
      this.source = el("span", "fa-source");
      tabs.append(this.tabOv, this.source);
      root.appendChild(tabs);
      this.empty = el("div", "fa-empty"); root.appendChild(this.empty);
      root.appendChild(this.buildOverview());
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
    // ------------------------------------------------------------------ config and runs
    applyConfig() {
      const c = this.config || {};
      const runs = c.runs || [];
      const options = runs.map((r) => { const o = el("option", "", r.label); o.value = r.id; return o; });
      this.runSelect.replaceChildren(...options);
      this.runSelect.disabled = this.csv.disabled = !runs.length;
      this.empty.hidden = !!runs.length;
      this.empty.textContent = c.empty || "No completed recordings yet. Fly a plan, then analyze it here.";
      this.ov.box.hidden = !runs.length;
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
      this.s = { ...this.s, run, overview: null, groupData: null, exact: null, cursor: finite(cursor) ? cursor : 0 };
      this.ov.message.hidden = true;
      this.ov.metrics.replaceChildren(); this.meta.textContent = "Reading recording…"; this.source.textContent = "";
      this.status("Reading recording");
      this.ask("overview");
    },
    setPanel(name) {
      this.s.panel = name;
      this.tabOv.classList.toggle("fa-on", name === "overview");
      this.tabOv.setAttribute("aria-selected", String(name === "overview"));
      this.$emit("panel", name);
      this.redraw();
    },
    updateFly() {
      const fly = (this.config || {}).fly || {};
      for (const b of [this.ov.fly]) { b.disabled = !fly.ok; b.title = fly.ok ? "Open this recording in Fly, frozen at this sample" : fly.reason || ""; }
      this.ov.flyNote.textContent = fly.ok ? "" : fly.reason || "";
    },
    window() {
      const w = this.s.overview?.window;
      return w ? [w.start_s, w.end_s] : [0, 1];
    },

    // ------------------------------------------------------------------ overview
    onOverview(o) {
      if (o.indexing) { this.meta.textContent = "Indexing recording… (first look only)"; return; }
      this.s.overview = o;
      const [w0, w1] = this.window();
      this.s.cursor = clamp(this.s.cursor, w0, w1);
      const rec = o.recording || {};
      this.meta.textContent = `${rec.aircraft || "Aircraft not recorded"}  ·  SITL recording  /  ${fmt(w1 - w0, 1)} s  /  ${o.samples} samples`
        + (finite(o.sample_interval_s) ? `  ·  ${fmt(1 / o.sample_interval_s, 0)} Hz FDM` : "");
      const out = o.outcome || {};
      this.source.textContent = `FDM truth${o.dataflash_logs ? " + DataFlash" : " only"}  ·  ${out.label || "—"}`;
      this.source.dataset.status = out.status || "";
      this.ov.slider.min = w0; this.ov.slider.max = w1; this.ov.slider.step = o.sample_interval_s || .01;
      this.renderMetrics(); this.renderChecks(); this.renderModes(); this.markGroups();
      this.ov.origin.textContent = `Time origin: t = 0 at ${fmt(o.t0_s, 3)} s simulation time (${o.time_origin}). `
        + `Analysis window ${fmt(w0, 2)}–${fmt(w1, 2)} s. Extrema use every valid native sample in the window.`
        + (o.gaps && o.gaps.length ? ` ${o.gaps.length} gap(s) in the FDM record are drawn as breaks.` : " No gaps in the FDM record.")
        + (o.bad_lines ? ` ${o.bad_lines} unreadable truth line(s) were skipped.` : "");
      this.status(`Recording ${this.s.run}: ${out.label || ""}`);
      this.requestGroup();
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
    renderChecks() {
      const o = this.s.overview, out = o.outcome || {};
      const box = this.ov.checks;
      box.replaceChildren(el("h2", "", "Recorded outcome"));
      const badge = el("p", `fa-outcome fa-${out.status}`, out.label || "—"); box.appendChild(badge);
      const checks = Object.entries(out.checks || {});
      if (!checks.length) box.appendChild(el("p", "", "No individual check flags in this report."));
      for (const [k, v] of checks) box.appendChild(el("p", v ? "fa-ok" : "fa-bad", (v ? "✓ " : "✕ ") + k.replaceAll("_", " ")));
      if (out.acceptance) {
        const more = el("details", "fa-note"); more.append(el("summary", "", "Acceptance criterion"), el("p", "", out.acceptance));
        box.appendChild(more);
      }
      for (const e of out.errors || []) box.appendChild(el("p", "fa-bad", e));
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

    exportCsv() {
      if (!this.s.run) return;
      const [w0, w1] = this.window();
      this.ask("csv", { signals: null, a: w0, b: w1 });
    },
    viewInFly(t) {
      if (!(this.config || {}).fly?.ok) { this.status((this.config || {}).fly?.reason || "View in Fly is not available"); return; }
      this.ask("fly", { at: t });
    },
    redraw() {
      if (!this.$el.clientWidth) return;            // hidden (another Flight Deck view): draw nothing
      if (this.s.overview && this.s.groupData) this.drawOverview();
    },
  },
};

export { rangeOf, niceTicks, fmt };
