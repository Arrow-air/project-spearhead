// Spearhead Fly instruments: artificial horizon, primary values with 10 s trends and body rates.
//
// Values are FDM truth in display units from fly_view.instrument_sample(): roll, pitch, heading
// in degrees, true airspeed (recorded air-relative speed only), altitude and climb in m and m/s,
// body rates p/q/r in deg/s. A missing value stays missing: a dash, and a gap in its trend.
// The trends use a bounded browser buffer seeded once per run from recorded history; nothing is
// interpolated or extrapolated, and no extra server traffic is needed.

const TREND_SECONDS = 10;
const MAX_POINTS = 400;
const GAP_S = 2;
const MOTION_TAG = { 2: "Held for startup", 3: "Stale · last received values", 4: "Recorded · last sample", 5: "Recorded · selected sample" };
const PRIMARY = [
  { key: "tas", label: "TAS", unit: "m/s", digits: 2, title: "True airspeed (recorded air-relative speed)" },
  { key: "alt", label: "Altitude", unit: "m", digits: 2, title: "Altitude above the simulated ground datum" },
  { key: "hdg", label: "Heading", unit: "°", digits: 1, title: "Heading, 0–360°" },
  { key: "climb", label: "Climb", unit: "m/s", digits: 2, title: "Climb rate, earth axes, positive up" },
];
const RATES = [
  { key: "p", label: "Roll rate", unit: "°/s" },
  { key: "q", label: "Pitch rate", unit: "°/s" },
  { key: "r", label: "Yaw rate", unit: "°/s" },
];
const TREND_INDEX = { tas: 1, alt: 2, hdg: 3, climb: 4 };
const finite = (v) => typeof v === "number" && Number.isFinite(v);

// Fixed-point text without "-0.00".
function formatValue(value, digits) {
  if (!finite(value)) return "—";
  const text = value.toFixed(digits);
  return Number(text) === 0 ? (0).toFixed(digits) : text;
}

// Trend buffer: rows [t, tas, alt, hdg, climb], strictly increasing t, at most the last 10 s.
class TrendBuffer {
  constructor() { this.reset(null); }

  reset(key) {
    this.key = key;
    this.rows = [];
  }

  seed(seed) {
    this.reset(seed?.k ?? null);
    for (const row of seed?.rows || []) this.push(row);
  }

  push(row) {
    const t = row[0];
    if (!finite(t)) return;
    const last = this.rows.at(-1);
    if (last && t <= last[0] + 1e-6) {
      if (t < last[0] - 1e-6) this.rows = [];   // time went backwards: a different stream
      else return;                               // same instant: nothing new
    }
    this.rows.push(row);
    const start = t - TREND_SECONDS;
    while (this.rows.length > MAX_POINTS || (this.rows.length && this.rows[0][0] < start - 1e-9)) this.rows.shift();
  }

  // SVG path in a 240 × 80 box; null for no plottable data. Gaps over GAP_S or missing values
  // break the line. Heading is unwrapped so 359° → 1° stays continuous.
  path(index) {
    const rows = this.rows;
    if (rows.length < 2) return null;
    const t0 = rows.at(-1)[0] - TREND_SECONDS;
    const points = [];
    let previous = null, lastT = null;
    for (const row of rows) {
      let v = row[index];
      if (finite(v) && index === TREND_INDEX.hdg && previous !== null) v += 360 * Math.round((previous - v) / 360);
      const gap = lastT !== null && row[0] - lastT > GAP_S;
      points.push({ t: row[0], v: finite(v) ? v : null, gap });
      if (finite(v)) previous = v;
      lastT = row[0];
    }
    const valid = points.filter((p) => p.v !== null).map((p) => p.v);
    if (valid.length < 2) return null;
    const lo = Math.min(...valid), hi = Math.max(...valid);
    const mid = (lo + hi) / 2, range = Math.max(0.1, hi - lo);
    let d = "", move = true;
    for (const p of points) {
      if (p.v === null || p.gap) move = true;
      if (p.v === null) continue;
      const x = Math.max(0, (p.t - t0) * 240 / TREND_SECONDS);
      const y = 40 - 68 * (p.v - mid) / range;
      d += `${move ? "M" : "L"}${x.toFixed(1)} ${y.toFixed(1)}`;
      move = false;
    }
    return d;
  }
}

function el(tag, className, text) {
  const node = document.createElement(tag);
  if (className) node.className = className;
  if (text !== undefined) node.textContent = text;
  return node;
}

function drawHorizon(canvas, roll, pitch) {
  const w = canvas.clientWidth, h = canvas.clientHeight, k = Math.min(window.devicePixelRatio || 1, 2);
  if (!w || !h) return;
  if (canvas.width !== Math.round(w * k) || canvas.height !== Math.round(h * k)) {
    canvas.width = Math.round(w * k);
    canvas.height = Math.round(h * k);
  }
  const g = canvas.getContext("2d");
  if (!g) return;
  const known = finite(roll) && finite(pitch);
  const r = known ? roll : 0, p = known ? pitch : 0;
  g.setTransform(k, 0, 0, k, (w * k) / 2, (h * k) / 2);
  g.clearRect(-w, -h, 2 * w, 2 * h);
  g.save();
  g.rotate((-r * Math.PI) / 180);
  const step = h / 48;
  g.translate(0, p * step);
  g.fillStyle = known ? "#204e6a" : "#1c2a36";
  g.fillRect(-900, -1300, 1800, 1300);
  g.fillStyle = known ? "#73502f" : "#2a2a2a";
  g.fillRect(-900, 0, 1800, 1300);
  g.fillStyle = "#e6f1fa";
  g.fillRect(-900, -1, 1800, 2);
  g.font = "500 11px -apple-system, BlinkMacSystemFont, system-ui, sans-serif";
  g.textBaseline = "middle";
  g.textAlign = "center";
  for (let i = -40; i <= 40; i += 5) {
    if (!i) continue;
    const y = -i * step, l = i % 10 ? 14 : 32;
    if (Math.abs(y + p * step) > h * 0.38) continue;
    g.fillRect(-l, y, 2 * l, 1.4);
    if (l > 20 && Math.abs(y + p * step) < h / 2 - 34) for (const s of [-1, 1]) g.fillText(String(i), s * (l + 18), y);
  }
  g.restore();
  g.fillStyle = "#fff";
  for (const a of [-60, -45, -30, -20, -10, 0, 10, 20, 30, 45, 60]) {
    g.save();
    g.rotate(((a - r) * Math.PI) / 180);
    g.fillRect(-1, -h * 0.46, 2, a % 30 ? 6 : 11);
    g.restore();
  }
  g.fillStyle = "#ffce42";
  g.beginPath();
  g.moveTo(0, -h * 0.385);
  g.lineTo(-6, -h * 0.385 + 9);
  g.lineTo(6, -h * 0.385 + 9);
  g.fill();
  g.fillRect(-81, -2, 68, 4);
  g.fillRect(13, -2, 68, 4);
  g.fillRect(-2, 6, 4, 16);
  g.beginPath();
  g.arc(0, 0, 5, 0, Math.PI * 2);
  g.strokeStyle = "#ffce42";
  g.lineWidth = 3;
  g.stroke();
  g.font = "600 12px -apple-system, BlinkMacSystemFont, system-ui, sans-serif";
  g.textBaseline = "middle";
  g.textAlign = "center";
  for (const s of [-1, 1]) {
    const x = s * (w / 2 - 54);
    g.fillStyle = "#081421bb";
    g.fillRect(x - 46, h / 2 - 31, 92, 24);
    g.fillStyle = "white";
    const value = s < 0 ? roll : pitch;
    g.fillText(`${s < 0 ? "Roll" : "Pitch"}  ${finite(value) ? formatValue(value, 1) + "°" : "—"}`, x, h / 2 - 19);
  }
}

export default {
  template: "<div class='fd-instr' role='group' aria-label='Flight instruments, FDM truth'></div>",
  props: ["sample", "seed"],
  mounted() {
    this.trend = new TrendBuffer();
    this.build();
    if (this.seed) this.trend.seed(this.seed);
    this.apply();
    this.resize = new ResizeObserver(() => this.drawHorizon());
    this.resize.observe(this.horizonBox);
  },
  unmounted() {
    this.resize?.disconnect();
  },
  watch: {
    seed(value) {
      if (value && value.k !== this.trend.key) this.trend.seed(value);
    },
    sample() { this.apply(); },
  },
  methods: {
    build() {
      const root = this.$el;
      root.replaceChildren();
      this.horizonBox = el("div", "fd-h");
      this.canvas = el("canvas");
      this.canvas.setAttribute("role", "img");
      this.tag = el("span", "fd-h-tag");
      this.tag.hidden = true;
      this.horizonBox.append(this.canvas, this.tag);
      const grid = el("div", "fd-metrics");
      this.cells = {};
      for (const item of PRIMARY) {
        const cell = el("div", "fd-metric");
        cell.title = item.title;
        const label = el("small", "", item.label);
        const line = el("div", "fd-metric-line");
        const value = el("b", "", "—");
        line.append(value, el("span", "fd-unit", item.unit));
        const svg = document.createElementNS("http://www.w3.org/2000/svg", "svg");
        svg.setAttribute("viewBox", "0 0 240 80");
        svg.setAttribute("preserveAspectRatio", "none");
        svg.setAttribute("aria-hidden", "true");
        const path = document.createElementNS("http://www.w3.org/2000/svg", "path");
        path.setAttribute("vector-effect", "non-scaling-stroke");
        svg.append(path);
        cell.append(label, line, svg);
        grid.append(cell);
        this.cells[item.key] = { value, path, item };
      }
      const rates = el("div", "fd-rates");
      for (const item of RATES) {
        const cell = el("div");
        const line = el("div", "fd-metric-line");
        const value = el("b", "", "—");
        line.append(value, el("span", "fd-unit", item.unit));
        cell.append(el("small", "", item.label), line);
        rates.append(cell);
        this.cells[item.key] = { value, item: { ...item, digits: 1 } };
      }
      root.append(this.horizonBox, grid, rates);
    },
    apply() {
      const s = this.sample;
      if (s && s.k !== this.trend.key) {
        // A new run: start from the seed when it belongs to this run, else from nothing.
        if (this.seed && this.seed.k === s.k) this.trend.seed(this.seed);
        else this.trend.reset(s.k);
      }
      if (s && finite(s.t)) this.trend.push([s.t, s.tas ?? null, s.alt ?? null, s.hdg ?? null, s.climb ?? null]);
      for (const [key, cell] of Object.entries(this.cells)) {
        cell.value.textContent = formatValue(s?.[key], cell.item.digits);
        if (cell.path) {
          const d = this.trend.path(TREND_INDEX[key]);
          if (d) cell.path.setAttribute("d", d);
          else cell.path.removeAttribute("d");
        }
      }
      const motion = s?.m ?? 0;
      this.$el.dataset.motion = String(motion);
      this.tag.hidden = !MOTION_TAG[motion];
      this.tag.textContent = MOTION_TAG[motion] || "";
      this.drawHorizon();
    },
    drawHorizon() {
      const s = this.sample;
      drawHorizon(this.canvas, s?.roll, s?.pitch);
      this.canvas.setAttribute("aria-label", finite(s?.roll) && finite(s?.pitch)
        ? `Artificial horizon, roll ${formatValue(s.roll, 1)}°, pitch ${formatValue(s.pitch, 1)}°` : "Artificial horizon, no attitude data");
    },
  },
};

// Pure helpers, exported for tests (tests/js/fly_instruments.test.mjs).
export { formatValue, TrendBuffer };
