// Spearhead Fly tables: propulsion outputs and control-surface deflections.
//
// Input is fly_view.panel_data(): numbers and fixed labels only. Lift motors are listed as seen
// from above (FL · M3, FR · M1, RL · M2, RR · M4), then the pusher. "Command" is the firmware
// output normalized over the channel's PWM range; when an injected failure changes what a motor
// receives, the bar shows the delivered value and the text shows both. Thrust and RPM are
// estimates from the run's static curve, not measurements; an unavailable value is a dash, never 0.
// Surface rows are signed bars on a ±30° scale: aileron, elevator and rudder are the aerodynamic
// model's virtual inputs, with the run's measured deflection range shaded; the ruddervators are
// reconstructed (left = elevator + rudder, right = elevator − rudder) and are not servo positions.

const finite = (v) => typeof v === "number" && Number.isFinite(v);

// Help text behind each table's information button (static, so it is not sent with every update).
const RUDDERVATOR_NOTE = "Ruddervator positions are reconstructed from the simulated elevator and rudder inputs "
  + "using the aerodynamic surface mapping. Actual servo positions are not measured.";
const NOTES = {
  propulsion: "Lift motors as seen from above, nose up: front left (motor 3), front right (motor 1), rear left "
    + "(motor 2), rear right (motor 4), then the pusher. Command is the firmware output normalized over the run's PWM "
    + "range; after an injected failure the bar shows what the motor receives and the text shows requested → delivered. "
    + "PWM is the raw firmware output; \"No signal\" means the channel output is zero. Thrust and RPM are static "
    + "bench-curve estimates at the run's nominal pack voltage, not measurements; the simulation uses the same curve. "
    + "Pusher thrust and current are model estimates; pusher RPM is not recorded. Where the profile sets a pusher "
    + "output limit, 100 % command reaches only that fraction of the ESC range (Engineering view).",
  surfaces: "Aileron, elevator and rudder are the aerodynamic model's effective virtual inputs, in degrees, on a "
    + "scale of the proposed travel. The lighter band is the run's measured CFD deflection range; whether a sample is "
    + "covered also depends on angle of attack and speed, and the row is marked when the model holds or extrapolates. "
    + RUDDERVATOR_NOTE + " Mapping: left = elevator + rudder, right = elevator − rudder, trailing edge down positive "
    + "(Flight Dynamics information note 0002, AQ-09). The 3D view draws each surface up to the proposed travel; "
    + "larger values are marked.",
};
const clamp = (v, lo, hi) => Math.min(hi, Math.max(lo, v));

function fixed(value, digits) {
  if (!finite(value)) return "—";
  const text = value.toFixed(digits);
  return Number(text) === 0 ? (0).toFixed(digits) : text;
}

const MOTOR_LABELS = ["FL · M3", "FR · M1", "RL · M2", "RR · M4", "Pusher"];
const MOTOR_STATES = ["unavailable", "output", "no_signal", "failed", "absent"];
const SURFACE_LABELS = ["Aileron", "Elevator", "Rudder", "Ruddervator L", "Ruddervator R"];
const SURFACE_FLAGS = [null, "held", "extrapolated"];

// Compact payload (fly_view.table_payload) to the row objects used below.
function expandPayload(p) {
  if (!p || p.v !== 1) return { lift: [], pusher: null, surfaces: [], liftAbsent: false, details: {}, travel: 30, m: 0 };
  const motors = (p.M || []).map(([state, cmd, out, pwm, thrust, rpm], i) => ({
    label: MOTOR_LABELS[i], state: MOTOR_STATES[state] || "unavailable", cmd, out, pwm, thrust, rpm }));
  return {
    row: Boolean(p.r), liftAbsent: Boolean(p.a), m: p.m, travel: p.t,
    lift: motors.slice(0, 4), pusher: motors[4] || null,
    details: { current_a: p.P?.[0] ?? null, current_limit_a: p.P?.[1] ?? null, above_limit: Boolean(p.P?.[2]) },
    surfaces: (p.S || []).map(([deg, beyond, lo, hi, flag], i) => ({
      label: SURFACE_LABELS[i], deg, beyond: Boolean(beyond), measured: lo === null || hi === null ? null : [lo, hi],
      flag: SURFACE_FLAGS[flag] ?? null, reconstructed: i >= 3 })),
  };
}

// Text and bar for one motor row.
function motorCells(motor) {
  const state = motor?.state || "unavailable";
  if (state === "absent") return { command: "Not installed", bar: null, requested: null, pwm: "—", thrust: "—", rpm: "—", state };
  const cmd = motor.cmd, out = motor.out;
  const changed = finite(cmd) && finite(out) && Math.abs(cmd - out) >= 0.5;
  const command = !finite(cmd) && !finite(out) ? "—"
    : changed ? `${fixed(cmd, 0)}% → ${fixed(out, 0)}%` : `${fixed(finite(cmd) ? cmd : out, 0)}%`;
  return {
    command,
    bar: finite(out) ? clamp(out, 0, 100) : finite(cmd) ? clamp(cmd, 0, 100) : null,
    requested: changed ? clamp(cmd, 0, 100) : null,
    pwm: motor.pwm === 0 ? "No signal" : finite(motor.pwm) ? String(Math.round(motor.pwm)) : "—",
    thrust: finite(motor.thrust) ? `${fixed(motor.thrust, 1)} N` : "—",
    rpm: finite(motor.rpm) ? String(Math.round(motor.rpm)) : "—",
    state,
  };
}

// Marker position (%) on a symmetric scale; ``beyond`` when outside it.
function surfacePosition(deg, travel) {
  if (!finite(deg)) return null;
  return { left: clamp(50 + (deg * 50) / travel, 0, 100), beyond: Math.abs(deg) > travel + 1e-9 };
}

function el(tag, className, text) {
  const node = document.createElement(tag);
  if (className) node.className = className;
  if (text !== undefined) node.textContent = text;
  return node;
}

function infoButton(label, note) {
  const button = el("button", "fd-section-info", "i");
  button.type = "button";
  button.setAttribute("aria-label", label);
  button.setAttribute("aria-expanded", "false");
  button.addEventListener("click", () => {
    const open = note.hidden;
    note.hidden = !open;
    button.setAttribute("aria-expanded", String(open));
  });
  return button;
}

export default {
  template: "<div class='fd-lower'></div>",
  props: ["data"],
  mounted() {
    this.build();
    this.apply();
  },
  watch: {
    data() { this.apply(); },
  },
  methods: {
    build() {
      const root = this.$el;
      root.replaceChildren();
      // Propulsion
      const prop = el("section", "fd-prop");
      const head = el("h2", "", "Propulsion");
      this.propNote = el("p", "fd-section-note");
      this.propNote.hidden = true;
      this.current = el("small", "fd-h2-side");
      head.append(infoButton("About the propulsion table", this.propNote), this.current);
      const table = el("table", "fd-table fd-motors");
      const thead = el("thead");
      const hr = el("tr");
      for (const [text, title] of [["Motor", ""], ["Command", "Firmware output, % of the channel's PWM range"], ["PWM · µs", "Raw firmware output"],
        ["Est. thrust", "Static-curve estimate, not a measurement"], ["Est. RPM", "Static-curve estimate, not a measurement"]]) {
        const th = el("th", "", text);
        if (title) th.title = title;
        hr.append(th);
      }
      thead.append(hr);
      this.motorBody = el("tbody");
      this.motorRows = [];
      for (let i = 0; i < 5; i++) {
        const tr = el("tr");
        const name = el("td");
        const commandCell = el("td");
        const bar = el("div", "fd-bar");
        const text = el("span", "fd-bar-text");
        const rail = el("div", "fd-rail");
        const fill = el("i");
        const requested = el("b", "fd-rail-requested");
        rail.append(fill, requested);
        bar.append(text, rail);
        commandCell.append(bar);
        const pwm = el("td"), thrust = el("td"), rpm = el("td");
        tr.append(name, commandCell, pwm, thrust, rpm);
        this.motorBody.append(tr);
        this.motorRows.push({ tr, name, text, fill, requested, rail, pwm, thrust, rpm });
      }
      table.append(thead, this.motorBody);
      this.liftAbsent = el("p", "fd-table-foot");
      this.liftAbsent.hidden = true;
      prop.append(head, table, this.liftAbsent, this.propNote);
      // Control surfaces
      const surf = el("section", "fd-surf");
      const shead = el("h2", "", "Control surfaces");
      this.surfNote = el("p", "fd-section-note");
      this.surfNote.hidden = true;
      shead.append(infoButton("About the control surfaces", this.surfNote), el("small", "fd-h2-side", "Reconstructed V-tail"));
      const stable = el("table", "fd-table fd-surfaces");
      const sthead = el("thead");
      const shr = el("tr");
      shr.append(el("th", "", "Surface"));
      const scaleTh = el("th");
      const scale = el("span", "fd-scale");
      this.scaleLabels = [el("span", "", "−30°"), el("span", "", "0"), el("span", "", "+30°")];
      scale.append(...this.scaleLabels);
      scaleTh.append(scale);
      shr.append(scaleTh, el("th", "", "Angle"));
      sthead.append(shr);
      this.surfBody = el("tbody");
      this.surfRows = [];
      for (let i = 0; i < 5; i++) {
        const tr = el("tr");
        const name = el("td");
        const railCell = el("td");
        const rail = el("div", "fd-rail fd-signed");
        const band = el("span", "fd-measured");
        const marker = el("i");
        rail.append(band, marker);
        railCell.append(rail);
        const angle = el("td");
        tr.append(name, railCell, angle);
        this.surfBody.append(tr);
        this.surfRows.push({ tr, name, rail, band, marker, angle });
      }
      stable.append(sthead, this.surfBody);
      surf.append(shead, stable, this.surfNote);
      root.append(prop, surf);
      this.propNote.textContent = NOTES.propulsion;
      this.surfNote.textContent = NOTES.surfaces;
    },
    apply() {
      const data = expandPayload(this.data);
      const motors = [...(data.lift || []), data.pusher].filter(Boolean);
      const names = ["FL · M3", "FR · M1", "RL · M2", "RR · M4", "Pusher"];
      this.motorRows.forEach((row, i) => {
        const motor = motors[i] || { label: names[i], state: "unavailable" };
        const cells = motorCells(motor);
        row.name.textContent = motor.label || names[i];
        row.text.textContent = cells.command;
        row.fill.style.width = cells.bar === null ? "0%" : `${cells.bar}%`;
        row.rail.hidden = cells.bar === null;
        row.requested.hidden = cells.requested === null;
        if (cells.requested !== null) row.requested.style.left = `${cells.requested}%`;
        row.pwm.textContent = cells.pwm;
        row.thrust.textContent = cells.thrust;
        row.rpm.textContent = cells.rpm;
        row.rpm.title = i === 4 ? "Pusher RPM is not recorded" : "";
        row.tr.dataset.state = cells.state;
        row.tr.hidden = i < 4 && data.liftAbsent;
      });
      this.liftAbsent.hidden = !data.liftAbsent;
      this.liftAbsent.textContent = data.liftAbsent ? "No lift motors in this simulation." : "";
      const d = data.details || {};
      this.current.textContent = finite(d.current_a)
        ? `Pusher · ${fixed(d.current_a, 1)} A est.` + (finite(d.current_limit_a) ? ` · limit ${fixed(d.current_limit_a, 0)} A` : "")
        : "";
      this.current.classList.toggle("fd-warn-text", Boolean(d.above_limit));
      const travel = finite(data.travel) ? data.travel : 30;
      this.scaleLabels[0].textContent = `−${travel}°`;
      this.scaleLabels[2].textContent = `+${travel}°`;
      const surfaces = data.surfaces || [];
      this.surfRows.forEach((row, i) => {
        const s = surfaces[i] || {};
        row.name.textContent = s.label || "";
        const position = surfacePosition(s.deg, travel);
        row.marker.hidden = position === null;
        if (position) row.marker.style.left = `${position.left}%`;
        const measured = Array.isArray(s.measured) ? s.measured : null;
        row.band.hidden = !measured;
        if (measured) {
          const lo = clamp(50 + (measured[0] * 50) / travel, 0, 100), hi = clamp(50 + (measured[1] * 50) / travel, 0, 100);
          row.band.style.left = `${lo}%`;
          row.band.style.width = `${Math.max(0, hi - lo)}%`;
        }
        row.angle.textContent = finite(s.deg) ? `${fixed(s.deg, 1)}°` : "—";
        row.tr.dataset.beyond = String(Boolean(position?.beyond));
        row.tr.dataset.flag = s.flag || "";
        row.tr.dataset.reconstructed = String(Boolean(s.reconstructed));
        const notes = [];
        if (measured) notes.push(`Measured CFD range ${fixed(measured[0], 0)}…${fixed(measured[1], 0)}° (coverage also depends on α and speed)`);
        if (s.flag) notes.push(`This sample: ${s.flag} beyond measured data`);
        if (position?.beyond) notes.push(`Beyond the proposed ±${travel}° travel; the 3D view draws it at the limit`);
        if (s.reconstructed) notes.push("Reconstructed from elevator and rudder; not a servo position");
        row.tr.title = notes.join(" · ");
      });
      this.$el.dataset.motion = String(data.m ?? 0);
    },
  },
};

// Pure helpers, exported for tests (tests/js/fly_tables.test.mjs).
export { motorCells, surfacePosition, fixed, expandPayload, RUDDERVATOR_NOTE };
