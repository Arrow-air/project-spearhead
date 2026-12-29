"""Fly view: a small numeric adapter from FDM truth to the browser airframe viewer.

The browser renders the PT1.5 GLB (``assets/models``) with WebGL 2. The server only
sends the numbers below, built from the page's existing authorized snapshot. Nothing
here reads logs, keeps flight state or changes the simulation.

Viewer sample schema (``SAMPLE_VERSION`` 1). Every value is a number, a list of
numbers, a boolean or ``None``; no user-controlled strings reach the browser.

=========  ==================================================================
``v``      schema version
``k``      page-local run key; a new key resets the browser motion buffer
``t``      simulation time of the truth row, s
``m``      motion state, see ``MOTION``; only ``live`` animates
``q``      FDM attitude as a viewer-frame quaternion ``[w, x, y, z]``, or ``None``
``lift``   effective lift commands FR, RR, RL, FL (ArduPilot motors 1, 4, 2, 3),
           0..1 over the channel PWM range, after any injected failure; ``None``
           when the run has no lift motors or the row has no per-motor command
``push``   effective pusher command 0..1, or ``None``
``da``     virtual aileron command, rad (positive: positive rolling moment)
``de``     virtual elevator command, rad (positive: trailing edge down, nose down)
``dr``     virtual rudder command, rad (positive: nose-right yawing moment)
=========  ==================================================================

``da``, ``de`` and ``dr`` are the effective FDM control inputs. The browser draws the ailerons
as +da (left) and -da (right) and reconstructs the ruddervators with the Aero team's surface
mapping (Flight Dynamics information note 0002, AQ-09): left = de + dr, right = de - dr,
trailing edge down positive. These are reconstructed aerodynamic surface deflections, not
measured servo positions or ArduPilot mixer outputs.

Viewer frame: metres, +X right, +Y up, +Z aft (the GLB frame). FRD body
``(x, y, z)`` maps to ``(y, -z, -x)`` and NED to ``(east, -down, -north)``. The
same proper rotation P maps both, so the viewer rotation is ``P R_nb P^T``. At zero
attitude the nose points north (-Z); positive roll lowers the right wing,
positive pitch raises the nose and +90 deg yaw points the nose east (+X).
"""

from __future__ import annotations

from functools import lru_cache
import hashlib
import math
from pathlib import Path

SAMPLE_VERSION = 1
MOTION = {"live": 1, "held": 2, "stale": 3, "recorded": 4, "frozen": 5}

ASSETS = Path(__file__).with_name("assets")
MODEL_FILE = ASSETS / "models" / "spearhead-pt15-v2.glb"
MODEL_SHA256 = "a70fe39e880a7a2be8c4174352a522603267502b4f617566f3eaf5e8c48107f3"
# The digest in the URL lets browsers cache the model until the file changes.
MODEL_URL = f"/flight-deck-assets/models/spearhead-pt15-v2.glb?v={MODEL_SHA256[:12]}"
PROPULSION_DATA = Path(__file__).resolve().parents[2] / "data" / "propulsion"

# FDM lift order with ArduPilot motor numbers and GLB propeller nodes.
LIFT_MOTORS = (("FR", 1, "M1_FR_prop"), ("RR", 4, "M4_RR_prop"),
               ("RL", 2, "M2_RL_prop"), ("FL", 3, "M3_FL_prop"))
LIFT_LOCATIONS = {"FR": "Front right", "RR": "Rear right", "RL": "Rear left", "FL": "Front left"}
# Default lift channels when a recording lacks its channel table (SERVO5..8 = motors 1..4).
DEFAULT_LIFT_CHANNELS = (5, 8, 6, 7)
# Spatial order of the propulsion strip: front row, then rear row, as seen from above.
LIFT_DISPLAY_ORDER = (3, 0, 2, 1)
# Viewer camera target in GLB coordinates: the approved render's airframe centre.
CAMERA_TARGET_GLB = (0.0, -0.02, 0.28)

VISUAL_REFERENCE = (
    "3D model: preliminary visual reconstruction of the PT1.5 hardware (not to scale for "
    "clearances). Lift: 4 × MAD V8013 PRO 150KV · FLUXER PRO 26×7.8 · MAD AMPX 80A V2.0 "
    "DroneCAN. Pusher: Hobbywing Platinum FW 5230 190KV · wooden 20×12 · MAD AMPX 80A V2.0 · "
    "separate pusher battery. Pixhawk 6C · ArduPlane. Mounts, skids, hinges, rotor heights "
    "and colours are visual estimates.")


def body_to_viewer(vector):
    """FRD body or NED vector to the viewer frame (right/east, up, aft/south)."""
    x, y, z = vector
    return (y, -z, -x)


def viewer_quaternion(roll, pitch, yaw):
    """Viewer-frame rotation quaternion ``(w, x, y, z)`` for ZYX Euler angles in radians.

    Returns ``None`` for missing or non-finite angles. ``w`` is kept non-negative so
    neighbouring samples across 359/1 deg or +/-180 deg stay close; the browser still
    takes the shortest path.
    """
    angles = (roll, pitch, yaw)
    if not all(isinstance(a, (int, float)) and math.isfinite(a) for a in angles):
        return None
    cr, sr = math.cos(roll/2), math.sin(roll/2)
    cp, sp = math.cos(pitch/2), math.sin(pitch/2)
    cy, sy = math.cos(yaw/2), math.sin(yaw/2)
    w = cr*cp*cy + sr*sp*sy
    x = sr*cp*cy - cr*sp*sy
    y = cr*sp*cy + sr*cp*sy
    z = cr*cp*sy - sr*sp*cy
    # Conjugation by P maps the rotation axis with P; w is unchanged.
    q = (w, *body_to_viewer((x, y, z)))
    if q[0] < 0:
        q = tuple(-c for c in q)
    norm = math.sqrt(sum(c*c for c in q))
    return tuple(c/norm for c in q)


def rotate(q, vector):
    """Rotate a viewer-frame vector by quaternion ``q`` (test and documentation helper)."""
    w, x, y, z = q
    vx, vy, vz = vector
    # t = 2 q_v × v; v' = v + w t + q_v × t
    tx, ty, tz = 2*(y*vz - z*vy), 2*(z*vx - x*vz), 2*(x*vy - y*vx)
    return (vx + w*tx + (y*tz - z*ty), vy + w*ty + (z*tx - x*tz), vz + w*tz + (x*ty - y*tx))


def _finite(value):
    return isinstance(value, (int, float)) and not isinstance(value, bool) and math.isfinite(value)


def _fraction_list(values, count=4):
    if not isinstance(values, (list, tuple)) or len(values) != count or not all(_finite(v) for v in values):
        return None
    return [round(min(1., max(0., float(v))), 4) for v in values]


def motion_state(view):
    """Whether the displayed row is a live moving sample or a frame to hold still."""
    if view.get("frozen"):
        return "frozen"       # View in Fly from Analyze: one selected sample of a saved recording
    if not view.get("active") or view.get("finishing"):
        return "recorded"     # a finishing run shows its last sample while the recording is saved
    if view.get("stale_truth") or view.get("error"):
        return "stale"
    if (view.get("truth") or {}).get("hold"):
        return "held"
    return "live"


def fly_sample(view, key):
    """Viewer sample for the snapshot's truth row, or ``None`` before the first row."""
    row = view.get("truth")
    if row is None:
        return None
    state = row.get("state") or ()
    q = viewer_quaternion(*state[6:9]) if len(state) >= 9 else None
    control = row.get("control") or {}
    t = row.get("time_s")
    push = control.get("throttle")
    da, de, dr = control.get("da"), control.get("de"), control.get("dr")
    return {"v": SAMPLE_VERSION, "k": int(key),
            "t": round(float(t), 4) if _finite(t) else None,
            "m": MOTION[motion_state(view)],
            "q": None if q is None else [round(c, 6) for c in q],
            "lift": _fraction_list(control.get("lift_motor_throttles")),
            "push": round(min(1., max(0., float(push))), 4) if _finite(push) else None,
            "da": round(float(da), 5) if _finite(da) else None,
            "de": round(float(de), 5) if _finite(de) else None,
            "dr": round(float(dr), 5) if _finite(dr) else None}


# Proposed geometric travel of every control surface (information note 0002, 11 October). The
# 3D view draws a reconstructed deflection no further; the strip shows the full value.
SURFACE_TRAVEL_DEG = 30.
RUDDERVATOR_NOTE = ("Ruddervator positions are reconstructed from the simulated elevator and rudder inputs "
                    "using the aerodynamic surface mapping. Actual servo positions are not measured.")


def ruddervator_deflections(de, dr):
    """Reconstructed left/right ruddervator deflections (same unit as the inputs), or None."""
    if not (_finite(de) and _finite(dr)):
        return None
    return de + dr, de - dr


def body_vector(value):
    """``value`` when it is three finite numbers (body x, y, z in metres), else ``None``."""
    try:
        valid = isinstance(value, (list, tuple)) and len(value) == 3 and all(_finite(c) for c in value)
    except OverflowError:   # an integer too large for a float
        valid = False
    return value if valid else None


def viewer_config(aircraft):
    """Static per-run viewer geometry: CG and camera target in viewer coordinates."""
    recorded_cg = body_vector((aircraft or {}).get("cg_body_xyz_m"))
    cg = (0., 0., 0.) if recorded_cg is None else recorded_cg
    # Lift reaction torque +1 (about body z, down) spins the rotor about viewer +Y (up).
    return {"cg": [round(c, 4) for c in body_to_viewer(cg)], "target": list(CAMERA_TARGET_GLB),
            "liftSpin": [1, -1, 1, -1], "cgKnown": recorded_cg is not None}


def _text(value, digits, unit=""):
    if not _finite(value):
        return "—"
    if abs(value) < .5*10**-digits:
        value = 0.
    return f"{value:.{digits}f}{unit}"


def _lift_channels(manifest):
    channels = ((manifest or {}).get("config") or {}).get("channels") or {}
    lift = channels.get("lift")
    if lift is None:
        return None if channels else DEFAULT_LIFT_CHANNELS
    numbers = tuple(item.get("number") for item in lift if isinstance(item, dict))
    return numbers if len(numbers) == 4 and all(isinstance(n, int) for n in numbers) else None


def recorded_aircraft(manifest):
    """The aircraft metadata of a manifest; ``{}`` when it is missing or not a mapping."""
    aircraft = (manifest or {}).get("aircraft")
    return aircraft if isinstance(aircraft, dict) else {}


def _lift_curve(aircraft, rho=None):
    """The run's static lift curve and nominal voltage, if this server holds that file.

    A run in an atmosphere names its lift model; the curve is that model at the row's recorded air
    density. An older run names a bench curve, valid at the one density it was flown at.
    """
    from ..propulsion import load_static_performance
    path, voltage = (aircraft or {}).get("lift_performance_path"), (aircraft or {}).get("battery_voltage_v")
    model = (aircraft or {}).get("lift_performance_model")
    if isinstance(model, dict) and isinstance(model.get("path"), str) and _finite(voltage) and _finite(rho):
        from ..lift_motor import load_density_performance
        local = PROPULSION_DATA / Path(model["path"]).name
        try:
            if _file_sha256(str(local), local.stat().st_mtime_ns) != model.get("sha256"):
                return None, None   # not the data this run was flown with
            return load_density_performance(local).at(rho), float(voltage)
        except (OSError, ValueError):
            return None, None
    if not isinstance(path, str) or not path.endswith(".csv") or not _finite(voltage):
        return None, None
    local = PROPULSION_DATA / Path(path).name
    if not local.is_file():
        return None, None
    try:
        return load_static_performance(local), float(voltage)
    except (OSError, ValueError):
        return None, None


@lru_cache(maxsize=8)
def _file_sha256(path, modified_ns):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def _rounded(value, digits):
    return round(float(value), digits) if _finite(value) else None


def propulsion_readout(view):
    """Text for the propulsion and controls strip, from one truth row and its manifest."""
    row = view.get("truth") or {}
    manifest = view.get("manifest") or {}
    aircraft = recorded_aircraft(manifest)
    control = row.get("control") or {}
    commanded = row.get("commanded_control") or control
    pwm = row.get("pwm") or []
    failure = (manifest.get("failure") or {}).get("kind", "")
    channels = _lift_channels(manifest)
    delivered = _fraction_list(control.get("lift_motor_throttles"))
    requested = _fraction_list(commanded.get("lift_motor_throttles"))
    curve, voltage = _lift_curve(aircraft, row.get("air_density_kg_m3")) if delivered else (None, None)
    samples = None
    if curve is not None:
        try:
            samples = curve.lookup_many(voltage, delivered)
        except ValueError:
            samples = None
    lift = []
    for index in LIFT_DISPLAY_ORDER:
        location, motor, _ = LIFT_MOTORS[index]
        item = {"location": location, "label": f"{LIFT_LOCATIONS[location]} · M{motor}", "short": f"{location} · M{motor}",
                "pwm": "—", "command": "—", "thrust": "—", "rpm": "—", "state": "unavailable",
                "cmd": None, "out": None, "pwm_us": None, "thrust_n": None, "rpm_value": None}
        if channels is None:
            item["state"] = "absent"
        elif row:
            number = channels[index]
            raw = pwm[number-1] if len(pwm) >= number else None
            if raw == 0:
                item.update(pwm="No PWM signal", state="no_signal", pwm_us=0)
            elif _finite(raw):
                item.update(pwm=f"{raw:.0f} µs", state="output", pwm_us=int(round(raw)))
            if requested is not None:
                item["command"] = _text(100*requested[index], 0, " %")
                item["cmd"] = round(100*requested[index], 1)
            if delivered is not None:
                item["out"] = round(100*delivered[index], 1)
            if delivered is not None and requested is not None and delivered[index] < requested[index]:
                item["state"] = "failed"
            if samples is not None:
                item["thrust"] = _text(samples[index]["thrust_n"], 1, " N")
                item["rpm"] = _text(samples[index]["rpm"], 0)
                item["thrust_n"] = _rounded(samples[index]["thrust_n"], 1)
                item["rpm_value"] = _rounded(samples[index]["rpm"], 0)
        lift.append(item)
    pusher_row = row.get("pusher") or {}
    pusher = {"command": "—", "thrust": "—", "current": "—", "rpm": "—", "state": "unavailable",
              "cmd": None, "out": None, "pwm_us": None, "thrust_n": None, "current_a": None}
    throttle_requested, throttle_delivered = commanded.get("throttle"), control.get("throttle")
    if _finite(throttle_requested):
        pusher.update(command=_text(100*throttle_requested, 0, " %"), state="output",
                      cmd=round(100*min(1., max(0., throttle_requested)), 1))
        if _finite(throttle_delivered) and throttle_delivered < throttle_requested:
            pusher["state"] = "failed"
    if _finite(throttle_delivered):
        pusher["out"] = round(100*min(1., max(0., throttle_delivered)), 1)
    if aircraft.get("pusher_installed") is False:
        pusher["state"] = "absent"
    pusher["thrust"] = _text(pusher_row.get("thrust_n"), 1, " N")
    pusher["current"] = _text(pusher_row.get("current_a"), 1, " A")
    pusher["rpm"] = _text(pusher_row.get("rpm"), 0)
    pusher["thrust_n"] = _rounded(pusher_row.get("thrust_n"), 1)
    pusher["current_a"] = _rounded(pusher_row.get("current_a"), 1)
    pusher_channel = (((manifest.get("config") or {}).get("channels") or {}).get("pusher") or {}).get("number", 3)
    raw = pwm[pusher_channel-1] if isinstance(pusher_channel, int) and len(pwm) >= pusher_channel else None
    pusher["pwm"] = "No PWM signal" if raw == 0 else f"{raw:.0f} µs" if _finite(raw) else "—"
    pusher["pwm_us"] = 0 if raw == 0 else int(round(raw)) if _finite(raw) else None
    surfaces = {key: _text(math.degrees(control[key]) if _finite(control.get(key)) else None, 1, "°")
                for key in ("da", "de", "dr")}
    ruddervators = ruddervator_deflections(control.get("de"), control.get("dr"))
    for key, value in zip(("left", "right"), ruddervators or (None, None)):
        degrees = None if value is None else math.degrees(value)
        text = _text(degrees, 1, "°")
        if degrees is not None and abs(degrees) > SURFACE_TRAVEL_DEG + 1e-9:
            text += f" · drawn at {math.copysign(SURFACE_TRAVEL_DEG, degrees):+.0f}°"
        surfaces["rv_" + key] = text
    return {"lift": lift, "pusher": pusher, "surfaces": surfaces,
            "failure": failure if row.get("failure_active") else "",
            "curve": curve is not None, "voltage": voltage}


def pusher_details(view):
    """Requested, delivered and output-limited pusher throttle, from the row and its manifest.

    ``control.throttle`` is the commanded pusher throttle (0..1 over the channel's PWM range,
    after any injected failure); ``commanded_control.throttle`` is the request before a failure.
    Where the run's profile records an output limit (the pusher servo endpoint), the ESC sees
    ``throttle × output_limit``; the limit is applied once, here for display only, exactly as the
    simulation applies it. Electrical duty equals that limited throttle only when the profile has
    no ESC throttle-duty map; with a map, and for the solver's current and power limits, the
    effective duty is not recorded and is shown as unavailable.
    """
    row = view.get("truth") or {}
    aircraft = recorded_aircraft(view.get("manifest"))
    estimate = aircraft.get("pusher_estimate") if isinstance(aircraft.get("pusher_estimate"), dict) else {}
    control = row.get("control") or {}
    requested = (row.get("commanded_control") or control).get("throttle")
    delivered = control.get("throttle")
    limit = estimate.get("output_limit")
    limit = float(limit) if _finite(limit) and 0 < limit <= 1 else None
    pusher_row = row.get("pusher") or {}
    details = {"installed": aircraft.get("pusher_installed"),
               "requested_pct": _rounded(100*requested, 2) if _finite(requested) else None,
               "delivered_pct": _rounded(100*delivered, 2) if _finite(delivered) else None,
               "output_limit_pct": _rounded(100*limit, 2) if limit is not None else None,
               "limited_pct": _rounded(100*delivered*limit, 2) if limit is not None and _finite(delivered) else None,
               "duty_pct": None, "duty_note": "",
               "current_a": _rounded(pusher_row.get("current_a"), 2),
               "thrust_n": _rounded(pusher_row.get("thrust_n"), 2),
               "current_limit_a": _rounded(pusher_row.get("sustainable_current_a"), 1),
               "current_limit_label": pusher_row.get("current_limit_label") if isinstance(pusher_row.get("current_limit_label"), str) else "",
               "above_limit": bool(pusher_row.get("above_sustainable_current"))}
    if "output_limit" not in estimate:
        details["duty_note"] = "This recording does not state a pusher output limit or ESC map."
    elif estimate.get("throttle_duty_map") is None:
        details["duty_pct"] = details["limited_pct"]
        details["duty_note"] = ("Requested electrical duty equals the limited throttle (no ESC throttle-duty map); the "
                                "solver may deliver less at its current or power limit, which is not recorded.")
    else:
        details["duty_note"] = "This ESC maps throttle to duty nonlinearly; the effective duty is not recorded."
    return details


SURFACE_ROWS = (("da", "Aileron", "aileron"), ("de", "Elevator", "elevator"), ("dr", "Rudder", "rudder"),
                ("rv_left", "Ruddervator L", None), ("rv_right", "Ruddervator R", None))


def surface_rows(view):
    """Signed deflections in degrees for the control-surface table.

    Aileron, elevator and rudder are the effective virtual inputs of the aerodynamic model, with
    the run's measured deflection range (outer bound of the CFD data; the row flags whether the
    current alpha and speed are covered) and the row's held/extrapolated flags. Ruddervators are
    reconstructed (left = de + dr, right = de − dr) and have no coverage of their own.
    """
    row = view.get("truth") or {}
    control = row.get("control") or {}
    aircraft = recorded_aircraft(view.get("manifest"))
    measured = (((row.get("control_coverage") or {}).get("coverage"))
                or ((aircraft.get("control_data") or {}).get("coverage")) or {})
    flags = row.get("control_coverage") or {}
    ruddervators = ruddervator_deflections(control.get("de"), control.get("dr")) or (None, None)
    values = {"da": control.get("da"), "de": control.get("de"), "dr": control.get("dr"),
              "rv_left": ruddervators[0], "rv_right": ruddervators[1]}
    rows = []
    for key, label, surface in SURFACE_ROWS:
        degrees = math.degrees(values[key]) if _finite(values[key]) else None
        bounds = ((measured.get(surface) or {}).get("deflection_deg") if surface else None)
        bounds = [float(b) for b in bounds] if (isinstance(bounds, (list, tuple)) and len(bounds) == 2
                                                 and all(_finite(b) for b in bounds) and bounds[0] < bounds[1]) else None
        flag = ("extrapolated" if surface in (flags.get("extrapolated_surfaces") or ()) else
                "held" if surface in (flags.get("held_surfaces") or ()) else None) if surface else None
        rows.append({"key": key, "label": label, "deg": None if degrees is None else round(degrees, 1),
                     "beyond": degrees is not None and abs(degrees) > SURFACE_TRAVEL_DEG + 1e-9,
                     "measured": bounds, "flag": flag, "reconstructed": surface is None})
    return rows


PANEL_INTERVAL_S = .25   # tables and engineering text: at most four numerical updates a second


def panel_stamp(view, mode):
    """What the tables and engineering text depend on, besides the clock.

    The row time and the lifecycle (motion state, session status, active, error) are separate
    parts: a stream that goes stale, recovers, finishes, stops or fails changes the lifecycle
    while the last row, and so its time, stays the same.
    """
    row = view.get("truth")
    return (view.get("run_id"), None if row is None else row.get("time_s"), view.get("manifest") is None, mode,
            motion_state(view), view.get("status"), bool(view.get("active")), bool(view.get("error")))


def panels_due(stamp, last, now, *, active, failure):
    """Whether to rebuild the tables and engineering text.

    ``last`` is ``[stamp, wall time, failure flag]`` of the previous rebuild. Nothing changed:
    no. During an active flight a new row alone waits ``PANEL_INTERVAL_S`` (the numerical update
    limit); a new run, a view switch, a lifecycle change or an injected failure is shown at once.
    """
    previous = last[0]
    if previous == stamp:
        return False
    only_numbers = (len(previous) == len(stamp) and stamp[0] == previous[0] and stamp[2:] == previous[2:]
                    and failure == last[2])
    return not (active and only_numbers and now - last[1] < PANEL_INTERVAL_S)


def panel_data(view):
    """Numbers and fixed labels for the propulsion and control-surface tables (FlyTables)."""
    readout = propulsion_readout(view)
    row = view.get("truth")

    def motor(item, label):
        return {"label": label, "state": item["state"], "cmd": item["cmd"], "out": item["out"], "pwm": item["pwm_us"],
                "thrust": item.get("thrust_n"), "rpm": item.get("rpm_value")}
    lift = [motor(item, item["short"]) for item in readout["lift"]]
    pusher = motor(readout["pusher"], "Pusher")
    pusher["current"] = readout["pusher"]["current_a"]
    details = pusher_details(view)
    # Only numbers and short fixed labels: this is sent up to four times a second.
    return {"v": 1, "row": row is not None, "lift": lift, "pusher": pusher,
            "liftAbsent": row is not None and all(item["state"] == "absent" for item in readout["lift"]),
            "curve": readout["curve"], "failure": readout["failure"],
            "details": {key: details[key] for key in ("current_a", "current_limit_a", "above_limit")},
            "surfaces": surface_rows(view), "travel": SURFACE_TRAVEL_DEG, "m": MOTION[motion_state(view)]}


MOTOR_STATES = ("unavailable", "output", "no_signal", "failed", "absent")
SURFACE_FLAGS = (None, "held", "extrapolated")


def table_payload(data):
    """``panel_data`` in the compact form sent to the browser (labels are fixed in fly_tables.js).

    ``M``: five motors (FL, FR, RL, RR, pusher) as [state, command %, delivered %, PWM µs, thrust N,
    RPM]; ``P``: pusher [current A, current limit A, above limit]; ``S``: five surfaces (aileron,
    elevator, rudder, ruddervator L, R) as [deg, beyond travel, measured low, measured high, flag].
    States and flags are indices into MOTOR_STATES and SURFACE_FLAGS; None stays None.
    """
    def motor(m):
        return [MOTOR_STATES.index(m["state"]), m["cmd"], m["out"], m["pwm"], m["thrust"], m["rpm"]]
    surfaces = [[s["deg"], int(s["beyond"]), *(s["measured"] or (None, None)), SURFACE_FLAGS.index(s["flag"])]
                for s in data["surfaces"]]
    details = data["details"]
    return {"v": 1, "r": int(data["row"]), "a": int(data["liftAbsent"]), "m": data["m"], "t": data["travel"],
            "M": [motor(m) for m in data["lift"]] + [motor(data["pusher"])],
            "P": [details["current_a"], details["current_limit_a"], int(details["above_limit"])], "S": surfaces}


def instrument_sample(view, key):
    """Numbers for the instrument column (FlyInstruments): FDM truth in display units.

    ``tas`` is the recorded true airspeed only; heading is 0..360 degrees; climb is the earth-axis
    vertical speed, positive up. Missing values are None (shown as a dash and a gap in trends).
    """
    from .flight_values import earth_velocity
    row = view.get("truth")
    if row is None:
        return None
    state = row.get("state") or ()
    finite = len(state) >= 12 and all(_finite(v) for v in state[:12])
    ned = earth_velocity(state) if finite else None
    tas = row.get("true_airspeed_m_s")
    t = row.get("time_s")

    def degrees(value, digits=2):
        return round(math.degrees(value), digits) if finite else None
    return {"v": SAMPLE_VERSION, "k": int(key), "t": round(float(t), 3) if _finite(t) else None,
            "m": MOTION[motion_state(view)],
            "roll": degrees(state[6]) if finite else None, "pitch": degrees(state[7]) if finite else None,
            "hdg": round(math.degrees(state[8]) % 360, 2) if finite else None,
            "tas": round(float(tas), 3) if _finite(tas) else None,
            "alt": round(-float(state[2]), 3) if finite else None,
            "climb": round(-ned[2], 3) if ned is not None else None,
            "p": degrees(state[9]) if finite else None, "q": degrees(state[10]) if finite else None,
            "r": degrees(state[11]) if finite else None}


TREND_SECONDS = 10.
TREND_STEP_S = .2


def instrument_seed(view, key):
    """Recorded history for the trend charts when a run is first shown: up to the last 10 s.

    Rows are ``[t, tas, alt, hdg, climb]`` every 0.2 s from the page's existing display history
    (no extra server work); live samples then extend the browser's bounded buffer.
    """
    from .flight_values import air_value, earth_velocity
    history = view.get("history") or ()
    if not history:
        return {"k": int(key), "rows": []}
    end = history[-1].get("time_s")
    if not _finite(end):
        return {"k": int(key), "rows": []}
    rows, last = [], None
    for item in history:
        t = item.get("time_s")
        if not _finite(t) or t < end - TREND_SECONDS - 1e-9 or (last is not None and t - last < TREND_STEP_S - 1e-6):
            continue
        state = item.get("state") or ()
        if len(state) < 12 or not all(_finite(v) for v in state[:12]):
            rows.append([round(t, 3), None, None, None, None])
        else:
            ned = earth_velocity(state)
            rows.append([round(t, 3), _rounded(air_value(item, 0), 3), round(-state[2], 3),
                         round(math.degrees(state[8]) % 360, 2), None if ned is None else round(-ned[2], 3)])
        last = t
    return {"k": int(key), "rows": rows}


# Engineering view: (key, label, unit, explanation). Values come from engineering_values().
ENGINEERING_ITEMS = (
    ("alpha", "Angle of attack", "°", "Recorded angle of attack; hidden below 1 m/s true airspeed"),
    ("beta", "Sideslip", "°", "Recorded sideslip angle; hidden below 1 m/s true airspeed"),
    ("tas", "True airspeed", "m/s", "Recorded air-relative speed (wind removed by the FDM)"),
    ("eas", "Equivalent airspeed", "m/s", "True airspeed × √(air density / 1.225): what the pitot pressure means to the firmware"),
    ("groundspeed", "Groundspeed", "m/s", "Horizontal earth-relative speed"),
    ("inertial", "Inertial speed", "m/s", "Magnitude of the 3-D inertial velocity; the hover acceptance speed"),
    ("roll", "Roll", "°", "FDM truth"),
    ("pitch", "Pitch", "°", "FDM truth"),
    ("heading", "Heading", "°", "FDM truth, 0–360°"),
    ("fw_roll", "Firmware roll", "°", "ArduPilot's own attitude estimate"),
    ("fw_pitch", "Firmware pitch", "°", "ArduPilot's own attitude estimate (pitch display trim removed)"),
    ("fw_heading", "Firmware heading", "°", "ArduPilot's own heading estimate"),
    ("d_roll", "Roll · FDM − firmware", "°", "Difference between FDM truth and the firmware estimate"),
    ("d_pitch", "Pitch · FDM − firmware", "°", "Difference between FDM truth and the firmware estimate"),
    ("d_heading", "Heading · FDM − firmware", "°", "Difference, wrapped to ±180°"),
    ("rates", "p · q · r", "°/s", "Body roll, pitch and yaw rates, FDM truth"),
    ("pusher_cmd", "Pusher requested / delivered", "%", "Commanded throttle before / after any injected failure"),
    ("output_limit", "Pusher output limit", "%", "Fraction of the ESC range at 100 % command (pusher servo endpoint)"),
    ("limited", "Pusher limited throttle", "%", "Delivered throttle × output limit: what the ESC receives"),
    ("duty", "Pusher requested duty", "%", "Electrical duty requested from the motor model"),
    ("pusher_current", "Pusher current", "A", "Model estimate"),
    ("pusher_thrust", "Pusher thrust", "N", "Model estimate"),
    ("density", "Air density", "kg/m³", "At the aircraft, from the flight's atmosphere"),
    ("amsl", "Altitude above sea level", "m", "Airfield elevation + height above the airfield"),
    ("wind", "Wind", "m/s", "Steady wind and gust at the aircraft, horizontal speed and the direction it blows from"),
    ("pack", "Lift pack", "V / A", "Simulated lift battery voltage and current"),
    ("coverage", "Aero coverage", "", "Whether this sample's control inputs lie within the measured aerodynamic data"),
    ("tail", "Tail −2° increment", "", "How the tail correction is obtained here: CFD cases cover 17–28 m/s and small angles of attack"),
)


def _deg_text(value, digits=1):
    return _text(value, digits) if _finite(value) else "—"


def engineering_values(view):
    """Text for each ENGINEERING_ITEMS key from one snapshot; '—' when unavailable."""
    from .flight_values import speed_values
    values = dict.fromkeys((key for key, *_ in ENGINEERING_ITEMS), "—")
    row = view.get("truth")
    if row is None:
        return values
    state = row.get("state") or ()
    finite = len(state) >= 12 and all(_finite(v) for v in state[:12])
    speeds = speed_values(row)
    tas = speeds["true_airspeed"]
    if tas is not None and tas >= 1:
        values["alpha"], values["beta"] = _deg_text(row.get("alpha_deg"), 2), _deg_text(row.get("beta_deg"), 2)
    values["tas"] = _text(tas, 2)
    values["eas"] = _text(row.get("equivalent_airspeed_m_s"), 2)
    values["density"] = _text(row.get("air_density_kg_m3"), 4)
    elevation = ((view.get("manifest") or {}).get("atmosphere") or {}).get("elevation_m")
    if finite and _finite(elevation):
        values["amsl"] = _text(elevation-state[2], 1)
    values["groundspeed"] = _text(speeds["groundspeed"], 2)
    values["inertial"] = _text(speeds["inertial_speed"], 2)
    fdm = None
    if finite:
        fdm = (math.degrees(state[6]), math.degrees(state[7]), math.degrees(state[8]) % 360)
        values["roll"], values["pitch"], values["heading"] = _text(fdm[0], 2), _text(fdm[1], 2), _text(fdm[2], 1)
        values["rates"] = " · ".join(_text(math.degrees(v), 1) for v in state[9:12])
    estimate = view.get("estimate") or {}
    fw = [estimate.get(k) for k in ("roll_deg", "pitch_deg", "heading_deg")]
    if all(_finite(v) for v in fw):
        values["fw_roll"], values["fw_pitch"], values["fw_heading"] = _text(fw[0], 2), _text(fw[1], 2), _text(fw[2] % 360, 1)
        if fdm is not None:
            values["d_roll"], values["d_pitch"] = _text(fdm[0]-fw[0], 2), _text(fdm[1]-fw[1], 2)
            values["d_heading"] = _text((fdm[2]-fw[2]+180) % 360 - 180, 1)
    details = pusher_details(view)
    if details["installed"] is False:
        values["pusher_cmd"] = "not installed"
    elif details["requested_pct"] is not None or details["delivered_pct"] is not None:
        values["pusher_cmd"] = f"{_text(details['requested_pct'], 1)} / {_text(details['delivered_pct'], 1)}"
    values["output_limit"] = _text(details["output_limit_pct"], 1) if details["output_limit_pct"] is not None else "not recorded"
    values["limited"] = _text(details["limited_pct"], 1)
    values["duty"] = _text(details["duty_pct"], 1) if details["duty_pct"] is not None else "not recorded"
    values["pusher_current"] = _text(details["current_a"], 1)
    values["pusher_thrust"] = _text(details["thrust_n"], 1)
    wind = row.get("wind_ned_m_s")
    if isinstance(wind, (list, tuple)) and len(wind) >= 2 and all(_finite(v) for v in wind[:2]):
        speed = math.hypot(wind[0], wind[1])
        values["wind"] = _text(speed, 1) + (f" from {math.degrees(math.atan2(-wind[1], -wind[0])) % 360:.0f}°" if speed > .05 else "")
    elif "wind_ned_m_s" in row and row["wind_ned_m_s"] is None:
        values["wind"] = "none set"    # the run has no wind model
    battery = (row.get("sensor") or {}).get("battery") or {}
    if _finite(battery.get("voltage")):
        values["pack"] = f"{_text(battery['voltage'], 1)} / {_text(battery.get('current'), 0)}"
    tail = row.get("tail_increment_coverage")
    if isinstance(tail, (list, tuple)) and len(tail) == 2 and isinstance(tail[0], str) and isinstance(tail[1], (list, tuple)):
        values["tail"] = "held: " + ", ".join(map(str, tail[1])) if tail[0] == "held" else tail[0]
    coverage = row.get("control_coverage")
    if isinstance(coverage, dict) and "within_measured_coverage" in coverage:
        outside = sorted(set(coverage.get("extrapolated_surfaces") or ()) | set(coverage.get("held_surfaces") or ()))
        values["coverage"] = ("within measured data" if coverage["within_measured_coverage"] else
                              "outside: " + ", ".join(outside) if outside else "outside measured data")
    return values


# The PT1.5 hardware the 3D model depicts (visual reference), as comparable numbers. A motor
# family is a manufacturer token and a model token; both must appear as whole words, so a
# neighbouring model ("KDE5230", "V80130") is never read as the reference family.
VISUAL_HARDWARE = (
    ("Lift motor", ("lift_motor",),
     {"maker": "MAD", "family": r"V8013", "kv": 150., "label": "MAD V8013 PRO 150KV"}),
    ("Lift propeller", ("lift_propeller",), {"diameter_in": 26., "pitch_in": 7.8, "label": "FLUXER PRO 26×7.8"}),
    # The Platinum FW 5230 is sold as 5230 and 5230SL; both are the PT1.5 pusher motor.
    ("Pusher motor", ("pusher_estimate", "motor"),
     {"maker": "HOBBYWING", "family": r"(?:FW)?5230(?:SL)?", "kv": 190., "label": "Hobbywing Platinum FW 5230 190KV"}),
    ("Pusher propeller", ("pusher_estimate", "propeller"), {"diameter_in": 20., "pitch_in": 12., "label": "Wooden 20×12"}),
)
SIZE_TOLERANCE_IN = .05
KV_TOLERANCE = .5


def _component(aircraft, path):
    part = aircraft
    for key in path:
        part = part.get(key) if isinstance(part, dict) else None
    return part if isinstance(part, dict) else None


def _model_words(model):
    """Upper-case words of a model name; '-', '_', '/' and ',' separate words."""
    import re
    return re.sub(r"[-_/,]+", " ", model.upper()).split()


def _parsed_kv(model):
    import re
    found = [float(m.group(1)) for m in re.finditer(r"(?<![\d.])(\d+(?:\.\d+)?)\s*KV\b", model, re.IGNORECASE)]
    return found[0] if len(set(found)) == 1 else None


def _parsed_size(model):
    """Diameter and pitch (in) written as '26x7.8' or '26×7.8' in a model name, or None."""
    import re
    found = {(float(m.group(1)), float(m.group(2)))
             for m in re.finditer(r"(?<![\d.])(\d+(?:\.\d+)?)\s*[x×X]\s*(\d+(?:\.\d+)?)(?![\d.])", model)}
    return next(iter(found)) if len(found) == 1 else None


def _field(structured, parsed, reference, tolerance):
    """One compared quantity: structured value first, model text only to fill a gap.

    'conflict' when the structured value and the model text disagree; 'unknown' when neither
    is known. A parsed value never replaces a valid structured one.
    """
    structured = float(structured) if _finite(structured) else None
    if structured is not None and parsed is not None and abs(structured - parsed) > tolerance:
        return "conflict"
    value = structured if structured is not None else parsed
    if value is None:
        return "unknown"
    return "match" if abs(value - reference) <= tolerance else "differs"


def _family(model, reference):
    """Whether the model name names the reference maker and family as whole words."""
    import re
    if not model.strip():
        return "unknown"
    words = _model_words(model)
    family = re.compile(rf"^{reference['family']}$")
    return "match" if reference["maker"] in words and any(family.match(word) for word in words) else "differs"


def _compare(part, reference):
    """'match', 'differs', 'conflict' or 'unknown' for one component.

    Motors compare maker, family and KV; propellers compare diameter and pitch. Each quantity is
    judged on its own (see ``_field``), so a known mismatch stays a mismatch whatever else is
    missing, and metadata that contradicts itself is never a match.
    """
    if part is None:
        return "unknown"
    model = part.get("model") if isinstance(part.get("model"), str) else ""
    if "family" in reference:
        checks = [_family(model, reference), _field(part.get("kv_rpm_per_v"), _parsed_kv(model), reference["kv"], KV_TOLERANCE)]
    else:
        size = _parsed_size(model) or (None, None)
        checks = [_field(part.get("diameter_in"), size[0], reference["diameter_in"], SIZE_TOLERANCE_IN),
                  _field(part.get("pitch_in"), size[1], reference["pitch_in"], SIZE_TOLERANCE_IN)]
    for status in ("differs", "conflict"):
        if status in checks:
            return status
    return "match" if all(c == "match" for c in checks) else "unknown"


def hardware_summary(aircraft):
    """Compare the propulsion hardware a run simulates with the 3D model's visual reference.

    Status is 'match' only when every component is known and agrees (maker, family and KV for
    motors, diameter and pitch for propellers); 'differs' when any known value disagrees or the
    profile states that a component is not installed; 'conflict' when a component's own metadata
    contradicts itself (for example a structured diameter and a different size in its model
    name); and 'insufficient' otherwise. Missing metadata never counts as a match or as an
    absent component.
    """
    aircraft = aircraft or {}
    components = []
    for name, path, reference in VISUAL_HARDWARE:
        part = _component(aircraft, path)
        status = _compare(part, reference)
        if name.startswith("Pusher") and aircraft.get("pusher_installed") is False:
            status, simulated = "differs", "not installed in this model"
        else:
            simulated = part.get("model") if part and isinstance(part.get("model"), str) else "not recorded"
        components.append({"name": name, "simulated": simulated, "visual": reference["label"], "status": status})
    statuses = {c["status"] for c in components}
    status = ("differs" if "differs" in statuses else "conflict" if "conflict" in statuses
              else "match" if statuses == {"match"} else "insufficient")
    marks = {"match": "matches", "differs": "differs", "conflict": "metadata contradicts itself", "unknown": "not recorded"}
    lines = [f"{c['name']}: simulated {c['simulated']} · 3D model reference {c['visual']} ({marks[c['status']]})" for c in components]
    # The 3D model's hardware is a visual reference; the simulated hardware comes from the run's
    # aircraft profile. Neither states what is installed on the field aircraft.
    field = " Neither describes the hardware installed on the field aircraft, which is verified separately."
    note = {"match": "The simulated hardware matches the 3D model's visual reference hardware." + field,
            "differs": "The 3D model shows the PT1.5 visual reference hardware; this simulation uses the hardware listed "
                       "here. Motion shows simulated commands only." + field,
            "conflict": "This recording's propulsion metadata contradicts itself (a structured value and its model name "
                        "disagree), so it cannot be compared with the 3D model.",
            "insufficient": "This recording does not name all of its propulsion hardware, so it cannot be compared fully "
                            "with the 3D model."}[status]
    return {"status": status, "matches": status == "match", "components": components, "lines": lines,
            "visual": VISUAL_REFERENCE, "note": note}


_ELEMENTS = None


def viewer_elements():
    """The FlyViewer, FlyInstruments and FlyTables element classes (NiceGUI imported on first use)."""
    global _ELEMENTS
    if _ELEMENTS is not None:
        return _ELEMENTS
    from nicegui.element import Element

    class FlyViewer(Element, component="fly_viewer.js"):
        """WebGL 2 airframe viewer; one persistent scene per mounted page."""

        def __init__(self):
            super().__init__()
            self._props["model"] = MODEL_URL
            self._props["config"] = viewer_config({})
            self._props["sample"] = None
            self._props["plan"] = None

        def show(self, sample, config, plan=None):
            """Send a sample only when it changed; returns whether anything was sent.

            ``plan`` (``plan_view.plan_overlay``) switches the viewer to the stationary planning
            state with its annotations; ``None`` returns it to flight data.
            """
            if sample == self._props["sample"] and config == self._props["config"] and plan == self._props["plan"]:
                return False
            self._props["sample"], self._props["config"], self._props["plan"] = sample, config, plan
            self.update()
            return True

    class FlyInstruments(Element, component="fly_instruments.js"):
        """Horizon, primary values with 10 s trends and body rates, drawn in the browser.

        ``seed`` (recorded history) is sent once per displayed run; ``sample`` carries a dozen
        numbers per update. The browser keeps a bounded buffer for the trends.
        """

        def __init__(self):
            super().__init__()
            self._props["sample"] = None
            self._props["seed"] = None

        def show(self, sample, seed=None):
            changed = sample != self._props["sample"] or (seed is not None and seed != self._props["seed"])
            if not changed:
                return False
            self._props["sample"] = sample
            if seed is not None:
                self._props["seed"] = seed
            self.update()
            return True

    class FlyTables(Element, component="fly_tables.js"):
        """Propulsion and control-surface tables from ``panel_data``, sent as ``table_payload``."""

        def __init__(self):
            super().__init__()
            self._props["data"] = None

        def show(self, data):
            payload = table_payload(data)
            if payload == self._props["data"]:
                return False
            self._props["data"] = payload
            self.update()
            return True

    _ELEMENTS = FlyViewer, FlyInstruments, FlyTables
    return _ELEMENTS


def horizon_attitude(view):
    """Roll and pitch in degrees for the horizon, plus the motion state."""
    row = view.get("truth")
    state = (row or {}).get("state") or ()
    if row is None or len(state) < 8 or not all(_finite(v) for v in state[6:8]):
        return None
    return {"r": round(math.degrees(state[6]), 3), "p": round(math.degrees(state[7]), 3),
            "m": MOTION[motion_state(view)]}
