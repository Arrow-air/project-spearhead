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

import math
from pathlib import Path

SAMPLE_VERSION = 1
MOTION = {"live": 1, "held": 2, "stale": 3, "recorded": 4}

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
    "DroneCAN. Pusher: Hobbywing Platinum FW 5230 380KV · APC 20×12 · MAD AMPX 80A V2.0 · "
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
    if not view.get("active"):
        return "recorded"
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


def viewer_config(aircraft):
    """Static per-run viewer geometry: CG and camera target in viewer coordinates."""
    cg = (aircraft or {}).get("cg_body_xyz_m")
    if not (isinstance(cg, (list, tuple)) and len(cg) == 3 and all(_finite(c) for c in cg)):
        cg = (0., 0., 0.)
    # Lift reaction torque +1 (about body z, down) spins the rotor about viewer +Y (up).
    return {"cg": [round(c, 4) for c in body_to_viewer(cg)], "target": list(CAMERA_TARGET_GLB),
            "liftSpin": [1, -1, 1, -1], "cgKnown": "cg_body_xyz_m" in (aircraft or {})}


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


def _lift_curve(aircraft):
    """The run's static lift curve and nominal voltage, if this server holds that file."""
    from ..propulsion import load_static_performance
    path, voltage = (aircraft or {}).get("lift_performance_path"), (aircraft or {}).get("battery_voltage_v")
    if not isinstance(path, str) or not path.endswith(".csv") or not _finite(voltage):
        return None, None
    local = PROPULSION_DATA / Path(path).name
    if not local.is_file():
        return None, None
    try:
        return load_static_performance(local), float(voltage)
    except (OSError, ValueError):
        return None, None


def propulsion_readout(view):
    """Text for the propulsion and controls strip, from one truth row and its manifest."""
    row = view.get("truth") or {}
    manifest = view.get("manifest") or {}
    aircraft = manifest.get("aircraft") or {}
    control = row.get("control") or {}
    commanded = row.get("commanded_control") or control
    pwm = row.get("pwm") or []
    failure = (manifest.get("failure") or {}).get("kind", "")
    channels = _lift_channels(manifest)
    delivered = _fraction_list(control.get("lift_motor_throttles"))
    requested = _fraction_list(commanded.get("lift_motor_throttles"))
    curve, voltage = _lift_curve(aircraft) if delivered else (None, None)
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
                "pwm": "—", "command": "—", "thrust": "—", "rpm": "—", "state": "unavailable"}
        if channels is None:
            item["state"] = "absent"
        elif row:
            number = channels[index]
            raw = pwm[number-1] if len(pwm) >= number else None
            if raw == 0:
                item.update(pwm="No PWM signal", state="no_signal")
            elif _finite(raw):
                item.update(pwm=f"{raw:.0f} µs", state="output")
            if requested is not None:
                item["command"] = _text(100*requested[index], 0, " %")
            if delivered is not None and requested is not None and delivered[index] < requested[index]:
                item["state"] = "failed"
            if samples is not None:
                item["thrust"] = _text(samples[index]["thrust_n"], 1, " N")
                item["rpm"] = _text(samples[index]["rpm"], 0)
        lift.append(item)
    pusher_row = row.get("pusher") or {}
    pusher = {"command": "—", "thrust": "—", "current": "—", "rpm": "—", "state": "unavailable"}
    throttle_requested, throttle_delivered = commanded.get("throttle"), control.get("throttle")
    if _finite(throttle_requested):
        pusher.update(command=_text(100*throttle_requested, 0, " %"), state="output")
        if _finite(throttle_delivered) and throttle_delivered < throttle_requested:
            pusher["state"] = "failed"
    pusher["thrust"] = _text(pusher_row.get("thrust_n"), 1, " N")
    pusher["current"] = _text(pusher_row.get("current_a"), 1, " A")
    pusher["rpm"] = _text(pusher_row.get("rpm"), 0)
    pusher_channel = (((manifest.get("config") or {}).get("channels") or {}).get("pusher") or {}).get("number", 3)
    raw = pwm[pusher_channel-1] if isinstance(pusher_channel, int) and len(pwm) >= pusher_channel else None
    pusher["pwm"] = "No PWM signal" if raw == 0 else f"{raw:.0f} µs" if _finite(raw) else "—"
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


# The PT1.5 hardware the 3D model depicts (visual reference), as comparable numbers. A motor
# family is a manufacturer token and a model token; both must appear as whole words, so a
# neighbouring model ("KDE5230", "V80130") is never read as the reference family.
VISUAL_HARDWARE = (
    ("Lift motor", ("lift_motor",),
     {"maker": "MAD", "family": r"V8013", "kv": 150., "label": "MAD V8013 PRO 150KV"}),
    ("Lift propeller", ("lift_propeller",), {"diameter_in": 26., "pitch_in": 7.8, "label": "FLUXER PRO 26×7.8"}),
    # The Platinum FW 5230 is sold as 5230 and 5230SL; both are the PT1.5 pusher motor.
    ("Pusher motor", ("pusher_estimate", "motor"),
     {"maker": "HOBBYWING", "family": r"(?:FW)?5230(?:SL)?", "kv": 380., "label": "Hobbywing Platinum FW 5230 380KV"}),
    ("Pusher propeller", ("pusher_estimate", "propeller"), {"diameter_in": 20., "pitch_in": 12., "label": "APC 20×12"}),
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
    lines = [f"{c['name']}: simulated {c['simulated']} · 3D model {c['visual']} ({marks[c['status']]})" for c in components]
    note = {"match": "",
            "differs": "The 3D model shows the PT1.5 visual reference hardware; this simulation uses the hardware listed "
                       "here. Motion shows simulated commands only.",
            "conflict": "This recording's propulsion metadata contradicts itself (a structured value and its model name "
                        "disagree), so it cannot be compared with the 3D model.",
            "insufficient": "This recording does not name all of its propulsion hardware, so it cannot be compared fully "
                            "with the 3D model."}[status]
    return {"status": status, "matches": status == "match", "components": components, "lines": lines,
            "visual": VISUAL_REFERENCE, "note": note}


_ELEMENTS = None


def viewer_elements():
    """The FlyViewer and FlyHorizon element classes (NiceGUI imported on first use)."""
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

        def show(self, sample, config):
            """Send a sample only when it changed; returns whether anything was sent."""
            if sample == self._props["sample"] and config == self._props["config"]:
                return False
            self._props["sample"], self._props["config"] = sample, config
            self.update()
            return True

    class FlyHorizon(Element, component="fly_horizon.js"):
        """The existing artificial horizon, moved by roll and pitch in the browser.

        The static markup is a child element sent once; updates carry two numbers.
        """

        def __init__(self, markup):
            super().__init__()
            self._props["attitude"] = None
            from nicegui import ui
            with self:
                ui.html(markup)

        def show(self, attitude):
            if attitude == self._props["attitude"]:
                return False
            self._props["attitude"] = attitude
            self.update()
            return True

    _ELEMENTS = FlyViewer, FlyHorizon
    return _ELEMENTS


def horizon_attitude(view):
    """Roll and pitch in degrees for the horizon, plus the motion state."""
    row = view.get("truth")
    state = (row or {}).get("state") or ()
    if row is None or len(state) < 8 or not all(_finite(v) for v in state[6:8]):
        return None
    return {"r": round(math.degrees(state[6]), 3), "p": round(math.degrees(state[7]), 3),
            "m": MOTION[motion_state(view)]}
