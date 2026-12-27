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
=========  ==================================================================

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
    da = control.get("da")
    return {"v": SAMPLE_VERSION, "k": int(key),
            "t": round(float(t), 4) if _finite(t) else None,
            "m": MOTION[motion_state(view)],
            "q": None if q is None else [round(c, 6) for c in q],
            "lift": _fraction_list(control.get("lift_motor_throttles")),
            "push": round(min(1., max(0., float(push))), 4) if _finite(push) else None,
            "da": round(float(da), 5) if _finite(da) else None}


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
        item = {"location": location, "label": f"{LIFT_LOCATIONS[location]} · M{motor}",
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
    return {"lift": lift, "pusher": pusher, "surfaces": surfaces,
            "failure": failure if row.get("failure_active") else "",
            "curve": curve is not None, "voltage": voltage}


def hardware_summary(aircraft):
    """Simulated propulsion hardware named by the run (or model) and the 3D reference."""
    aircraft = aircraft or {}

    def model(part):
        return part.get("model") if isinstance(part, dict) and isinstance(part.get("model"), str) else None

    lift = [model(aircraft.get(key)) for key in ("lift_motor", "lift_propeller", "lift_esc")]
    estimate = aircraft.get("pusher_estimate") or {}
    pusher = [model(estimate.get(key)) for key in ("motor", "propeller", "esc")]
    lines = []
    lines.append("Simulated lift: " + (" · ".join(p for p in lift if p) if any(lift) else "none in this model"))
    if aircraft.get("pusher_installed") is False:
        lines.append("Simulated pusher: none in this model")
    else:
        lines.append("Simulated pusher: " + (" · ".join(p for p in pusher if p) if any(pusher) else "not specified"))
    lift_matches = bool(lift[0]) and "V8013" in lift[0]
    pusher_matches = bool(pusher[0]) and "5230" in pusher[0]
    return {"lines": lines, "visual": VISUAL_REFERENCE, "matches": lift_matches and pusher_matches,
            "note": ("" if lift_matches and pusher_matches else
                     "The 3D model shows the PT1.5 visual reference hardware; this simulation uses the "
                     "hardware listed above. Motion shows simulated commands only.")}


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
