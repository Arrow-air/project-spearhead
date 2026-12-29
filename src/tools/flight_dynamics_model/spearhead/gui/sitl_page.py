"""Web Flight Deck for the external ArduPlane runner, without a second FDM."""

import asyncio
import os
from collections import deque
import math
from pathlib import Path
import time

from ..sitl import FIRMWARE_VERSION
from . import fast_figure
from .fast_figure import FigureCache
from .plotting import _flight_deck_base_figure
from ..atmosphere import (CUSTOM, ELEVATION_RANGE_M, PRESETS, TEMPERATURE_RANGE_C, Atmosphere, isa_temperature_c)
from .flight_setup import (AIRCRAFT, ATMOSPHERES, POINTS, MANEUVERS, MIN_DURATION, FlightSetup,
                           TRANSITION_CGS, TRANSITION_CG_X, TRANSITION_CG_Z, TRANSITION_PARAMETERS,
                           FAILURES, GUST_DURATION_S, GUST_START_S, PUSHERS,
                           forward_start, maneuver_options)
from ..aircraft import DEFAULT_AIRCRAFT, PT15_PROFILES, aircraft_summary, load_aircraft_config, pusher_options
from ..sitl.ground_control import QUADPLANE_MODES, PLANE_MODES, MODE_HELP, MODE_NAMES, session_modes
from ..sitl.doublets import DOUBLETS, doublet_delta
from ..sitl.integrity import qualification, timing_text
from ..sitl.hover_doublets import HOVER_DOUBLETS
from .flight_setup import HOVER_DOUBLET_LABELS
from .flight_values import (VALUE_LABELS, air_value, numeric_flight_values, flight_values_status, flight_alerts, settle_view,
                            speed_values)
from . import plan_view
from .fly_view import (ENGINEERING_ITEMS, RUDDERVATOR_NOTE, SURFACE_TRAVEL_DEG, body_vector, engineering_values, fly_sample,
                       hardware_summary, instrument_sample, instrument_seed, panel_data, panel_stamp, panels_due, viewer_config,
                       viewer_elements)

# Values shown in the Engineering view besides ENGINEERING_ITEMS (from numeric_flight_values).
MORE_VALUES = ("battery_used", "elevator")


def info_note(ui, label, text=""):
    """Hover, keyboard focus or click reveals explanatory text."""
    return _info_note(ui, label, text)


def _info_note(ui, label, text=""):
    button = ui.button(icon="info_outline", color=None).props(f'flat round dense aria-label="{label}"').classes("fd-info")
    with button:
        note = ui.tooltip(text).classes("fd-info-tooltip")
    button.on("focus", lambda: note.run_method("show"))
    button.on("blur", lambda: note.run_method("hide"))
    button.on_click(lambda: note.run_method("show"))
    return note


class DeferredText:
    """An element whose text is edited several times per refresh but sent once, when it changed.

    The refresh builds some explanations step by step (``text = …; text += …``); each step would
    otherwise send the element again, ten times a second.
    """

    def __init__(self, element):
        self.element = element
        self._text = element.text

    @property
    def text(self):
        return self._text

    @text.setter
    def text(self, value):
        self._text = value

    def flush(self):
        if self.element.text != self._text:
            self.element.text = self._text

    def __getattr__(self, name):
        return getattr(self.element, name)


def arming_badge(view):
    armed = view.get("armed")
    label = "ARMING UNKNOWN" if armed is None else "ARMED" if armed else "DISARMED"
    tone = "unknown" if armed is None else "armed" if armed else "disarmed"
    if view.get("active") and view.get("stale_mavlink") and armed is not None:
        label += " · STALE"
        tone = "unknown"
    elif not view.get("active") and view.get("run_id"):
        label = "RECORDED · " + label
    return label, tone


def startup_activity(view):
    """Describe observed startup state, without driving or bypassing the runner."""
    if not view.get("active") or view.get("free_time_s") is not None or view.get("error"):
        return None
    row = view.get("truth")
    elapsed = view.get("wall_elapsed_s") or 0
    if row is None:
        title, detail = (("Starting flight engine", "Waiting for the first simulation frame.") if view.get("manifest") else
                         ("Preparing aircraft model", "Checking the setup and calculating the initial trim."))
    elif view.get("stale_truth") or view.get("stale_mavlink"):
        title, detail = "Waiting for simulator updates", "The process is running; waiting for fresh physics and firmware telemetry."
    elif view.get("armed"):
        hover = (view.get("manifest") or {}).get("config", {}).get("flight_regime") == "hover"
        title, detail = (("Spooling lift motors", "Armed. Waiting for hover support before releasing the aircraft.") if hover else
                         ("Preparing flight release", "Armed. Completing initialization before flight begins."))
    else:
        health = view.get("health") or {}
        if (health.get("gps_fix") or 0) < 3:
            title, detail = "Acquiring GPS", "Waiting for a simulated 3D GPS fix."
        elif not health.get("ekf_ok"):
            title, detail = "Aligning navigation", "GPS acquired. The attitude and navigation estimate is initializing."
        else:
            title, detail = "Pre-arm checks", "Navigation ready. Firmware checks and normal arming are in progress."
    # Prior local runs released at about 47 simulated seconds (~1–2 min wall time).
    # Refine the estimate from the measured clock, keeping it explicitly approximate.
    sim_time = None if row is None else row["time_s"]
    remaining = None
    if sim_time is not None and sim_time >= 5 and elapsed > 0:
        remaining = max(0, 50-sim_time) * elapsed/sim_time
    estimate = (f"About {math.ceil(remaining/10)*10:g} s to flight · estimate varies" if remaining is not None and remaining >= 10 else
                "Flight should begin shortly · estimate varies" if remaining is not None and remaining > 0 else
                "Usually 1–2 min before flight · may take longer" if remaining is None else
                "Taking longer than estimated · checks are still running")
    return {"title": title, "detail": detail, "elapsed_s": elapsed, "estimate": estimate}


def flight_warnings(result):
    """The warnings of the runner's flight record; older reports have none."""
    record = (result or {}).get("flight_record")
    return [str(text) for text in record.get("warnings") or []] if isinstance(record, dict) else []


def flight_story(view):
    """Plain-language context from recorded state, never a second test verdict."""
    title, detail, tone, step = _flight_story(view)
    if not view.get("active") and not view.get("error") and view.get("status") != "STOPPED" and view.get("report"):
        doubt = qualification(view["report"])
        if doubt:
            return title+" · timing compromised", f"{doubt} {detail}", "error" if tone == "error" else "warning", step
    return title, detail, tone, step


def _flight_story(view):
    result = view.get("report") or {}
    if view.get("error"):
        return "Flight needs attention", "The simulator reported an error. Read the message below before starting again.", "error", 2
    if not view.get("active"):
        if view.get("status") == "STOPPED":
            return "Flight stopped", "This recording ends where the run was stopped. It does not confirm a completed test.", "neutral", 2
        if result:
            if result.get("test_kind") == "control_doublet" and result.get("passed"):
                return "Doublet recorded", "Both physical input pulses were delivered. Review the response and the separate recovery result below.", "success", 2
            if result.get("test_kind") == "interactive_session" and result.get("passed"):
                return "Flight complete", "Your session has ended. Review the aircraft motion, flight plots and messages below.", "neutral", 2
            if result.get("passed"):
                if result.get("test_kind") == "quad_transition":
                    detail = (f"{_reported(result.get('free_duration_s'), ' s', digits=0)} completed · "
                              f"{_reported(result.get('longest_forward_without_lift_s'), ' s')} met the forward-flight checks without lift support.")
                elif result.get("test_kind") == "back_transition":
                    detail = (f"{_reported(result.get('free_duration_s'), ' s', digits=0)} completed · "
                              f"{_reported(result.get('longest_hover_s'), ' s')} met the hover checks.")
                else:
                    detail = "The recorded run met its simulation checks. Review the plots and detailed results below."
                warnings = flight_warnings(result)
                if warnings:
                    return "Passed · with warnings", " ".join([detail, *warnings]), "warning", 2
                return "Simulation checks passed", detail, "success", 2
            return "Simulation checks failed", "The aircraft did not meet all test criteria. Review the result and messages below.", "error", 2
        if view.get("run_id"):
            return "Recording available", "This run has no completed test report. The displays show its last recorded state.", "neutral", 2
        return "Ready for a flight", "Choose a starting position and flight test, then select Start flight.", "neutral", 0
    if view.get("free_time_s") is None:
        return "Preparing your flight", "The aircraft is held in place while initialization, arming and motor startup finish.", "neutral", 1
    if view.get("stale_truth") or view.get("stale_mavlink"):
        return "Waiting for fresh flight data", "The displays may be out of date. Check the connection warnings below.", "warning", 1
    manifest = view.get("manifest") or {}
    if manifest.get("test_kind") == "back_transition":
        if view.get("mode") == 19:
            return "Braking into hover · QLOITER", "The pusher is stopped by the firmware. Lift motors and aerodynamic controls brake the aircraft and hold position; recorded checks determine whether hover settles.", "neutral", 1
        return "Holding the forward trim", "The aircraft settles in forward flight for 10 s, then requests position-holding hover.", "neutral", 1
    if manifest.get("doublet_plan"):
        plan = manifest["doublet_plan"]
        elapsed = view.get("free_time_s") or 0
        stage = "Settling at trim" if elapsed < 9 else "Applying the doublet" if elapsed < plan["recovery_at_s"] else "Observing recovery · " + ("QHOVER" if plan.get("regime") == "hover" else "FBWA")
        return stage, "A positive pulse, a matching negative pulse, then neutral input. Actual inputs and response are recorded; the recovery controller uses frozen gains.", "neutral", 1
    if manifest.get("test_kind") == "quad_transition":
        if view.get("mode") != 5:
            return "Holding hover", "The lift motors support the aircraft. The test will request forward flight after the initial hover.", "neutral", 1
        pwm = (view.get("truth") or {}).get("pwm") or []
        params = manifest.get("parameter_overlay") or {}
        # Use the runner's armed-idle calculation; this identifies motor state,
        # not stable-forward-flight acceptance or a passed transition.
        idle = None
        if all(k in params for k in ("Q_M_PWM_MIN", "Q_M_PWM_MAX", "Q_M_SPIN_ARM")):
            idle = math.ceil(params["Q_M_PWM_MIN"] + params["Q_M_SPIN_ARM"] *
                             (params["Q_M_PWM_MAX"]-params["Q_M_PWM_MIN"]))
        if idle is not None and len(pwm) >= 8 and all(pwm[i] <= idle for i in (4, 5, 6, 7)):
            return "Forward flight · lift motors at idle", "The test is checking speed, attitude and altitude. A completed handover alone does not mean the transition has passed.", "neutral", 1
        return "Transitioning to forward flight", "The pusher is accelerating the aircraft while the firmware hands over from lift motors to wing-supported flight.", "neutral", 1
    if manifest.get("ground_contact"):
        return "Takeoff, hover and landing", "The automatic mission controls the aircraft. Flight time includes the takeoff and landing sequence.", "neutral", 1
    if view.get("interactive"):
        return "Interactive flight is running", "Watch the aircraft below. You can request a flight mode once the controls are ready.", "neutral", 1
    return "Flight test is running", "The selected test controls the aircraft automatically. Watch its motion and review the results when it finishes.", "neutral", 1


def aircraft_for_view(view, current_models, selected):
    """The aircraft metadata a view may show, and where it came from.

    - ``"selected"``: no run is shown; planning uses the configuration chosen in the plan.
    - ``"planned"``: an active run that has not written its manifest yet; its own flight setup
      names the aircraft (the plan is locked while it runs), else the selection.
    - ``"recorded"``: the run's manifest has aircraft metadata; only that is used, even when
      it is partial (missing fields are then reported as not recorded).
    - ``"unknown"``: a run with a manifest but no aircraft metadata, or a finished run without a
      manifest. Returns ``{}``: nothing of the current configuration is substituted, so the
      hardware comparison reads "not fully recorded" and the CG and mass are not recorded.
      The viewer keeps its neutral geometry.
    """
    manifest = view.get("manifest")
    if isinstance(manifest, dict) and manifest:
        aircraft = manifest.get("aircraft")
        return (aircraft, "recorded") if isinstance(aircraft, dict) and aircraft else ({}, "unknown")
    if view.get("run_id") is None:
        return current_models.get(selected) or {}, "selected"
    if view.get("active"):
        planned = (view.get("flight_setup") or {}).get("aircraft")
        if planned is None:
            planned = selected
        # A setup naming an earlier aircraft is not described with the current one.
        return (current_models[planned], "planned") if planned in current_models else ({}, "unknown")
    return {}, "unknown"


REFERENCE_CHORD_M = load_aircraft_config(DEFAULT_AIRCRAFT).cref


def shown_temperature(choice):
    """The airfield temperature the plan shows for a setup or preset: standard air to 0.1 degC."""
    value = getattr(choice, "airfield_temperature_c", None) if isinstance(choice, FlightSetup) else choice.temperature_c
    return round(isa_temperature_c(choice.elevation_m), 1) if value is None else value


AIRCRAFT_NAMES = {**dict.fromkeys(PT15_PROFILES, "PT1.5"), "pt1_as_built": "PT1", "reference_design": "Reference"}


def aircraft_name(aircraft):
    """Short name of the aircraft in this metadata, or ``None`` when it does not identify one."""
    known = AIRCRAFT_NAMES.get(aircraft.get("id")) if isinstance(aircraft.get("id"), str) else None
    label = aircraft.get("label")
    return known or (label if isinstance(label, str) and label.strip() else None)


def vehicle_scope(aircraft, *, vtol):
    """One line naming the aircraft of the shown flight, from its own metadata only.

    A missing name, mass or lift motor is reported as not recorded; nothing is assumed.
    """
    if not vtol and aircraft.get("id") == "reference_design":
        return "Fixed-wing reference aircraft · neutral pilot sticks"
    name, kind = aircraft_name(aircraft), "Quad-X" if vtol else "fixed-wing"
    mass = aircraft.get("mass_kg")
    known_mass = not isinstance(mass, bool) and isinstance(mass, (int, float)) and math.isfinite(mass)
    motor = plan_view.part_model(aircraft.get("lift_motor"))
    lift = ((f"four {motor} lift motors" if motor else "lift motors not recorded") if vtol else
            "lift motors off" if aircraft.get("id") in PT15_PROFILES else None)
    return " · ".join(x for x in (f"{name} {kind}" if name else f"Aircraft not recorded · {kind}",
                                  f"{mass:g} kg" if known_mass else "mass not recorded", lift, "neutral pilot sticks") if x)


def hover_hint(summary):
    """Setup note for an air-start hover: the propulsion of the selected profile and pusher option."""
    panel = plan_view.aircraft_panel(summary)
    pusher = panel["pusher"]
    return (f"Air-start hover · {panel['lift']['motor'] or 'unnamed'} lift · "
            + ("no pusher installed." if not pusher["installed"] else
               f"{pusher['motor'] or 'unnamed'} pusher with {pusher['propeller'] or 'an unnamed propeller'} (estimate)."))


def session_state(view, *, launching=False, queued=False, spectating=False, seen_active=False):
    """Header label and tone for the session lifecycle.

    Ready (idle), queued, starting, held, live, stale, stopping, finished, failed and recorded
    are distinct; a saved recording is never labelled live. ``seen_active`` says whether this
    page watched the run while it was active (finished) or opened it from the recordings.
    """
    status, active = view.get("status"), bool(view.get("active"))
    if launching:
        return "STARTING", "warn"
    if queued:
        return ("QUEUED · WATCHING" if spectating else "QUEUED"), "warn"
    if view.get("error"):
        return "FAILED", "critical"
    if active:
        prefix = "WATCHING · " if spectating else ""
        if status == "STOPPED":
            return "STOPPING", "warn"
        if view.get("finishing"):
            return prefix + "FINISHING", "warn"
        if view.get("truth") is None or status == "STARTING":
            return prefix + "STARTING", "warn"
        if view.get("stale_truth") or view.get("stale_mavlink"):
            return prefix + "STALE", "critical"
        if (view.get("truth") or {}).get("hold"):
            return prefix + "HELD", "warn"
        return prefix + "LIVE", "live"
    if view.get("run_id") is None:
        return "READY", "idle"
    verdict = {"PASSED": " · PASSED", "FAILED": " · NOT PASSED", "STOPPED": " · STOPPED", "COMPLETED": ""}.get(status, "")
    label = ("FINISHED" if seen_active else "RECORDED") + verdict
    return (label + " · TIMING COMPROMISED", "warn") if qualification(view.get("report")) else (label, "idle")


def flight_plan_text(setup):
    text = _flight_plan_base(setup)
    extras = []
    if setup.atmosphere == CUSTOM:
        extras.append(f"Airfield {setup.elevation_m:g} m AMSL, {shown_temperature(setup):g} °C".replace("-", "−"))
    elif setup.atmosphere is not None:
        extras.append(ATMOSPHERES[setup.atmosphere])
    if setup.wind_speed_m_s:
        extras.append(f"Wind {setup.wind_speed_m_s:g} m/s from {setup.wind_from_deg:g}°")
    if setup.gust_m_s:
        extras.append(f"{setup.gust_m_s:g} m/s gust at {GUST_START_S:g} s")
    if setup.failure != "none":
        extras.append(f"{FAILURES[setup.failure]} at {setup.failure_time_s:g} s")
    return text + (" " + " · ".join(extras) + "." if extras else "")


def _flight_plan_base(setup):
    if setup.initial_point == "ground":
        return f"Take off to {setup.altitude_m:g} m, hover for {setup.duration_s:g} s, then land automatically."
    if setup.maneuver == "transition":
        return f"Start hovering at {setup.altitude_m:g} m → hold for 10 s → accelerate into forward flight. {setup.duration_s:g} s of flight."
    if setup.maneuver == "back_transition":
        return f"Start at {setup.speed_m_s:g} m/s forward trim → settle for 10 s → brake into position-holding hover. {setup.duration_s:g} s of flight."
    if setup.maneuver in DOUBLETS and not setup.is_forward:
        return f"Start hovering at {setup.altitude_m:g} m → settle for 10 s → {HOVER_DOUBLET_LABELS[setup.maneuver]}, 2 s per pulse → QHOVER recovery. {setup.duration_s:g} s of flight."
    if setup.maneuver in DOUBLETS:
        plan = DOUBLETS[setup.maneuver]
        amplitude = "up to ±10 throttle points" if plan["unit"] == "fraction" else f"±{plan['amplitude']:g}° {plan['channel']}"
        return f"Start at {setup.speed_m_s:g} m/s trim → {amplitude}, {plan['pulse_s']:g} s per pulse → observe FBWA recovery. {setup.duration_s:g} s of flight."
    if setup.aircraft in PT15_PROFILES and not setup.is_forward:
        return f"Start hovering at {setup.altitude_m:g} m. " + (
            f"Change flight modes during a {setup.duration_s:g} s session." if setup.maneuver == "interactive" else
            f"Hold hover automatically for {setup.duration_s:g} s.")
    return f"Start flying at {setup.speed_m_s:g} m/s and {setup.altitude_m:g} m. Run the selected test for {setup.duration_s:g} s."


MODE_LABELS = {5: "Forward flight", 17: "Level hover", 18: "Altitude-hold hover",
               19: "Position-hold hover", 20: "Vertical landing", 21: "Return and land",
               10: "Automatic mission", 0: "Manual control", 16: "Initializing"}


class SimulationPace:
    """Observe the simulation clock against wall time; never change its rate."""

    def __init__(self):
        self.samples = deque(maxlen=40)
        self.run_id = None

    def update(self, view, now):
        if view.get("run_id") != self.run_id or not view.get("active"):
            self.samples.clear()
            self.run_id = view.get("run_id")
        if not view.get("active") or view.get("time_s") is None:
            return None
        self.samples.append((now, view["time_s"]))
        while len(self.samples) > 2 and self.samples[1][0] < now-3:
            self.samples.popleft()
        elapsed = now-self.samples[0][0]
        if elapsed < 1:
            return None
        return max(0., (view["time_s"]-self.samples[0][1])/elapsed)


def control_coverage_text(aircraft):
    data = aircraft.get("control_data") or {}
    coverage = data.get("coverage") or {}
    parts = []
    for name in ("elevator", "aileron", "rudder"):
        surface = coverage.get(name)
        if surface:
            lo, hi = surface["deflection_deg"]
            speeds = surface.get("measured_velocities_m_s")
            parts.append(f"{name} {lo:g}…{hi:g}°" +
                         (" at " + "/".join(f"{v:g}" for v in speeds) + " m/s" if speeds else ""))
    return ("Measured bounds: " + " · ".join(parts) +
            f" · β={data.get('beta_deg', 0):g}°; sparse coverage depends on α and speed."
            if parts else "Measured coverage unavailable; consult the recorded manifest.")


def _reported(value, unit="", *, digits=1, scale=1.):
    """A report number as text; missing, None or non-finite values are "unavailable", never 0."""
    if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value):
        return "unavailable"
    return f"{scale*value:.{digits}f}{unit}"


def _signed(value, unit=""):
    text = _reported(value, unit, digits=2)
    return text if text == "unavailable" else f"{value:+.2f}{unit}"


def final_speed_label(result, row):
    """Name the quantity behind a transition report's final speed.

    Current reports state it: ``speed_source``, with inertial speed under ``final_inertial_speed_m_s``.
    Earlier reports hold every speed under ``final_true_airspeed_m_s``:

    - Forward to hover (``analyse_back_transition``): always inertial speed, the 3-D velocity
      magnitude, despite the historical key name.
    - Hover to forward (``analyse_transition``): the final released row's recorded
      ``true_airspeed_m_s`` when it is not None, otherwise its inertial speed. ``row`` must be
      that final row: the run's last truth row, which a finished or loaded run shows. A row
      that is missing or still held cannot establish the source, so the label stays generic.
    """
    if result.get("test_kind") == "back_transition":
        return "Final inertial speed"
    if result.get("speed_source") is not None:
        return ("Final true airspeed" if result.get("final_true_airspeed_m_s") is not None else
                "Final inertial speed (true airspeed not recorded)")
    if not isinstance(row, dict) or row.get("hold") is not False:
        return "Final speed"
    if row.get("true_airspeed_m_s") is not None:
        return "Final true airspeed"
    return "Final inertial speed (true airspeed not recorded)"


def transition_result_text(result, row=None):
    """One-line transition verdict. Speeds are named for what the analysis measured.

    The forward-to-hover check uses inertial speed (the 3-D velocity magnitude): holding
    position in a steady wind is a hover even though the true airspeed equals the wind. Reports
    from before ``final_inertial_speed_m_s`` hold that value under ``final_true_airspeed_m_s``.
    See ``final_speed_label`` for the forward transition. Values the report lacks are shown as
    "unavailable"; a measured zero stays zero.
    """
    speed = result.get("final_inertial_speed_m_s")
    speed = result.get("final_true_airspeed_m_s") if speed is None else speed
    label, final = final_speed_label(result, row), _reported(speed, " m/s", digits=2)
    outcome = "PASSED" if result.get("passed") else "FAILED"
    reason = f" · {result['reason']}" if isinstance(result.get("reason"), str) and result["reason"] else ""
    reason += "".join(f" · {text}" for text in flight_warnings(result))
    if result.get("test_kind") == "back_transition":
        return (f"{outcome} · Accepted hover: {_reported(result.get('longest_hover_s'), ' s')} (requires 10 s) · "
                f"{label} {final} · Pusher {_reported(result.get('final_pusher_fraction'), '%', scale=100)}{reason}")
    done = "yes" if result.get("firmware_transition_done") else "no"
    return (f"{outcome} · Firmware handover: {done} · "
            f"Forward acceptance without lift: {_reported(result.get('longest_forward_without_lift_s'), ' s')} (requires 10 s) · "
            f"Free flight: {_reported(result.get('free_duration_s'), ' s')} · {label}: {final}{reason}")


BACK_TRANSITION_ACCEPTANCE = (
    "Forward-to-hover requires full duration and 10 continuous seconds with fresh QLOITER confirmation, inertial "
    "speed ≤2 m/s (magnitude of the 3-D inertial velocity), vertical speed ≤1 m/s, roll/pitch within ±10°, altitude "
    "within ±15 m, active lift motors and pusher off. Low inertial speed is the hover criterion: holding position in "
    "a steady wind passes even though the true airspeed then equals the wind. Mode entry alone is not a pass.")
FORWARD_TRANSITION_ACCEPTANCE = (
    "Transition passes only after the full flight duration and at least 10 continuous seconds in firmware-confirmed "
    "FBWA at 20–30 m/s true airspeed (inertial speed in recordings made before true airspeed was recorded), roll and "
    "pitch within ±15°, altitude within ±15 m, and all lift motors at armed idle. Recorded heartbeats must remain "
    "fresh throughout that interval. Firmware handover alone is not a pass.")


def transition_metrics(view):
    """Recorded/report metrics, separate from the sustained-interval verdict."""
    report = view.get("report") or {}
    observed = view.get("transient_metrics") or {}
    values = {key: report.get(key, observed.get(key)) for key in
            ("longest_forward_without_lift_s", "peak_abs_pitch_deg", "altitude_loss_m", "hover_peak_abs_pitch_deg")}
    if (view.get("manifest") or {}).get("test_kind") == "back_transition":
        values["longest_forward_without_lift_s"] = report.get("longest_hover_s")
        values["hover_peak_abs_pitch_deg"] = report.get("initial_forward_peak_pitch_deg", observed.get("initial_forward_peak_pitch_deg"))
    return values


def doublet_result_text(result):
    plan = result.get("doublet_plan", {})
    pulses = result.get("pulses", [])
    scale = 100 if plan.get("unit") == "fraction" else 1
    unit = "points" if scale == 100 else "°"
    inputs = " / ".join("missing" if p.get("measured") is None else f"{scale*p['measured']:+.2f}{unit}" for p in pulses)
    rates = result.get("peak_rate_deg_s", [])
    peaks = " · ".join(f"{axis} {value:.1f}°/s" for axis, value in zip("pqr", rates))
    if plan.get("regime") == "hover":
        return (f"Measured pilot inputs: {inputs} · Peak rates {peaks} · Attitude settled: {'yes' if result.get('returned_near_trim') else 'no'} · "
                f"Final altitude offset {_signed(result.get('final_altitude_offset_m'), ' m')} · Horizontal drift {_reported(result.get('horizontal_displacement_m'), ' m')}. QHOVER does not hold position. Input delivery is assessed separately.")
    return f"Measured input increments: {inputs} · Peak rates {peaks} · Returned near trim: {'yes' if result.get('returned_near_trim') else 'no'} · Input delivery and recovery are assessed separately."


def lift_pwm_limits(manifest):
    """Use the recording's motor endpoints, not SERVOx limits or observed peaks."""
    manifest = manifest or {}
    params = manifest.get("parameter_overlay", {})
    low, high = params.get("Q_M_PWM_MIN"), params.get("Q_M_PWM_MAX")
    if low is None or high is None:
        channels = manifest.get("config", {}).get("channels", {}).get("lift", [])
        if not channels or any("minimum" not in c or "maximum" not in c for c in channels):
            return None
        low = min(c["minimum"] for c in channels)
        high = max(c["maximum"] for c in channels)
    if not all(isinstance(v, (int, float)) and math.isfinite(v) for v in (low, high)) or low >= high:
        return None
    return low, high


def comparison_figures(result):
    """Aircraft log (solid) against the SITL run (dotted), both from takeoff / release."""
    traces = result.get("traces")
    if not traces:
        return {}
    sim, real = traces["simulation"], traces["aircraft"]
    figures = {}
    go, figure = _flight_deck_base_figure("Lift outputs · aircraft vs SITL")
    for name, color in (("FR", "#38bdf8"), ("RL", "#a78bfa"), ("FL", "#fbbf24"), ("RR", "#34d399")):
        key = f"lift_{name}"
        if key in real:
            figure.add_trace(go.Scatter(x=real["time_s"], y=real[key], name=f"{name} aircraft", line={"color": color}))
        figure.add_trace(go.Scatter(x=sim["time_s"], y=sim[key], name=f"{name} SITL", line={"color": color, "dash": "dot"}))
    figure.update_yaxes(title_text="PWM · µs")
    figures["lift"] = figure
    go, figure = _flight_deck_base_figure("Attitude · aircraft vs SITL")
    for key, label, color in (("roll_deg", "Roll", "#38bdf8"), ("pitch_deg", "Pitch", "#fbbf24")):
        if key in real:
            figure.add_trace(go.Scatter(x=real["time_s"], y=real[key], name=f"{label} aircraft", line={"color": color}))
        figure.add_trace(go.Scatter(x=sim["time_s"], y=sim[key], name=f"{label} SITL", line={"color": color, "dash": "dot"}))
    figure.update_yaxes(title_text="deg")
    figures["attitude"] = figure
    go, figure = _flight_deck_base_figure("Altitude and pack voltage · aircraft vs SITL")
    for key, label, color in (("altitude_m", "Altitude · m", "#34d399"), ("battery_v", "Pack · V", "#f87171")):
        if key in real:
            figure.add_trace(go.Scatter(x=real["time_s"], y=real[key], name=f"{label} aircraft", line={"color": color}))
        figure.add_trace(go.Scatter(x=sim["time_s"], y=sim[key], name=f"{label} SITL", line={"color": color, "dash": "dot"}))
    figures["altitude"] = figure
    for figure in figures.values():
        figure.update_xaxes(title_text="s from takeoff / release")
    return figures


def comparison_text(result):
    lines = [f"{result['log']}: {result['aircraft_parameter_count']} aircraft parameters; SITL values from the {result['simulation_parameter_source']}."]
    flights = result.get("flights") or []
    if flights:
        chosen = result.get("takeoff_s")
        listing = ", ".join(f"#{i} at {f['takeoff_s']:.0f} s ({f['airborne_s']:.0f} s)" + (" ← shown" if f["takeoff_s"] == chosen else "")
                            for i, f in enumerate(flights, 1))
        lines.append("Flights in log: " + listing + ".")
    hover = result.get("hover") or {}
    if hover.get("aircraft") and hover.get("simulation"):
        a, s = hover["aircraft"], hover["simulation"]
        lines.append("Median lift PWM after 5 s · aircraft FR/RL/FL/RR " + "/".join(f"{a['median_pwm'][k]:.0f}" for k in ("FR", "RL", "FL", "RR"))
                     + " vs SITL " + "/".join(f"{s['median_pwm'][k]:.0f}" for k in ("FR", "RL", "FL", "RR"))
                     + f" · front share of PWM above idle {100*a['front_share_pwm']:.1f} % vs {100*s['front_share_pwm']:.1f} %.")
    elif result.get("traces") is None and flights == []:
        lines.append("Parameter comparison only (no flight data in this file).")
    lines.append(f"{len(result['parameter_diff'])} flight-relevant parameters differ or exist only in SITL "
                 "(calibration, telemetry, hardware and simulator settings are left out).")
    return " ".join(lines)


def flight_time_origin(snapshot):
    """Simulator time of release (ground starts: free physics start); None before release.

    The run duration counts from this instant, so plots and messages use it as zero and the
    firmware startup before it appears at negative times.
    """
    release = (snapshot.get("report") or {}).get("release_at_s")
    if release is None and snapshot.get("free_time_s") is not None and snapshot.get("time_s") is not None:
        release = snapshot["time_s"]-snapshot["free_time_s"]
    if release is None:
        release = next((r["time_s"] for r in snapshot.get("history") or [] if not r.get("hold", True)), None)
    return release


def plot_key(view):
    """Which plot version a view needs: every 2 s of flight while live, once when it ends.

    The final version includes the run's status and row count, so samples that
    arrive after the last 2 s step of a run (finished, stopped or failed) are shown.
    """
    flight = view.get("directory") or view.get("run_id")
    if view.get("active"):
        return (flight, "live", int(((view.get("truth") or {}).get("time_s") or 0)/2))
    return (flight, "final", view.get("status"), view.get("rows_seen"))


def refreshed_figures(manager, cache, view, shown_key):
    """``(key, figures)`` when the page should show new plots, else None.

    ``view`` is the page's light snapshot; the figures are built from a full
    snapshot of the same page source, and keyed by that snapshot, so the key
    always matches the data the figures were built from.
    """
    if plot_key(view) == shown_key:
        return None
    full = manager.snapshot()
    key = plot_key(full)
    if key == shown_key:
        return None
    return key, cache.get_or_build(key, lambda: sitl_figures(full, fast=True))


def refresh_interval(*, own_active, launching, spectating, queued):
    """Seconds between page refreshes: 10 Hz for your own flight, 2 Hz while
    watching or queued, 1 Hz otherwise. Edits refresh at once regardless."""
    if own_active or launching:
        return .1
    if spectating or queued:
        return .5
    return 1.


PLOT_BACKGROUND, PLOT_GRID = "#111c27", "#202c38"
PLOT_COLORS = ["#76e6de", "#ffb86b", "#9aa8ff", "#ff8383", "#66e4a2", "#d7a6ff", "#ffd07d", "#8fd3ff"]


def sitl_figures(snapshot, fast=False):
    """The SITL flight plots: Plotly figures, or with ``fast`` the same figures as JSON dicts.

    The page uses ``fast``: building twelve validated Plotly figures takes about
    0.8 s per refresh (see fast_figure.py); tests check both give the same JSON.
    """
    def new_figure(title):
        go, figure = (fast_figure.go, fast_figure.FastFigure(title)) if fast else _flight_deck_base_figure(title)
        # Approved Fly plot style: flat panel colour, thin grid, cyan first.
        figure.update_layout(paper_bgcolor=PLOT_BACKGROUND, plot_bgcolor=PLOT_BACKGROUND,
                             font={"color": "#c9d6e3", "size": 11}, colorway=PLOT_COLORS)
        figure.update_xaxes(gridcolor=PLOT_GRID, zerolinecolor="#314352")
        figure.update_yaxes(gridcolor=PLOT_GRID, zerolinecolor="#314352")
        return go, figure
    truth = snapshot["history"]
    figures = {}
    origin = flight_time_origin(snapshot)
    zero = origin or 0.
    times = [r["time_s"]-zero for r in truth]
    for axis, index in [("Roll", 6), ("Pitch", 7)]:
        go, figure = new_figure(f"{axis} · FDM")
        figure.add_trace(go.Scatter(x=times,
                                   y=[math.degrees(r["state"][index]) for r in truth],
                                   name="FDM", line={"color": PLOT_COLORS[0]}))
        figure.update_yaxes(title_text="deg")
        figures[axis] = figure
    go, figure = new_figure("Firmware outputs")
    for index, label in enumerate(["Aileron", "Elevator", "Pusher", "Rudder"]):
        figure.add_trace(go.Scatter(x=times,
                                   y=[r["pwm"][index] for r in truth], name=label))
    figure.update_yaxes(title_text="PWM · µs")
    figures["PWM"] = figure
    go, figure = new_figure("Physical elevator")
    figure.add_trace(go.Scatter(x=times,
                               y=[math.degrees(r["control"]["de"]) for r in truth],
                               name="Elevator · deg", line={"color": "#fbbf24"}))
    manifest = snapshot.get("manifest")
    if manifest is not None:
        trim_control = (manifest.get("forward_trim") or {}).get("control", manifest["trim_control"])
        figure.add_hline(y=math.degrees(trim_control["de"]),
                         line_dash="dot", line_color="#94a3b8", annotation_text="Trim")
    figure.update_yaxes(title_text="Surface angle · deg")
    figures["Elevator"] = figure
    # Air-relative values come from the recorded rows (wind removed by the FDM); state[3:6] is
    # the inertial body velocity. Older recordings without them leave gaps.
    tas = [air_value(r, 0) for r in truth]
    speeds = [speed_values(r) for r in truth]
    go, figure = new_figure("FDM speed / altitude")
    for label, values in [("True airspeed · m/s", tas),
                          ("Groundspeed (horizontal) · m/s", [v["groundspeed"] for v in speeds]),
                          ("Inertial speed (3-D) · m/s", [v["inertial_speed"] for v in speeds]),
                          ("Altitude · m", [-r["state"][2] for r in truth])]:
        figure.add_trace(go.Scatter(x=times, y=values, name=label,
                                    visible=True if label.startswith(("True", "Altitude")) else "legendonly"))
    figures["Energy"] = figure
    go, figure = new_figure("Angle of attack · FDM")
    figure.add_trace(go.Scatter(x=times,
        y=[air_value(r, 1) if speed is not None and speed >= 1 else None for r, speed in zip(truth, tas)], name="Alpha"))
    figure.update_yaxes(title_text="deg · hidden below 1 m/s true airspeed")
    figures["Alpha"] = figure
    go, figure = new_figure("Pitch rate · FDM")
    figure.add_trace(go.Scatter(x=times,
        y=[math.degrees(r["state"][10]) for r in truth], name="q"))
    figure.update_yaxes(title_text="deg/s")
    figures["Pitch rate"] = figure
    go, figure = new_figure("Pusher command · firmware output mapped to FDM")
    figure.add_trace(go.Scatter(x=times,
        y=[100*r["control"]["throttle"] if r["control"].get("throttle") is not None else None
           for r in truth], name="Pusher"))
    figure.update_yaxes(title_text="Actuator command · %", range=[0, 105])
    figures["Pusher"] = figure
    go, figure = new_figure("Surface travel · physical FDM inputs")
    for name, field in [("Elevator", "de"), ("Aileron", "da"), ("Rudder", "dr")]:
        figure.add_trace(go.Scatter(x=times,
            y=[math.degrees(r["control"][field]) if r["control"].get(field) is not None else None
               for r in truth], name=name))
    limits = (snapshot.get("manifest") or {}).get("control_model", {}).get("assumed_travel_deg", {})
    for angle in sorted({v for value in limits.values() for v in (-value, value)}):
        figure.add_hline(y=angle, line_dash="dot", line_color="#94a3b8", annotation_text="Assumed limit")
    figure.update_yaxes(title_text="deg")
    figures["Surface travel"] = figure
    go, figure = new_figure("Body rates · FDM")
    for index, name in [(9, "p · roll"), (10, "q · pitch"), (11, "r · yaw")]:
        figure.add_trace(go.Scatter(x=times, y=[math.degrees(r["state"][index]) for r in truth], name=name))
    figure.update_yaxes(title_text="deg/s")
    figures["Body rates"] = figure
    go, figure = new_figure("Heading change / sideslip · FDM")
    initial_yaw = (manifest or {}).get("initial_state", [0]*12)[8]
    heading = []; previous = initial_yaw; accumulated = 0
    for row in truth:
        accumulated += math.remainder(row["state"][8]-previous, 2*math.pi)
        heading.append(math.degrees(accumulated)); previous = row["state"][8]
    figure.add_trace(go.Scatter(x=times, y=heading, name="Heading change"))
    figure.add_trace(go.Scatter(x=times,
        y=[air_value(r, 2) if speed is not None and speed >= 1 else None for r, speed in zip(truth, tas)], name="Sideslip β"))
    figure.update_yaxes(title_text="deg · measured β=0 only")
    figures["Yaw / sideslip"] = figure
    go, figure = new_figure("Doublet input · increment from trim")
    plan = (manifest or {}).get("doublet_plan")
    release = origin
    if plan and release is not None:
        scale = 100 if plan["unit"] == "fraction" else 1
        figure.add_trace(go.Scatter(x=times,
            y=[None if r["hold"] else scale*doublet_delta(plan, r["time_s"]-release) for r in truth],
            name="Requested", line={"dash": "dot", "shape": "hv"}))
        if plan.get("regime") == "hover":
            pilot = snapshot.get("pilot_inputs", [])
            figure.add_trace(go.Scatter(x=[r["time_s"]-zero for r in pilot],
                y=[None if r["time_s"] < release or r["channels"][plan["channel"]-1] is None or
                   (plan["name"] == "throttle_doublet" and not plan["start_s"]-1 <= r["time_s"]-release < plan["recovery_at_s"]) else
                   scale*(r["channels"][plan["channel"]-1]-plan["neutral_pwm"])/plan["pwm_per_unit"] for r in pilot],
                name="Measured pilot input · RC", line={"shape": "hv"}))
            if plan["unit"] == "deg":
                figure.add_trace(go.Scatter(x=times,
                    y=[None if r["hold"] else math.degrees(r["state"][6+plan["axis"]]) for r in truth], name="Actual attitude"))
            figure.update_layout(title_text=plan["label"] + " · command and RC readback")
            figure.update_yaxes(title_text="Attitude · deg" if plan["unit"] == "deg" else "Pilot input percentage points")
        else:
            figure.add_trace(go.Scatter(x=times,
                y=[None if r["hold"] else scale*((math.degrees(r["control"][plan["surface"]]) if plan["unit"] == "deg" else r["control"][plan["surface"]])-plan["trim_value"]) for r in truth], name="Actual"))
            figure.update_yaxes(title_text="Throttle percentage points" if scale == 100 else "Surface degrees")
        figure.update_xaxes(range=[plan["start_s"]-2, plan["recovery_at_s"]+3])
    figures["Doublet input"] = figure
    if (manifest or {}).get("parameter_overlay", {}).get("Q_ENABLE") or (manifest or {}).get("config", {}).get("flight_regime") == "hover":
        go, figure = new_figure("Quad lift motors · firmware outputs")
        for index, label in [(4, "FR · M1"), (7, "RR · M4"), (5, "RL · M2"), (6, "FL · M3")]:
            # Zero means no PWM signal during startup; retain raw records but
            # leave a gap on the motor plot instead of stretching its scale.
            figure.add_trace(go.Scatter(x=times,
                y=[r["pwm"][index] or None for r in truth], name=label, connectgaps=False))
        figure.update_yaxes(title_text="Lift PWM · µs")
        limits = lift_pwm_limits(manifest)
        if limits is not None:
            low, high = limits
            figure.update_yaxes(range=[low, high], autorange=False,
                                tickmode="array", tickvals=[low, (low+high)/2, high])
            for value, label, position in ((low, "Min", "top right"), (high, "Max", "bottom right")):
                figure.add_hline(y=value, line_dash="dot", line_color="#94a3b8",
                                 annotation_text=f"{label} · {value:g} µs", annotation_position=position)
            outside = sum(1 for row in truth for pwm in row["pwm"][4:8]
                          if pwm != 0 and not low <= pwm <= high)
            if outside:
                figure.add_annotation(x=.5, y=.5, xref="paper", yref="paper", showarrow=False,
                    text=f"{outside} motor samples outside limits · inspect raw recording",
                    font={"color": "#f87171"}, bgcolor="#0f172a")
        figures["PWM"] = figure
    for figure in figures.values():
        figure.update_layout(margin={"l": 42, "r": 14, "t": 72, "b": 34},
                             title={"y": .98, "x": .03})
        if origin is not None:
            figure.update_xaxes(title_text="Flight time [s] · 0 = release, startup negative")
            figure.add_vline(x=0, line_dash="dot", line_color="#475569")
    if fast:
        return {name: figure.to_plotly_json() for name, figure in figures.items()}
    return figures


# Commit the hosted image was built from (set by the Dockerfile); empty for local runs.
MODEL_VERSION = os.environ.get("FLIGHT_DECK_VERSION", "") if os.environ.get("FLIGHT_DECK_VERSION") != "unknown" else ""


def recording_versions(manifest):
    """Firmware and model version labels of the flight shown: the recording's own when it has them."""
    manifest = manifest or {}
    firmware = manifest.get("firmware")
    tag = (firmware.get("tag") if isinstance(firmware, dict) else None) or (manifest.get("config") or {}).get("firmware")
    firmware_text = f"ArduPlane {tag.removeprefix('Plane-')}" if tag else f"ArduPlane {FIRMWARE_VERSION}"
    commit = manifest.get("fdm_commit") if manifest else MODEL_VERSION
    model_text = commit[:7] if commit and commit != "unknown" else ""
    return firmware_text, model_text


def _browser_id():
    """This page's NiceGUI browser id (also the hosted session key), or None."""
    try:
        from nicegui import app
        return app.storage.browser.get("id")
    except (RuntimeError, AssertionError, KeyError):
        return None


def visitor_id(pool):
    """Session key: one shared session locally, one per browser on a hosted server."""
    if getattr(pool, "shared", True):
        return "local"
    from nicegui import app
    return app.storage.browser["id"]


def register_sitl_page(ui, pool, render_shell, *, public=False):
    """Register the Flight Deck. ``pool`` is a FlightPool or, for tests, a single SITLManager."""
    from nicegui import app as nicegui_app
    from .analyze_view import register_export_route
    register_export_route(nicegui_app)   # owner-issued, single-use CSV tokens (see analyze_view.py)
    from .session_pool import AlreadyQueuedError, QueuedError
    sessions = pool.session if hasattr(pool, "session") else (lambda owner: pool)
    # One cache per server: pages of the same flight (its pilot and spectators) share builds.
    figure_cache = getattr(pool, "figure_cache", None) or FigureCache()
    current_models = {name: aircraft_summary(load_aircraft_config(name, aerodynamics="tail_update_2026_10_07"))
                      for name in AIRCRAFT}
    # Plan shows the hardware of the selected pusher option; the profile and AeroDB are shared.
    plan_models = {(name, option): aircraft_summary(load_aircraft_config(name, aerodynamics="tail_update_2026_10_07", pusher=option))
                   for name in AIRCRAFT for option in pusher_options(name)}
    @ui.page("/embed")
    @ui.page("/")
    @ui.page("/sitl")
    def sitl_page():
        manager = sessions(visitor_id(pool))
        shell = render_shell(ui, fly_views=True)
        deferred = []

        def info_note(ui, label, text=""):
            note = DeferredText(_info_note(ui, label, text))
            deferred.append(note)
            return note
        queued_setup = getattr(manager, "queued_setup", None)
        preset = queued_setup if isinstance(queued_setup, FlightSetup) else \
            FlightSetup(**(manager.snapshot(include_history=False).get("flight_setup") or {}))
        if preset.aircraft not in AIRCRAFT:   # an earlier recording; its aircraft cannot be planned here
            preset = FlightSetup()
        with ui.dialog() as history_dialog, ui.card().classes("fd-panel text-slate-200 w-full max-w-xl p-5 gap-4"):
            with ui.row().classes("w-full items-center justify-between"):
                ui.label("Recorded flights").classes("text-lg font-semibold")
                ui.button(icon="close", on_click=history_dialog.close, color=None).props('flat round dense aria-label="Close recordings"')
            ui.label("Review the last physical state, messages and plots. Recording controls are read-only.").classes("fd-muted text-sm")
            recording = ui.select(manager.completed_runs(), label="Recorded flights").props("dark filled dense").classes("w-full")
            with ui.row().classes("w-full gap-2"):
                open_recording = ui.button("Open recording", icon="history", color=None).props("unelevated no-caps").classes("fd-primary-button")
                analyze_recording = ui.button("Analyze", icon="query_stats", color=None).props("outline no-caps").classes("fd-quiet-button")
        embedded = ui.context.client.request.url.path == "/embed"
        if embedded:
            ui.add_body_html('''<script>
            (() => {
              let previous = 0;
              const origins = ['https://www.arrowair.com', 'https://arrowair.com', location.origin];
              if (window.parent === window) return;
              let parentOrigin;
              try { parentOrigin = new URL(document.referrer || location.origin).origin; } catch { return; }
              if (!origins.includes(parentOrigin)) return;
              const connect = () => {
                const root = document.querySelector('.fd-embed');
                if (!root) { requestAnimationFrame(connect); return; }
                new ResizeObserver(() => {
                  const height = Math.ceil(root.getBoundingClientRect().height);
                  if (height === previous) return;
                  previous = height;
                  window.parent.postMessage({type:'arrow-flight-deck:size',height}, parentOrigin);
                }).observe(root);
              };
              connect();
            })();
            </script>''')
        with ui.column().classes("fd-console fd-workspace fd-fly-page w-full gap-0" + (" fd-embed" if embedded else "")) as workspace:
            # Plan header: what is being planned, the firmware, recordings and reset.
            with ui.element("div").classes("fd-plan-top w-full") as plan_top:
                ui.label("Flight plan").classes("fd-plan-top-title")
                plan_crumb = ui.label("").classes("fd-plan-crumb")
                plan_scope = ui.label("").classes("fd-plan-scope").props('role="status"')
                ui.element("span").classes("fd-plan-top-space")
                with ui.row().classes("items-center gap-1 no-wrap fd-firmware-note"):
                    ui.icon("memory", size="16px")
                    ui.label(f"ArduPilot {FIRMWARE_VERSION}")
                    info_note(ui, "ArduPilot firmware information", f"Runs the official ArduPlane {FIRMWARE_VERSION} executable on " + ("the simulation server" if public else "this computer") + " using Software-in-the-Loop (SITL). ArduPilot runs its state estimator, flight modes and controllers, and supplies the motor and servo outputs. The Spearhead model supplies simulated sensors and aircraft physics. Binary identity and firmware version are checked before flight; the exact commit and binary hash are recorded. The aircraft model remains provisional.")
                progress = ui.label("").classes("fd-plan-progress")
                history_button = ui.button("Recorded flights", icon="history", on_click=history_dialog.open, color=None).props('flat dense no-caps aria-label="Recorded flights"').classes("fd-quiet-button fd-plan-history")
                back_to_flight = ui.button("Back to flight", icon="flight", color=None).props("flat dense no-caps").classes("fd-quiet-button")
                reset_button = ui.button("Reset defaults", icon="restart_alt", color=None).props('flat dense no-caps aria-label="Reset defaults"').classes("fd-quiet-button fd-plan-reset")
            workflow_steps = []
            queue_banner = ui.label("").classes("w-full fd-notice fd-notice-queue").props('role="status" aria-live="polite"')
            queue_banner.set_visibility(False)
            # Flight line: aircraft, flight, phase, mode, arming, time, pace, link and actions.
            with ui.element("div").classes("fd-line w-full").props('role="region" aria-label="Flight status"') as flight_panel:
                aircraft_tag = ui.label("PT1.5").classes("fd-line-aircraft")
                flight_name = ui.label("").classes("fd-line-flight")
                with ui.row().classes("items-center gap-1 no-wrap min-w-0 fd-line-phase"):
                    flight_title = ui.label("").classes("fd-line-title").props('role="status" aria-live="polite"')
                    flight_detail = info_note(ui, "Flight phase information")
                current_mode = ui.label("—").classes("fd-line-modetext").props('aria-label="Firmware flight mode"')
                arm_state = ui.label("ARMING UNKNOWN").classes("fd-arm-badge fd-arm-unknown").props('role="status" aria-live="polite"')
                with ui.element("div").classes("fd-line-clock"):
                    with ui.row().classes("items-baseline gap-2 no-wrap"):
                        flight_duration = ui.label("").classes("fd-line-time").props('aria-label="Flight time"')
                        display_scope = ui.label("").classes("fd-line-scope")
                    flight_progress = ui.linear_progress(value=0, show_value=False, size="3px").classes("fd-line-progress")
                with ui.row().classes("items-center gap-1 no-wrap fd-line-pace") as pace_panel:
                    pace_readout = ui.label("").classes("fd-line-meta").props(
                        'aria-label="Simulation speed" title="Simulation speed: 1.00× means one simulated second takes one real second. '
                        'It measures the recent simulation clock against wall time and does not change physics or controller timing."')
                link_status = ui.label("Link: offline").classes("fd-line-link")
                with ui.row().classes("items-center gap-2 no-wrap fd-line-actions"):
                    plan_toggle = ui.button("Plan", icon="tune", color=None).props('flat dense no-caps aria-expanded="false"').classes("fd-line-plan")
                    history_mini = ui.button(icon="history", on_click=history_dialog.open, color=None).props('flat dense round aria-label="Recorded flights"').classes("fd-line-history")
                    with history_mini:
                        ui.tooltip("Recorded flights")
                    plan_again = ui.button("Plan another flight", icon="add", color=None).props("flat dense no-caps").classes("fd-line-plan")
                    analyze_short = ui.button("Analyze", icon="query_stats", color=None).props('flat dense no-caps aria-label="Analyze this recording"').classes("fd-line-plan")
                    start_short = ui.button("Start", icon="play_arrow", color=None).props("unelevated dense no-caps").classes("fd-line-start")
                    stop = ui.button("Stop", icon="stop", color=None).props('outline dense no-caps').classes("fd-line-stop")
            # View in Fly from Analyze: a recording frozen at one sample. Never live, never a new flight.
            with ui.row().classes("w-full fd-frozen items-center gap-3 no-wrap") as frozen_panel:
                ui.icon("pause_circle", size="20px").props('aria-hidden="true"')
                frozen_text = ui.label("").classes("grow min-w-0").props('role="status"')
                frozen_back = ui.button("Back to Analyze", icon="arrow_back", color=None).props("outline dense no-caps").classes("fd-quiet-button")
                frozen_release = ui.button("Show end of recording", color=None).props("flat dense no-caps").classes("fd-quiet-button")
            frozen_panel.set_visibility(False)
            # Alerts: critical, operational and one merged model-coverage line with its details on demand.
            with ui.element("div").classes("fd-notice w-full") as notice:
                critical_alert = ui.label("").classes("fd-notice-critical").props('role="alert"')
                operational_alert = ui.label("").classes("fd-notice-warn").props('role="status" aria-live="polite"')
                model_line = ui.label("").classes("fd-notice-model")
                notice_quiet = ui.label("").classes("fd-notice-quiet")
                model_toggle = ui.button("Model notes", color=None).props('flat dense no-caps icon-right="chevron_right" aria-expanded="false"').classes("fd-notice-button")
            with ui.element("div").classes("fd-notice-details w-full") as model_panel:
                model_details = ui.label("").classes("whitespace-pre-line")
            model_panel.set_visibility(False)
            with ui.row().classes("w-full fd-subline fd-startup items-center gap-3") as startup_panel:
                ui.spinner(size="18px", color="cyan-3")
                with ui.column().classes("grow gap-0 min-w-0"):
                    startup_title = ui.label("").classes("fd-subline-title").props('role="status" aria-live="polite"')
                    startup_detail = ui.label("").classes("fd-subline-text")
                with ui.column().classes("gap-0 items-end fd-startup-time"):
                    startup_elapsed = ui.label("").classes("fd-subline-text fd-num")
                    startup_estimate = ui.label("").classes("fd-subline-text")
            with ui.row().classes("w-full fd-subline fd-health items-center") as readiness_panel:
                gps_status = ui.label("GPS: unknown")
                ekf_status = ui.label("EKF: unknown")
                system_status = ui.label("System: unknown")
                battery_status = ui.label("Simulated battery: unknown")
                info_note(ui, "Aircraft readiness information", "Connection shows whether fresh simulator and firmware data are arriving. GPS provides position; navigation readiness comes from the firmware's EKF state estimator. Check messages for the reasons behind failed pre-arm checks. Battery values appear only when the simulated firmware supplies them.")
                control_hint = ui.label("").classes("fd-control-hint")
            with ui.row().classes("w-full fd-subline items-center gap-3 fd-mode-row") as mode_controls:
                mode_select = ui.select(QUADPLANE_MODES, value=18, label="Requested mode").props("dark outlined dense").classes("w-64")
                mode_help = info_note(ui, "Flight mode information", MODE_HELP[18])
                apply_mode = ui.button("Change mode", icon="swap_horiz", color=None).props("flat dense no-caps").classes("fd-quiet-button")
                command_status = ui.label("").classes("text-sm")
            error = ui.label("").classes("w-full fd-notice fd-notice-error whitespace-pre-wrap").props('role="alert"')
            FlyViewer, FlyInstruments, FlyTables = viewer_elements()

            def rail_title(icon, text):
                with ui.row().classes("items-center no-wrap fd-plan-h2"):
                    ui.icon(icon, size="20px").props('aria-hidden="true"')
                    ui.label(text)

            def rail_label(text):
                return ui.label(text).classes("fd-plan-label")

            def rail_value(name, info=None, notes=None):
                with ui.row().classes("fd-plan-value no-wrap"):
                    with ui.row().classes("items-center gap-1 no-wrap min-w-0"):
                        ui.label(name)
                        if info is not None:
                            note = info_note(ui, f"{name} information", info)
                            if notes is not None:
                                notes.append(note)
                    return ui.label("—").classes("fd-plan-value-text")

            field = "dark outlined dense options-dense hide-bottom-space"

            class PlanNumber(ui.number):
                """A number field that keeps what was typed; FlightSetup.validate explains a value out
                of range instead of the field changing it. min/max stay as input hints."""

                def sanitize(self):
                    pass
            # One grid for both pages: the plan columns and sequence join the aircraft in Plan; the
            # instrument column joins it in Fly. The same 3D view is moved, never created twice.
            with ui.element("div").classes("fd-main w-full"):
                with ui.element("section").classes("fd-plan-rail fd-plan-specs").props('aria-label="Aircraft and model"'):
                    with ui.element("div").classes("fd-plan-group"):
                        rail_title("flight", "Aircraft")
                        rail_label("Airframe")
                        aircraft = ui.select(AIRCRAFT, value=preset.aircraft).props(field + ' aria-label="Aircraft"').classes("w-full fd-plan-field")
                        spec_mass = rail_value("Mass · estimate", "Estimated from hover throttle and the motor manufacturer's thrust. The aircraft has not been weighed.")
                        spec_tail = rail_value("Tail incidence", "Set on the aircraft. Its effect comes from CFD differences for 17–28 m/s and small angles of attack; outside, the nearest value is held.")
                        voltage_notes = []
                        spec_voltage = rail_value("Nominal voltage", "", voltage_notes)
                        spec_voltage_note = voltage_notes[0]
                    with ui.element("div").classes("fd-plan-group"):
                        rail_title("settings_input_component", "Propulsion")
                        lift_heading = rail_label("Lift ×4")
                        with ui.element("button").classes("fd-plan-part").props('type="button" aria-pressed="false"') as lift_part:
                            lift_part_main = ui.label("—").classes("fd-plan-part-main")
                            lift_part_sub = ui.label("").classes("fd-plan-part-sub")
                        rail_label("Pusher")
                        with ui.element("button").classes("fd-plan-part").props('type="button" aria-pressed="false"') as pusher_part:
                            pusher_part_main = ui.label("—").classes("fd-plan-part-main")
                            pusher_part_sub = ui.label("").classes("fd-plan-part-sub")
                        pusher = ui.select(PUSHERS, value=preset.pusher).props(field + ' aria-label="Pusher motor option"').classes("w-full fd-plan-field fd-plan-pusher")
                    with ui.element("div").classes("fd-plan-group"):
                        rail_title("adjust", "Mass properties")
                        rail_label("CG preset")
                        cg_case = ui.select({case["id"]: case["label"].split(" (")[0] for case in plan_view.cg_cases()},
                                            value=preset.cg_case).props(field + ' aria-label="CG preset"').classes("w-full fd-plan-field")
                        spec_cg_x = rail_value("CG x")
                        spec_margin = rail_value("Static margin", "Approximate stick-fixed static margin at 22 m/s true airspeed in standard air at Ankara, from the backend case definition (October AeroDB with the −2° tail increments); not a measured value.")
                        cg_warning = ui.label("").classes("fd-plan-warn-text")
                        with ui.element("div").classes("fd-plan-cg-track").props('role="img"') as cg_track:
                            cg_dot = ui.element("i")
                        with ui.row().classes("fd-plan-ends no-wrap"):
                            ui.label("Aft")
                            ui.label("Forward")
                        ui.label("Position among the defined cases; forward is not better.").classes("fd-plan-small")
                    with ui.expansion("Model details").classes("w-full fd-plan-details").props("dense") as model_details_panel:
                        cg_summary = ui.label("").classes("fd-plan-small fd-num")
                        detail_rows = {key: rail_value(label) for key, label in (
                            ("cg_z", "CG z"), ("lift_esc", "Lift ESC"), ("pusher_esc", "Pusher ESC"),
                            ("limit", "Pusher output limit"), ("current", "Pusher current limit"),
                            ("inertia", "Inertia Ixx / Iyy / Izz"), ("aero", "AeroDB"), ("reynolds", "Reynolds number"), ("visual", "3D model"))}
                        with ui.row().classes("w-full items-center gap-1 no-wrap") as cg_card_row:
                            cg_card_label = ui.label("").classes("fd-plan-small")
                            info_note(ui, "CG summary information", "For the selected CG, pusher motor and atmosphere with the October AeroDB: stick-fixed static margin at 22 m/s true airspeed trim, elevator trim at 20/22/24 m/s with ±30° travel, pusher command and current at 22 m/s, and the busiest lift rotor's thrust as a fraction of its thrust at 95 % spin in static hover. Elevator beyond ±15° relies on extrapolated control data. These are model estimates, not a measured CG envelope.")
                        detail_note = ui.label("").classes("fd-plan-small")
                viewer = FlyViewer().classes("fd-main-viewer")
                instruments = FlyInstruments().classes("fd-aside")
                with ui.element("section").classes("fd-plan-seq").props('aria-label="Flight sequence"'):
                    with ui.row().classes("w-full items-baseline no-wrap fd-plan-seq-head"):
                        ui.label("Flight sequence").classes("fd-plan-h2")
                        seq_time = ui.label("").classes("fd-plan-seq-time")
                    seq_steps = ui.html("", sanitize=False).classes("w-full")
                    seq_note = ui.label("").classes("fd-plan-small fd-plan-seq-note")
                with ui.element("section").classes("fd-plan-rail fd-plan-settings").props('aria-label="Flight setup"'):
                    with ui.element("div").classes("fd-plan-group"):
                        rail_title("tune", "Flight setup")
                        rail_label("Start position")
                        initial_point = ui.select(POINTS[preset.aircraft], value=preset.initial_point).props(field + ' aria-label="Start position"').classes("w-full fd-plan-field")
                        with ui.row().classes("items-center gap-1 no-wrap"):
                            rail_label("Maneuver")
                            setup_hint = info_note(ui, "Flight setup information")
                        maneuver = ui.select(maneuver_options(preset.aircraft, preset.initial_point),
                                             value=preset.maneuver).props(field + ' aria-label="Maneuver"').classes("w-full fd-plan-field")
                        duration_label = rail_label("Duration · s")
                        with ui.row().classes("fd-plan-stepper no-wrap"):
                            duration_down = ui.button("−", color=None).props('flat dense aria-label="Shorter by 5 s"').classes("fd-plan-step")
                            duration = PlanNumber(value=preset.duration_s, min=15, max=600, step=5).props(
                                'dark borderless dense hide-bottom-space input-class="text-center" aria-label="Flight duration in seconds"').classes("grow")
                            duration_up = ui.button("+", color=None).props('flat dense aria-label="Longer by 5 s"').classes("fd-plan-step")
                        duration_note = ui.label("").classes("fd-plan-small")
                        plan_summary = ui.label("").classes("fd-plan-small fd-plan-summary")
                        with ui.expansion("Start conditions & parameters").classes("w-full fd-plan-details").props("dense") as advanced_settings:
                            with ui.column().classes("w-full gap-0"):
                                speed_label = rail_label("Initial true airspeed · m/s TAS")
                                speed = PlanNumber(value=preset.speed_m_s, min=0, max=30, step=1).props(field + ' aria-label="Initial true airspeed in metres per second"').classes("w-full fd-plan-field")
                                speed_text = ui.label("").classes("fd-plan-small fd-num")
                            with ui.column().classes("w-full gap-0") as transition_choices:
                                transition_label = rail_label("Forward parameters")
                                transition_parameters = ui.select(TRANSITION_PARAMETERS, value=preset.transition_parameters).props(field + ' aria-label="Forward parameters"').classes("w-full fd-plan-field")
                            ui.label("Named start positions use their own height or speed; editing one selects the custom position. Controller parameters stay frozen.").classes("fd-plan-small")
                    with ui.element("div").classes("fd-plan-group"):
                        with ui.row().classes("items-center gap-1 no-wrap"):
                            rail_title("air", "Environment")
                            info_note(ui, "Environment information", f"The air follows the 1976 standard atmosphere up from the airfield. A temperature other than standard shifts the whole profile; the airfield keeps the standard pressure of its elevation (QNH 1013.25 hPa). Density then follows the aircraft's height during the flight. Wind from is meteorological: the direction the wind blows from, clockwise from north. From 0° the air moves south. A forward start is trimmed in the moving air and drifts with it; hover and ground starts meet the wind in one step at release. The gust is a 1-cosine gust added to the steady wind in the same direction; it starts {GUST_START_S:g} s after release (ground starts: after lift spin-up) and lasts {GUST_DURATION_S:g} s. Its timing is fixed.")
                        rail_label("Atmosphere")
                        atmosphere = ui.select(ATMOSPHERES, value=preset.atmosphere).props(field + ' aria-label="Atmosphere preset"').classes("w-full fd-plan-field")
                        with ui.element("div").classes("fd-plan-pair"):
                            with ui.column().classes("gap-0 min-w-0"):
                                rail_label("Airfield · m AMSL")
                                elevation = PlanNumber(value=preset.elevation_m, min=ELEVATION_RANGE_M[0], max=ELEVATION_RANGE_M[1], step=25).props(field + ' aria-label="Airfield elevation in metres above mean sea level"').classes("w-full fd-plan-field")
                            with ui.column().classes("gap-0 min-w-0"):
                                rail_label("Air temp. · °C")
                                temperature = PlanNumber(value=shown_temperature(preset), min=TEMPERATURE_RANGE_C[0], max=TEMPERATURE_RANGE_C[1], step=1).props(field + ' aria-label="Outside air temperature at the airfield in degrees Celsius"').classes("w-full fd-plan-field")
                            with ui.column().classes("gap-0 min-w-0"):
                                altitude_label = rail_label("Initial height · m AGL")
                                altitude = PlanNumber(value=preset.altitude_m, min=6, max=110, step=1).props(field + ' aria-label="Initial height in metres above ground"').classes("w-full fd-plan-field")
                            with ui.column().classes("gap-0 min-w-0"):
                                amsl_label = rail_label("Initial altitude")
                                amsl_text = ui.label("—").classes("fd-plan-derived fd-num")
                        with ui.element("dl").classes("fd-plan-air").props('aria-label="Air at the start of the flight"'):
                            air_readouts = {}
                            for key, name in (("density", "Density"), ("density_altitude", "Density alt."), ("pressure", "Pressure")):
                                with ui.element("div"):
                                    ui.html(name, tag="dt", sanitize=False)
                                    with ui.element("dd").classes("fd-num"):
                                        air_readouts[key] = ui.label("—")
                        air_text = ui.label("").classes("fd-plan-small fd-num")
                        air_error = ui.label("").classes("fd-plan-warn-text").props('role="alert"')
                        with ui.element("div").classes("fd-plan-pair") as condition_choices:
                            with ui.column().classes("gap-0 min-w-0"):
                                rail_label("Wind · m/s")
                                wind_speed = PlanNumber(value=preset.wind_speed_m_s, min=0, max=15, step=1).props(field + ' aria-label="Wind speed in metres per second"').classes("w-full fd-plan-field")
                            with ui.column().classes("gap-0 min-w-0"):
                                rail_label("Wind from · °")
                                wind_from = PlanNumber(value=preset.wind_from_deg, min=0, max=359, step=15).props(field + ' aria-label="Wind from, degrees"').classes("w-full fd-plan-field")
                            with ui.column().classes("gap-0 min-w-0"):
                                rail_label("Gust · m/s")
                                gust = PlanNumber(value=preset.gust_m_s, min=0, max=10, step=1).props(field + ' aria-label="Gust in metres per second"').classes("w-full fd-plan-field")
                            ui.label(f"At {GUST_START_S:g} s · {GUST_DURATION_S:g} s · added to the wind").classes("fd-plan-small fd-plan-gust-note")
                        wind_text = ui.label("").classes("fd-plan-small")
                        gust_text = ui.label("").classes("fd-plan-warn-text")
                    with ui.element("div").classes("fd-plan-group"):
                        with ui.row().classes("w-full items-center no-wrap"):
                            rail_title("bolt", "Failure injection")
                            ui.space()
                            failure_on = ui.switch(value=preset.failure != "none").props('dense color="red-4" aria-label="Failure injection"').classes("fd-plan-switch")
                        failure_off = ui.label("No failure").classes("fd-plan-small")
                        with ui.column().classes("w-full gap-0") as failure_fields:
                            rail_label("Component")
                            failure = ui.select({key: label for key, label in FAILURES.items() if key != "none"},
                                                value=preset.failure if preset.failure != "none" else "lift_fr_out").props(field + ' aria-label="Failure component"').classes("w-full fd-plan-field")
                            rail_label("Cut at · s")
                            failure_time = PlanNumber(value=preset.failure_time_s, min=0, max=600, step=1).props(field + ' aria-label="Failure time in seconds"').classes("w-full fd-plan-field")
                            failure_text = ui.label("").classes("fd-plan-fault-text")
                        failure_cleared = ui.label("").classes("fd-plan-warn-text").props('role="status"')
                        failure_unavailable = ui.label("").classes("fd-plan-small")
            # Plan status bar: readiness, the reasons behind it, Save plan and Start.
            with ui.element("div").classes("fd-plan-bar w-full").props('role="region" aria-label="Plan status"') as plan_bar:
                plan_icon = ui.icon("check_circle").classes("fd-plan-state-icon").props('aria-hidden="true"')
                with ui.column().classes("gap-0 min-w-0 fd-plan-state"):
                    plan_state = ui.label("").classes("fd-plan-state-title").props('role="status" aria-live="polite"')
                    plan_detail = ui.label("").classes("fd-plan-state-detail")
                with ui.button(icon="notes", color=None).props('flat dense no-caps aria-haspopup="menu"').classes("fd-quiet-button fd-plan-notes") as plan_notes_button:
                    plan_notes_text = ui.label("Notes").classes("fd-plan-notes-text")
                    with ui.menu().props('anchor="top right" self="bottom right"').classes("fd-plan-notes-menu"):
                        plan_notes = ui.html("", sanitize=False).classes("fd-plan-notes-list")
                info_note(ui, "Flight timing information", "Startup usually takes 1–2 minutes before the flight clock starts. Flight duration is simulated time; real time depends on computer speed. " + ("Your flight stops shortly after you close this page. Stop flight ends it at once." if public else "Closing this tab keeps the simulator running. Stop flight ends the run."))
                save_plan = ui.button("Save plan", icon="download", color=None).props('flat no-caps aria-label="Save plan as JSON"').classes("fd-quiet-button fd-plan-save")
                leave_queue = ui.button("Leave queue", icon="close", color=None).props("outline no-caps").classes("fd-line-stop")
                start = ui.button("Start flight", icon="play_arrow", color=None).props("unelevated no-caps").classes("fd-primary-button")
            # Analyze: Overview and Data Explorer of this visitor's completed recordings (on request only).
            from .analyze_view import AnalyzeController, analyze_element
            with ui.element("section").classes("fd-analyze w-full").props('aria-label="Analyze"'):
                analyze = analyze_element()()
            with ui.element("div").classes("fd-extra fd-engineering w-full").props('aria-label="Engineering values"') as engineering_panel:
                engineering_readouts, engineering_units = {}, {}
                for key, label, unit, explanation in ENGINEERING_ITEMS:
                    with ui.element("div").classes("fd-eng-cell").props(f'title="{explanation}"'):
                        ui.label(label).classes("fd-eng-label")
                        with ui.row().classes("items-baseline gap-1 no-wrap"):
                            engineering_readouts[key] = ui.label("—").classes("fd-eng-value")
                            engineering_units[key] = ui.label(unit).classes("fd-unit")
                with ui.element("div").classes("fd-eng-wide"):
                    values_status = ui.label("WAITING FOR FLIGHT DATA").classes("fd-eyebrow")
                    value_readouts = {}
                    with ui.row().classes("gap-x-6 gap-y-1 items-baseline") as values_panel:
                        for key in MORE_VALUES:
                            with ui.row().classes("items-baseline gap-2 no-wrap"):
                                ui.label(VALUE_LABELS[key]).classes("fd-eng-label")
                                value_readouts[key] = ui.label("—").classes("fd-eng-value")
                    truth_readout = ui.label("Firmware estimate: —").classes("fd-eng-note")
            # The figures (and the Plotly library) are created the first time the Plots view opens,
            # so the flight view does not load or lay out charts it does not show.
            plots_panel = ui.element("div").classes("fd-extra fd-plots w-full").props('aria-label="Flight plots"')
            plots = {}
            tables = FlyTables().classes("w-full")
            with ui.element("div").classes("fd-footer w-full"):
                ui.label(f"ArduPlane {FIRMWARE_VERSION}")
                ui.label("/").classes("fd-footer-sep")
                source_label = ui.label("SITL").classes("fd-footer-source")
                with ui.row().classes("items-center gap-1 no-wrap fd-footer-model"):
                    model_scope = ui.label("PT1.5 · visual model").classes("fd-footer-scope")
                    hardware_note = info_note(ui, "3D model and simulated hardware information")
                ui.element("span").classes("fd-footer-space")
                ui.label("Drag to orbit · ⌘ / Ctrl + wheel to zoom · arrow keys rotate").classes("fd-footer-hint")
            with ui.column().classes("w-full gap-0 fd-detail-tabs"):
                with ui.tabs().props("no-caps inline-label align=left dense").classes("w-full") as detail_tabs:
                    overview_tab = ui.tab("Overview", icon="fact_check")
                    messages_tab = ui.tab("Messages", icon="chat_bubble_outline")
                    model_tab = ui.tab("Technical details", icon="tune")
                    compare_tab = ui.tab("Compare with aircraft", icon="compare_arrows")
                    compare_tab.set_visibility(not public)
                with ui.tab_panels(detail_tabs, value=overview_tab).props("animated=false").classes("w-full bg-transparent"):
                    with ui.tab_panel(overview_tab).classes("p-4 gap-3"):
                        ui.label("Understanding this flight").classes("fd-section-title")
                        overview_context = ui.label("").classes("text-sm fd-body-text")
                        report = ui.label("").classes("text-sm")
                        timing = ui.label("").classes("text-sm")
                        with ui.element("div").classes("fd-result-metrics w-full") as metrics_panel:
                            metric_readouts = {}
                            metric_labels = {}
                            for key, label in [("longest_forward_without_lift_s", "Accepted forward interval"),
                                               ("peak_abs_pitch_deg", "Peak pitch magnitude"),
                                               ("altitude_loss_m", "Maximum altitude loss"),
                                               ("hover_peak_abs_pitch_deg", "Initial hover peak pitch")]:
                                with ui.column().classes("gap-1"):
                                    metric_labels[key] = ui.label(label).classes("fd-muted text-xs")
                                    metric_readouts[key] = ui.label("—").classes("text-lg fd-num")
                        metrics_note = ui.label("Forward acceptance covers a sustained interval. The pitch and altitude extremes cover the whole released flight; initial hover covers its first 10 s.").classes("fd-muted text-xs")
                        with ui.row().classes("items-center gap-1"):
                            ui.label("How the test is assessed").classes("fd-muted text-sm")
                            acceptance_note = info_note(ui, "Test assessment information")
                    with ui.tab_panel(messages_tab).classes("p-3 gap-3"):
                        with ui.row().classes("w-full items-center justify-between"):
                            message_count = ui.label("No firmware messages yet.").classes("fd-muted text-xs")
                            message_filter = ui.select(["All messages", "Warnings and errors"], value="Warnings and errors", label="Show").props("dark filled dense").classes("w-56")
                        message_table = ui.table(columns=[
                            {"name": "time", "label": "Time", "field": "time", "align": "left"},
                            {"name": "level", "label": "Severity", "field": "level", "align": "left"},
                            {"name": "source", "label": "Source", "field": "source", "align": "left"},
                            {"name": "text", "label": "Message", "field": "text", "align": "left", "style": "white-space: normal"},
                        ], rows=[], row_key="id", pagination=5).props("dark flat dense wrap-cells").classes("w-full")
                        message_table.add_slot('body-cell-level', '<q-td :props="props"><q-badge :color="props.row.severity <= 3 ? \'red\' : props.row.severity === 4 ? \'amber-9\' : \'blue-grey\'">{{ props.value }}</q-badge></q-td>')
                    with ui.tab_panel(compare_tab).classes("p-4 gap-3"):
                        ui.label("Compare this run with the real aircraft").classes("fd-section-title")
                        ui.label("Give a DataFlash log (.BIN) to overlay lift outputs, attitude and altitude from takeoff and to compare parameters, "
                                 "or a .param file for parameters only. Open the SITL run to compare first (current or Recorded flights).").classes("fd-muted text-xs")
                        with ui.row().classes("w-full items-end gap-3"):
                            compare_path = ui.input("File path on this computer", placeholder="~/Downloads/00000017.BIN").props("dark outlined dense").classes("grow min-w-0")
                            compare_flight = ui.number("Flight in log (0 = last)", value=0, min=0, max=50, step=1).props("dark outlined dense").classes("w-48")
                            compare_button = ui.button("Compare", icon="compare_arrows", color=None).props("flat no-caps").classes("fd-quiet-button")
                        compare_upload = ui.upload(label="…or upload a .BIN / .param file", auto_upload=True,
                                                   max_file_size=600_000_000).props("dark flat bordered accept=.bin,.BIN,.param,.parm,.params,.txt").classes("w-full")
                        compare_status = ui.label("").classes("text-sm")
                        with ui.element("div").classes("grid grid-cols-1 lg:grid-cols-2 w-full gap-3"):
                            from .visible_plotly import VisiblePlotly
                            compare_plots = {name: VisiblePlotly({"data": [], "layout": {}}).classes("w-full") for name in ("lift", "attitude", "altitude")}
                        for plot in compare_plots.values():
                            plot.set_visibility(False)
                        compare_table = ui.table(columns=[
                            {"name": "name", "label": "Parameter", "field": "name", "align": "left", "sortable": True},
                            {"name": "aircraft", "label": "Aircraft", "field": "aircraft", "align": "right"},
                            {"name": "simulation", "label": "SITL run", "field": "simulation", "align": "right"},
                            {"name": "status", "label": "", "field": "status", "align": "left"},
                        ], rows=[], row_key="name", pagination=15).props("dark flat dense").classes("w-full")
                        compare_table.set_visibility(False)
                    with ui.tab_panel(model_tab).classes("p-4 gap-3"):
                        ui.label("Simulator & data versions").classes("font-semibold")
                        aircraft_readout = DeferredText(ui.label("").classes("fd-muted text-sm break-all"))
                        deferred.append(aircraft_readout)
                        ui.separator()
                        with ui.row().classes("items-center gap-1"):
                            ui.label("Aircraft & model assumptions").classes("font-semibold")
                            mode_limits = info_note(ui, "Aircraft model information")
                        mode_scope = ui.label("").classes("text-sm fd-body-text")
                        cg_readout = ui.label("").classes("text-sm fd-num fd-body-text")
                        trim_readout = ui.label("").classes("text-sm")
                        with ui.row().classes("items-center gap-1"):
                            ui.label("Control travel & measured coverage").classes("text-sm fd-body-text")
                            travel_readout = info_note(ui, "Control coverage information")
                        aero_readout = ui.label("").classes("text-sm fd-num fd-body-text")
                        ui.separator()
                        ui.label("Run information").classes("font-semibold")
                        connection = ui.label("Firmware not running").classes("fd-num text-xs fd-body-text")
                        run_label = ui.label("").classes("fd-muted text-xs break-all")
        # Session status in the header (or the flight line when embedded), separate from the flight phase.
        if shell is not None:
            with shell["side"]:
                status = ui.label("READY").classes("fd-session-status").props('role="status"')
        else:
            with flight_panel:
                status = ui.label("READY").classes("fd-session-status").props('role="status"')

        launch_pending = [False]

        interval = [.1]
        launch_started = [None]

        def launch_blocker(view=None):
            """Why a new flight cannot be submitted now, or None. Start and Fly again share it."""
            view = manager.snapshot(include_history=False) if view is None else view
            if launch_pending[0]:
                return "Starting…"
            if getattr(pool, "refusal_text", None):
                return pool.refusal_text
            if view.get("queue_position"):
                return "Your plan is queued. Leave the queue to change it."
            if view.get("active"):
                return "Another flight is shown." if view.get("spectating") else "A flight is running."
            try:
                selected_setup()
            except ValueError as exc:
                return str(exc)
            return None

        async def start_clicked():
            # One handler for Plan's Start and the flight line's Start / Fly again. The state is read
            # again here: a click from a page that has not refreshed yet must not submit.
            reason = launch_blocker()
            if reason is not None:
                if not launch_pending[0]:
                    ui.notify(reason, type="warning")
                return
            setup = selected_setup()   # the exact snapshot that is submitted
            launch_pending[0] = True
            launch_started[0] = time.monotonic()
            refresh()
            refresh_timer.interval = .1
            try:
                await asyncio.to_thread(manager.start_configured, setup)
                set_view("flight")
                # Bring the flight line, Stop and the aircraft into view.
                ui.run_javascript("requestAnimationFrame(() => window.scrollTo({top: 0}))")
            except QueuedError as exc:
                awaiting_queue[0] = True
                ui.notify(str(exc), type="info", timeout=8000)
            except AlreadyQueuedError as exc:
                ui.notify(str(exc), type="warning", timeout=8000)
            except OSError as exc:
                # A file or process error names server paths: hosted visitors get a plain message.
                print(f"Flight Deck: flight start failed: {exc!r}", flush=True)
                ui.notify("The simulator could not start. Please try again later." if public else str(exc), type="negative")
            except Exception as exc:
                ui.notify(str(exc), type="negative")
            finally:
                launch_pending[0] = False
            refresh()

        def number(field, name):
            value = field.value
            if not isinstance(value, (int, float)) or not math.isfinite(value):
                raise ValueError(f"Enter a number for {name}")
            return value

        def air_fields():
            """(preset, elevation, temperature) for ``FlightSetup``; a preset brings its own exact values."""
            if atmosphere.value != CUSTOM:
                return atmosphere.value, None, None
            return CUSTOM, number(elevation, "the airfield elevation"), number(temperature, "the airfield temperature")

        def selected_setup():
            return FlightSetup(aircraft.value, initial_point.value, maneuver.value,
                               number(duration, "the duration"), number(altitude, "the altitude"), number(speed, "the airspeed"),
                               cg_case.value, transition_parameters.value,
                               number(wind_speed, "the wind"), number(wind_from, "the wind direction"), number(gust, "the gust"),
                               failure.value if failure_on.value else "none",
                               number(failure_time, "the failure time") if failure_on.value else (failure_time.value or 0), pusher.value,
                               *air_fields()).validate_for_launch()

        draft_before_queue = [None]  # this tab's own draft while the session's queued plan is shown
        awaiting_queue = [False]  # queued from this page: open Fly when that flight starts
        cleared_failure = [None]  # a failure removed because the new setup does not allow it
        adjusted = [None]         # a duration raised to the new test's minimum
        plan_focus = [None]       # "lift", "pusher" or None: highlighted propulsion

        def apply_setup(recipe):
            """Show ``recipe`` in the plan fields without triggering the change handlers' rules."""
            syncing_setup[0] = True
            try:
                aircraft.value = recipe.aircraft
                initial_point.set_options(POINTS[recipe.aircraft], value=recipe.initial_point)
                maneuver.set_options(maneuver_options(recipe.aircraft, recipe.initial_point), value=recipe.maneuver)
                altitude.max = 1000 if recipe.is_forward else 110
                speed.min = 22 if recipe.is_forward else 0
                duration.min = MIN_DURATION.get(recipe.maneuver, 15)
                duration.value = recipe.duration_s
                altitude.value = recipe.altitude_m
                atmosphere.value = recipe.atmosphere
                elevation.value, temperature.value = recipe.elevation_m, shown_temperature(recipe)
                speed.value = recipe.speed_m_s
                cg_case.value = recipe.cg_case
                transition_parameters.value = recipe.transition_parameters
                wind_speed.value, wind_from.value, gust.value = recipe.wind_speed_m_s, recipe.wind_from_deg, recipe.gust_m_s
                failure_on.value = recipe.failure != "none"
                if recipe.failure != "none":
                    failure.value = recipe.failure
                failure_time.value = recipe.failure_time_s
                pusher.value = recipe.pusher
            finally:
                syncing_setup[0] = False

        def atmosphere_changed():
            """A preset fills in its elevation and temperature; Custom keeps what is there to edit."""
            if syncing_setup[0]:
                return
            preset = PRESETS.get(atmosphere.value)
            if preset is not None:
                syncing_setup[0] = True
                try:
                    elevation.value, temperature.value = preset.elevation_m, shown_temperature(preset)
                finally:
                    syncing_setup[0] = False
            refresh()
            schedule_cg_card()

        def airfield_changed():
            if syncing_setup[0]:
                return
            preset = PRESETS.get(atmosphere.value)
            if preset is not None and (elevation.value, temperature.value) != (preset.elevation_m, shown_temperature(preset)):
                syncing_setup[0] = True
                try:
                    atmosphere.value = CUSTOM
                finally:
                    syncing_setup[0] = False
            refresh()
            schedule_cg_card()

        def keep_compatible_failure():
            """Clear a scheduled failure the changed setup does not allow, and say so."""
            if not failure_on.value:
                return
            try:
                draft = selected_setup()
            except ValueError:
                draft = None
            if draft is None:
                try:
                    air = air_fields()
                except ValueError:
                    air = (None, None, None)   # an unreadable airfield does not decide about failures
                draft = FlightSetup(aircraft.value, initial_point.value, maneuver.value, max(duration.value or 0, MIN_DURATION.get(maneuver.value, 15)),
                                    altitude.value, speed.value, cg_case.value, transition_parameters.value,
                                    wind_speed.value or 0, wind_from.value or 0, gust.value or 0,
                                    failure.value, failure_time.value or 0, pusher.value, *air)
            _, removed = plan_view.compatible_failure(draft)
            if removed:
                failure_on.value = False
                cleared_failure[0] = f"{removed['label']} was removed: {removed['reason'].rstrip('.')}."

        syncing_setup = [False]
        setup_run = [None]
        displayed_directory = [None]

        async def compare_file(path):
            if public:
                return  # Hosted servers never read server-side paths or keep uploaded logs.
            from nicegui import run
            from ..flight_log import compare_log_with_run
            from pathlib import Path as _Path
            directory = displayed_directory[0]
            if directory is None or not (_Path(directory) / "truth.jsonl").is_file():
                compare_status.text = "Open a SITL run first (start one or pick it from Recorded flights)."
                return
            path = _Path(path).expanduser()
            if not path.is_file():
                compare_status.text = f"File not found: {path}"
                return
            flight = int(compare_flight.value or 0)
            compare_button.disable()
            compare_status.text = f"Reading {path.name}… large logs take a minute."
            try:
                result = await run.cpu_bound(compare_log_with_run, str(path), str(directory), flight - 1 if flight else -1)
            except Exception as exc:
                compare_status.text = f"Could not compare {path.name}: {exc}"
                return
            finally:
                compare_button.enable()
            compare_status.text = comparison_text(result)
            figures = comparison_figures(result)
            for name, plot in compare_plots.items():
                if name in figures:
                    plot.figure = figures[name]
                    plot.update()
                plot.set_visibility(name in figures)
            compare_table.rows = result["parameter_diff"]
            compare_table.update()
            compare_table.set_visibility(True)

        async def compare_uploaded(event):
            if public:
                return
            target_dir = manager.root / "aircraft_logs"
            target_dir.mkdir(parents=True, exist_ok=True)
            target = target_dir / Path(event.file.name).name
            await event.file.save(target)
            compare_path.value = str(target)
            await compare_file(target)
        cg_card_key = [None]

        def selected_air():
            """The selected ``Atmosphere``, independent of the rest of the plan; raises if unsupported."""
            if atmosphere.value in PRESETS:
                return Atmosphere(PRESETS[atmosphere.value].elevation_m, PRESETS[atmosphere.value].temperature_c)
            return Atmosphere(number(elevation, "the airfield elevation"), number(temperature, "the airfield temperature"))

        cg_checking = [False]

        async def update_cg_card():
            from nicegui import run
            from ..cg_card import cg_card, cg_card_text
            if aircraft.value not in PT15_PROFILES:
                return
            try:
                air = selected_air()
            except (ValueError, TypeError):
                return   # the plan already says what is wrong with the airfield
            key = (aircraft.value, TRANSITION_CG_X[cg_case.value], TRANSITION_CG_Z, 30., pusher.value, air)
            if key == cg_card_key[0]:
                return
            cg_card_key[0] = key
            cg_checking[0] = True
            cg_card_label.text = "Computing static margin, elevator trim and hover headroom for this CG…"
            refresh()
            # Debounce: quick successive choices compute only the last one.
            await asyncio.sleep(.35)
            if cg_card_key[0] != key:
                return
            try:
                card = await run.cpu_bound(cg_card, *key)
                text = cg_card_text(card)
            except Exception as exc:
                text = f"CG summary unavailable: {exc}"
            if cg_card_key[0] == key:   # a newer choice may have started meanwhile: keep only the latest
                cg_card_label.text = text
                cg_checking[0] = False
                refresh()

        def schedule_cg_card():
            from nicegui import background_tasks
            background_tasks.create(update_cg_card(), name="cg-card")

        def aircraft_changed():
            if syncing_setup[0]:
                return
            syncing_setup[0] = True
            try:
                hover = aircraft.value in PT15_PROFILES
                initial_point.set_options(POINTS[aircraft.value], value="hover20" if hover else "trim28")
                maneuver.set_options(maneuver_options(aircraft.value, initial_point.value), value="interactive")
                altitude.value, speed.value = (20, 0) if hover else (100, 28)
                keep_compatible_failure()
            finally:
                syncing_setup[0] = False
            refresh()

        def point_changed():
            if syncing_setup[0]:
                return
            syncing_setup[0] = True
            try:
                point = initial_point.value
                options = maneuver_options(aircraft.value, point)
                maneuver.set_options(options, value=maneuver.value if maneuver.value in options else next(iter(options)))
                if point == "ground":
                    altitude.value = min(30, max(3, altitude.value or 20))
                    speed.value = 0
                elif forward_start(point):
                    if not speed.value:
                        altitude.value, speed.value = 100, 24
                else:
                    if speed.value:
                        altitude.value = 20
                    speed.value = 0
                if point.startswith("hover"):
                    altitude.value = int(point[5:])
                elif point.startswith("trim"):
                    speed.value = int(point[4:])
                keep_compatible_failure()
            finally:
                syncing_setup[0] = False
            refresh()

        def conditions_changed():
            if syncing_setup[0]:
                return
            point = initial_point.value
            if point.startswith("hover") and altitude.value != int(point[5:]):
                initial_point.value = "custom_hover"
            elif point.startswith("trim") and speed.value != int(point[4:]):
                initial_point.value = "custom_trim"
            refresh()

        def maneuver_changed():
            if syncing_setup[0]:
                return
            minimum = MIN_DURATION.get(maneuver.value, 15)
            if isinstance(duration.value, (int, float)) and duration.value < minimum:
                adjusted[0] = f"Duration raised from {duration.value:g} s to {minimum} s, the minimum for this test."
                syncing_setup[0] = True
                try:
                    duration.value = minimum
                finally:
                    syncing_setup[0] = False
            keep_compatible_failure()
            refresh()

        async def stop_clicked():
            stop.disable()
            await asyncio.to_thread(manager.stop)
            refresh()

        start.on_click(start_clicked)
        # The flight line's Start / Fly again submits the plan shown in Plan (it had no handler before).
        start_short.on_click(start_clicked)
        stop.on_click(stop_clicked)
        async def mode_clicked():
            try:
                manager.set_mode(mode_select.value)
            except Exception as exc:
                ui.notify(str(exc), type="negative")
            refresh()
        apply_mode.on_click(mode_clicked)
        mode_select.on_value_change(lambda e: mode_help.set_text(MODE_HELP.get(e.value, "Choose a flight mode.")))
        async def recording_clicked():
            if recording.value is None:
                return
            try:
                await asyncio.to_thread(manager.load_completed, recording.value)
                history_dialog.close()
                set_view("flight")
            except Exception as exc:
                ui.notify(str(exc), type="negative")
            refresh()
        open_recording.on_click(recording_clicked)
        last_plot = [None]
        last_messages = [None]
        fly_run = [None, 0]  # displayed run id, page-local viewer run key
        fly_stamp = [(None,), 0., None]  # tables: panel_stamp, wall time, failure flag
        fly_hardware = [None]
        flying_layout = [None]
        seen_active = set()
        seeded = [None]
        mode_title_shown = [None]
        status_shown = [None]

        alert_state = [None]
        model_open = [False]

        def show_alerts(alerts, flying):
            """Critical, operational and model-coverage alerts; nothing is dropped or downgraded.

            Critical alerts stay visible as their own line; model notes merge into one line whose
            details open on demand. With nothing to report during a flight the line says so.
            """
            state = (alerts, flying)
            if alert_state[0] == state:
                return
            alert_state[0] = state
            prefix = "Recorded · " if alerts["recorded"] else ""
            critical_alert.text = " · ".join(alerts["critical"])
            critical_alert.set_visibility(bool(alerts["critical"]))
            operational_alert.text = prefix + " · ".join(alerts["operational"]) if alerts["operational"] else ""
            operational_alert.set_visibility(bool(alerts["operational"]))
            count = len(alerts["model"])
            model_line.text = (f"{prefix}{alerts['model_summary']}" if count else "")
            model_line.set_visibility(bool(count))
            model_toggle.set_visibility(bool(count))
            model_toggle.text = f"Model notes · {count}" if count else "Model notes"
            if count:
                model_details.text = "\n".join(alerts["model"]) + ("\nRecorded during this flight; these notes describe the "
                                                                   "simulation model, not the aircraft." if alerts["recorded"] else
                                                                   "\nThese notes describe the simulation model's data coverage, not an aircraft fault.")
            else:
                set_model_open(False)
            quiet = flying and not (alerts["critical"] or alerts["operational"] or count)
            notice_quiet.text = "No flight alerts · control inputs within measured model coverage" if quiet else ""
            notice_quiet.set_visibility(quiet)
            level = "critical" if alerts["critical"] else "warn" if alerts["operational"] or count else "quiet"
            notice.classes(replace=f"fd-notice w-full fd-notice-{level}")
            notice.set_visibility(bool(alerts["critical"] or alerts["operational"] or count or quiet))

        def set_model_open(value):
            model_open[0] = value
            model_panel.set_visibility(value)
            model_toggle.props(f'aria-expanded="{str(value).lower()}" icon-right="{"expand_more" if value else "chevron_right"}"')
        model_toggle.on_click(lambda: set_model_open(not model_open[0]))

        # Pages: Plan, and the Fly views (flight, engineering values, plots). The header buttons
        # switch them in place; ?view= in the address keeps the choice on reload. The 3D view,
        # its WebGL context and the refresh timer are shared: switching moves, never rebuilds.
        view_mode = ["flight"]
        page_mode = ["plan"]
        requested_view = ui.context.client.request.query_params.get("view")
        if requested_view is None:
            first = manager.snapshot(include_history=False)
            requested_view = "flight" if first.get("run_id") or first.get("active") else "plan"
        if requested_view == "analyze" and embedded:
            requested_view = "plan"

        def set_view(name, push=True):
            name = name if name in ("plan", "flight", "engineering", "plots", "analyze") else "flight"
            page_mode[0] = name if name in ("plan", "analyze") else "fly"
            if name not in ("plan", "analyze"):
                view_mode[0] = name
            workspace.classes(remove="fd-mode-plan fd-mode-fly fd-mode-analyze", add=f"fd-mode-{page_mode[0]}")
            workspace.classes(remove="fd-view-flight fd-view-engineering fd-view-plots", add=f"fd-view-{view_mode[0]}")
            for key, button in (shell or {}).get("views", {}).items():
                if key == name:
                    button.props('aria-current="page"')
                    button.classes(add="fd-nav-active")
                else:
                    button.props(remove="aria-current")
                    button.classes(remove="fd-nav-active")
            if push and not embedded:
                ui.run_javascript(f"history.replaceState(null, '', '/?view={name}')")
            plan_key[0] = None  # redraw the plan (or leave it) at once
            if name == "plots" and not plots:
                from .visible_plotly import VisiblePlotly
                with plots_panel:
                    # Empty plots; refresh() fills them while the view is open.
                    plots.update({key: VisiblePlotly(figure).classes("w-full fd-plot")
                                  for key, figure in sitl_figures({"history": []}, fast=True).items()})
                    plots["Doublet input"].set_visibility(False)
                last_plot[0] = None
            fly_stamp[0] = (None,)  # rebuild the panels for the new view at once
            analyze_state["config"] = None
            refresh()
        for key, button in (shell or {}).get("views", {}).items():
            button.on_click(lambda _, key=key: set_view(key))
        plan_toggle.on_click(lambda: set_view("plan"))
        plan_again.on_click(lambda: set_view("plan"))
        back_to_flight.on_click(lambda: set_view("flight"))

        def update_fly(view, displayed_aircraft, historical):
            """Fly views: viewer, instruments and tables from numbers; engineering text when shown."""
            new_run = view.get("run_id") != fly_run[0]
            if new_run:
                fly_run[0] = view.get("run_id")
                fly_run[1] += 1
            aircraft_data = displayed_aircraft   # resolved by aircraft_for_view: never another run's hardware
            if page_mode[0] == "plan":
                viewer.show(None, viewer_config(plan_state_now[0]["viewer_aircraft"]), plan_state_now[0]["overlay"])
                seeded[0] = None   # Fly's hidden instruments and tables are not fed; reseeded on return
                return
            if page_mode[0] == "analyze":
                seeded[0] = None   # the 3D view and Fly panels are hidden and not fed while analyzing
                return
            viewer.show(fly_sample(view, fly_run[1]), viewer_config(aircraft_data))
            seed = None
            if seeded[0] != fly_run[1]:
                seeded[0] = fly_run[1]
                seed = instrument_seed(view, fly_run[1])
            instruments.show(instrument_sample(view, fly_run[1]), seed)
            plan_toggle.set_visibility(True)
            history_mini.set_visibility(historical)
            flying = bool(view.get("run_id")) or bool(view.get("active")) or launch_pending[0]
            if flying_layout[0] != flying:
                flying_layout[0] = flying
                workspace.classes(add="fd-flying" if flying else "", remove="" if flying else "fd-flying")
            hardware = hardware_summary(aircraft_data)
            if fly_hardware[0] != hardware:
                fly_hardware[0] = hardware
                hardware_note.text = " · ".join(hardware["lines"]) + ". " + hardware["visual"] + (" " + hardware["note"] if hardware["note"] else "")
                model_scope.text = "PT1.5 visual model" + {"match": " · matches simulated hardware",
                                                           "differs": " · simulated hardware differs",
                                                           "conflict": " · hardware metadata conflicts",
                                                           "insufficient": " · simulated hardware not fully recorded"}[hardware["status"]]
                flagged = hardware["status"] != "match"
                model_scope.classes(add="fd-scope-differs" if flagged else "", remove="" if flagged else "fd-scope-differs")
            row = view.get("truth")
            estimate = view.get("estimate")
            stamp = panel_stamp(view, view_mode[0])
            # Table and engineering text are read, not watched: at most 4 updates a second during
            # a live flight. The 3D view and instruments above keep the full sample rate.
            now = time.monotonic()
            if not panels_due(stamp, fly_stamp, now, active=bool(view.get("active")), failure=(row or {}).get("failure_active")):
                return
            fly_stamp[:] = [stamp, now, (row or {}).get("failure_active")]
            tables.show(panel_data(view))
            if view_mode[0] == "engineering":
                values = engineering_values(view)
                for key, label in engineering_readouts.items():
                    label.text = values[key]
                    # Units follow numbers only ("not recorded", "within measured data" have none).
                    engineering_units[key].set_visibility(values[key][:1] in "-0123456789")
                truth_readout.text = ("Firmware estimate: " + (f"roll {estimate['roll_deg']:+.1f}° · pitch {estimate['pitch_deg']:+.1f}° · "
                                                               f"heading {estimate['heading_deg'] % 360:.0f}°" if estimate else "—")
                                      + (" · recorded" if historical and estimate else ""))

        def show_details(tab):
            detail_tabs.set_value(tab)
            ui.run_javascript("document.querySelector('.fd-detail-tabs')?.scrollIntoView({behavior: 'smooth', block: 'start'})")
        pace = SimulationPace()

        plan_key = [None]
        plan_state_now = [{"viewer_aircraft": {}, "overlay": None}]
        plan_shown = {}

        def put(element, text):
            """Send a label's text only when it changed (the plan refreshes with the page timer)."""
            if plan_shown.get(id(element)) != text:
                plan_shown[id(element)] = text
                element.text = text

        def put_visible(element, visible):
            key = ("visible", id(element))
            if plan_shown.get(key) != visible:
                plan_shown[key] = visible
                element.set_visibility(visible)

        def put_html(element, content):
            key = ("html", id(element))
            if plan_shown.get(key) != content:
                plan_shown[key] = content
                element.set_content(content)

        def plan_model():
            return plan_models.get((aircraft.value, pusher.value)) or current_models.get(aircraft.value) or {}

        def sequence_html(sequence, events, duration_s):
            from html import escape
            timed = [e for e in events["events"] if e["within"] != "outside"]
            items = []
            for step in sequence["steps"]:
                when = ("" if step["start_s"] is None else
                        f"{step['start_s']:g}–{step['end_s']:g} s" if step["end_s"] is not None else f"from {step['start_s']:g} s")
                cls = " fd-plan-step-late" if step.get("beyond_end") else ""
                items.append(f'<li class="fd-plan-stepitem{cls}"><b>{escape(step["title"])}</b>'
                             f'<small>{escape(step["detail"])}</small><small class="fd-num">{escape(when)}</small></li>')
            marks = "".join(
                f'<span class="fd-plan-mark fd-plan-mark-{e["kind"]}" style="left:{min(100, 100*e["start_s"]/duration_s):.2f}%" '
                f'title="{escape(e["label"])}"></span>' for e in timed if duration_s > 0)
            axis = (f'<div class="fd-plan-clock" aria-hidden="true"><span>0 s</span>{marks}<span>{duration_s:g} s</span></div>'
                    if timed else "")
            return f'<ol class="fd-plan-steps" aria-label="Planned phases">{"".join(items)}</ol>{axis}'

        def notes_html(check):
            from html import escape
            parts = []
            for key, title in (("blocking", "Blocking"), ("warnings", "Warnings"), ("assumptions", "Provisional assumptions"), ("info", "Information")):
                if check.get(key):
                    parts.append(f'<p class="fd-plan-note-head fd-plan-note-{key}">{title}</p>'
                                 + "".join(f'<p class="fd-plan-note">{escape(text)}</p>' for text in check[key]))
            return "".join(parts) or '<p class="fd-plan-note">No notes.</p>'

        def refresh_air(setup):
            """Air data of the draft, from the backend model. Shown while another field is invalid too."""
            ground = initial_point.value == "ground"
            height = 0. if ground else altitude.value
            tas = speed.value if forward_start(initial_point.value) else 0
            reference_speed = tas or 22.
            try:
                if not isinstance(height, (int, float)) or not math.isfinite(height) or height < 0:
                    raise ValueError("Enter the initial height")
                air = plan_view.atmosphere_panel(selected_air(), float(height), true_airspeed=reference_speed, chord_m=REFERENCE_CHORD_M)
            except (ValueError, TypeError) as exc:
                for label in (*air_readouts.values(), amsl_text):
                    put(label, "—")
                put(air_text, "")
                put(speed_text, "")
                # The status bar names the first problem of the plan; this line always names the airfield's.
                put(air_error, str(exc))
                put_visible(air_error, True)
                return None, reference_speed
            put(air_error, "")
            put_visible(air_error, False)
            put(amsl_label, "On the ground at" if ground else "Initial altitude")
            put(amsl_text, f"{air['altitude_amsl_m']:,.0f} m AMSL")
            put(air_readouts["density"], f"{air['density_kg_m3']:.3f} kg/m³")
            put(air_readouts["density_altitude"], f"{air['density_altitude_m']:,.0f} m".replace("-", "−"))
            put(air_readouts["pressure"], f"{air['pressure_pa']/100:.1f} hPa")
            target = f" · takeoff target {air['elevation_m']+altitude.value:,.0f} m AMSL" if ground and isinstance(altitude.value, (int, float)) else ""
            put(air_text, f"{100*air['density_ratio']:.1f} % of sea-level density · {plan_view.isa_offset_text(air['isa_offset_k'])}{target}")
            put(speed_text, f"= {air['equivalent_airspeed_m_s']:.1f} m/s equivalent airspeed (EAS) at the start" if tas else "")
            return air, reference_speed

        def refresh_plan(view, draft, *, locked, queued, spectating, own_active):
            """The Plan page from the draft and the backend's own definitions; sends only changes."""
            summary = plan_model()
            setup = None if isinstance(draft, Exception) else draft
            case = plan_view.cg_case(cg_case.value)
            # The selected CG case, not the profile's, places the aircraft and its marker.
            viewer_aircraft = {**summary, "cg_body_xyz_m": [TRANSITION_CG_X[cg_case.value], 0., TRANSITION_CG_Z]}
            overlay = plan_view.plan_overlay(draft, summary, focus=plan_focus[0], editable=not locked, cg_key=cg_case.value,
                                             label="Plan · queued plan, read-only" if queued else
                                             "Plan · running flight's configuration" if locked else "Plan · stationary aircraft")
            plan_state_now[0] = {"viewer_aircraft": viewer_aircraft, "overlay": overlay}
            if page_mode[0] != "plan":
                plan_key[0] = None
                return
            check = plan_view.plan_check(draft)
            refused, warming = getattr(pool, "refusal_text", None), getattr(pool, "preparing_text", None)
            shown_run = bool(view.get("run_id")) or bool(view.get("active"))
            if refused:
                level, title, detail = "unavailable", "Simulator unavailable", refused
            elif launch_pending[0]:
                level, title, detail = "starting", "Starting flight…", "Submitting exactly this plan."
            elif queued:
                level, title, detail = "queued", f"Queued · position {view.get('queue_position')}", view.get("queue_text") or ""
            elif own_active:
                level, title, detail = "running", "Flight running · plan is read-only", "This is the running flight's configuration. Back to flight to follow it."
            elif spectating or view.get("active"):
                level, title, detail = "running", "Another flight is shown · read-only", "Plan can be edited when it ends."
            elif check["level"] == "invalid":
                level, title, detail = "invalid", "Invalid configuration · Start disabled", check["blocking"][0]
            elif warming:
                level, title, detail = "warming", "Simulator warming up", f"{warming} Start queues this plan until it is ready."
            elif cg_checking[0]:
                level, title, detail = "checking", "Checking model trim…", "Start is available; the CG summary updates when ready."
            elif check["warnings"]:
                level, title, detail = "attention", "Requires attention", check["warnings"][0]
            else:
                level, title, detail = "ready", "Ready to simulate", check["info"][0] if check["info"] else plan_summary.text
            icon = {"ready": "check_circle", "invalid": "error", "attention": "warning", "checking": "hourglass_top",
                    "warming": "hourglass_top", "queued": "schedule", "starting": "hourglass_top", "running": "lock",
                    "unavailable": "block"}[level]
            panel = plan_view.aircraft_panel(summary)
            sequence = plan_view.flight_sequence(setup) if setup else None
            events = plan_view.planned_events(setup) if setup else {"events": []}
            options = plan_view.failure_options(setup if setup else FlightSetup(aircraft.value, initial_point.value, maneuver.value,
                                                                                  max(duration.value or 0, MIN_DURATION.get(maneuver.value, 15)),
                                                                                  altitude.value or 0, speed.value or 0, cg_case.value,
                                                                                  transition_parameters.value, pusher=pusher.value))
            hardware = hardware_summary(summary)
            key = (repr(draft), level, title, detail, locked, shown_run, plan_focus[0], cleared_failure[0], adjusted[0], cg_checking[0],
                   failure_on.value, failure.value, pusher.value, aircraft.value, cg_case.value, repr(options),
                   atmosphere.value, elevation.value, temperature.value, altitude.value, speed.value, initial_point.value)
            if key == plan_key[0]:
                return
            plan_key[0] = key
            # Header and scope.
            put(plan_crumb, f"{AIRCRAFT[aircraft.value].split(' · ')[0]}  /  {maneuver.options.get(maneuver.value, maneuver.value) if isinstance(maneuver.options, dict) else maneuver.value}")
            put(plan_scope, "Queued plan · read-only" if queued else "Running flight · read-only" if locked else
                "Draft · from the shown flight" if shown_run else "Draft")
            put_visible(back_to_flight, shown_run)
            # Aircraft and propulsion: the selected configuration, as the model holds it.
            put(spec_mass, "—" if panel["mass_kg"] is None else f"{panel['mass_kg']:.1f} kg")
            put(spec_tail, "as in the AeroDB" if panel["tail_incidence_deg"] is None else f"{panel['tail_incidence_deg']:+g}°".replace("-", "−"))
            put(spec_voltage, "—" if panel["voltage_v"] is None else f"{panel['voltage_v']:.1f} V")
            spec_voltage_note.text = panel["voltage_note"]
            lift, push = panel["lift"], panel["pusher"]
            put(lift_heading, f"Lift ×{lift['count']}")
            put(lift_part_main, lift["motor"] or "Not recorded")
            put(lift_part_sub, " · ".join(x for x in (lift["propeller"], lift["esc"]) if x))
            put(pusher_part_main, push["motor"] or ("Not installed" if not push["installed"] else "Not recorded"))
            put(pusher_part_sub, " · ".join(x for x in (push["propeller"],
                                                       None if push["output_limit_pct"] is None else f"{push['output_limit_pct']:g} % output limit") if x))
            for part, name in ((lift_part, "lift"), (pusher_part, "pusher")):
                selected = plan_focus[0] == name
                if plan_shown.get(("focus", name)) != selected:
                    plan_shown[("focus", name)] = selected
                    part.classes(add="fd-plan-part-on" if selected else "", remove="" if selected else "fd-plan-part-on")
                    part.props(f'aria-pressed="{str(selected).lower()}"')
            put_visible(pusher, len(PUSHERS) > 1)
            # Mass properties: the backend case, with its approximate margin.
            put(spec_cg_x, f"{case['x_mm']:+g} mm")
            put(spec_margin, "not stated" if case["static_margin_pct"] is None else f"≈ {case['static_margin_pct']:g} %")
            put(cg_warning, "Elevator-limited at this CG." if case["elevator_limited"] else "")
            put_visible(cg_warning, case["elevator_limited"])
            if plan_shown.get("cg_dot") != case["position"]:
                plan_shown["cg_dot"] = case["position"]
                cg_dot.style(replace=f"left: {100*case['position']:.2f}%")
                cg_track.props(f'aria-label="CG {case["x_mm"]:+g} mm on the aft-to-forward scale of the defined cases"')
            put(cg_summary, f"Simulation CG body xyz: x {case['x_mm']:+g} · y 0 · z {case['z_mm']:+g} mm (target, not measured) · x forward, y right, z down")
            air, air_speed = refresh_air(setup)
            pusher_esc = (summary.get("pusher_estimate") or {}).get("esc") if isinstance(summary.get("pusher_estimate"), dict) else None
            inertia = summary.get("inertia_kg_m2")
            for name, text in (("cg_z", f"{case['z_mm']:+g} mm"), ("lift_esc", lift["esc"] or "—"),
                               ("pusher_esc", (pusher_esc or {}).get("model", "—") if isinstance(pusher_esc, dict) else "—"),
                               ("limit", "not set" if push["output_limit_pct"] is None else f"{push['output_limit_pct']:g} %"),
                               ("current", "—" if push["current_limit_a"] is None else f"{push['current_limit_a']:g} A"),
                               ("inertia", "—" if not inertia else " / ".join(f"{inertia[i][i]:g}" for i in range(3)) + " kg·m²"),
                               ("aero", panel["aero_database_version"] or "—"),
                               ("reynolds", "—" if air is None else f"{air['reynolds']/1e6:.2f} million at {air_speed:g} m/s TAS · chord · not used by the model"),
                               ("visual", {"match": "matches simulated hardware", "differs": "differs from simulated hardware",
                                           "conflict": "hardware metadata conflicts", "insufficient": "simulated hardware not fully recorded"}[hardware["status"]])):
                put(detail_rows[name], text)
            put(detail_note, " · ".join(hardware["lines"]) + ". " + hardware["visual"] + (" " + hardware["note"] if hardware["note"] else ""))
            # Sequence and environment, on the flight clock.
            if sequence:
                put(seq_time, f"{sequence['duration_s']:g} s · {events['clock']}")
                put_html(seq_steps, sequence_html(sequence, events, sequence["duration_s"]))
                put(seq_note, " ".join(x for x in (sequence["note"], " · ".join(e["label"] for e in events["events"])) if x))
            else:
                put(seq_time, "")
                put_html(seq_steps, '<p class="fd-plan-small">Shown when the configuration is valid.</p>')
                put(seq_note, "")
            minimum = MIN_DURATION.get(maneuver.value, 15)
            put(duration_note, (adjusted[0] + " " if adjusted[0] else "") + f"Minimum {minimum} s · maximum {plan_view.MAX_DURATION_S} s")
            wind = wind_speed.value or 0
            if wind or gust.value:
                frm = (wind_from.value or 0) % 360
                names = ["north", "north-east", "east", "south-east", "south", "south-west", "west", "north-west"]
                put(wind_text, f"From {frm:g}° ({names[round(frm/45) % 8]}) · the air moves toward {names[round((frm+180)/45) % 8]} · world frame · " +
                    ("present from the start: the aircraft starts trimmed in the moving air" if setup is not None and setup.is_forward else
                     "begins in one step at release"))
            else:
                put(wind_text, "Calm")
            gust_event = next((e for e in events["events"] if e["kind"] == "gust"), None)
            gust_warning = ("" if gust_event is None or gust_event["within"] == "inside" else
                            f"The flight ends before the gust starts ({GUST_START_S:g} s); it will not occur." if gust_event["within"] == "outside" else
                            f"The flight ends during the gust ({GUST_START_S:g}–{GUST_START_S+GUST_DURATION_S:g} s).")
            put(gust_text, gust_warning)
            put_visible(gust_text, bool(gust_warning))
            # Failure injection: supported and allowed components only; the time is validated.
            on = bool(failure_on.value)
            put_visible(failure_off, not on)
            put_visible(failure_fields, on)
            allowed = {o["id"]: o["label"] for o in options if o["available"] is not False}
            if on and failure.value not in allowed:
                allowed[failure.value] = FAILURES[failure.value]
            if plan_shown.get("failure_options") != allowed:
                plan_shown["failure_options"] = allowed
                failure.set_options(allowed, value=failure.value if failure.value in allowed else next(iter(allowed), None))
            target = plan_view.failure_target(failure.value)
            put(failure_text, "" if not on else
                (f"{target[0]} · {target[1]} · " if target else "") + f"cut at {failure_time.value or 0:g} s · scheduled, not active")
            unavailable = [f"{o['label'].split(' (')[0]}: {o['reason'].rstrip('.')}" for o in options if o["available"] is False]
            put(failure_unavailable, ("Unavailable for this plan: " + "; ".join(unavailable)) if unavailable else "")
            put(failure_cleared, cleared_failure[0] or "")
            put_visible(failure_cleared, bool(cleared_failure[0]))
            # Status bar.
            if plan_icon.name != icon:
                plan_icon.set_name(icon)
            plan_bar.classes(replace=f"fd-plan-bar w-full fd-plan-{level}")
            put(plan_state, title)
            put(plan_detail, detail)
            count = sum(len(check[key]) for key in ("blocking", "warnings", "assumptions", "info"))
            put(plan_notes_text, f"Notes · {count}")
            if plan_shown.get("notes_label") != count:
                plan_shown["notes_label"] = count
                plan_notes_button.props(f'aria-label="Plan notes: {count}"')
            put_html(plan_notes, notes_html(check))
            save_plan.set_enabled(setup is not None)
            put_visible(leave_queue, queued and not own_active)
            put_visible(start, not queued and not view.get("active"))

        def set_focus(name):
            plan_focus[0] = None if plan_focus[0] == name else name
            refresh()

        def reset_plan():
            """Backend defaults for every plan field; recordings and the running state are untouched."""
            apply_setup(FlightSetup().validate())
            cleared_failure[0] = None
            plan_focus[0] = None
            refresh()
            schedule_cg_card()

        def save_plan_clicked():
            import json
            try:
                setup = selected_setup()
            except ValueError as exc:
                ui.notify(str(exc), type="negative")
                return
            data = plan_view.plan_export(setup, plan_model(), firmware=FIRMWARE_VERSION)
            ui.download.content(json.dumps(data, indent=2, ensure_ascii=False) + "\n",
                                f"spearhead-flight-plan-{setup.maneuver}.json", "application/json")

        def step_duration(delta):
            minimum = MIN_DURATION.get(maneuver.value, 15)
            value = duration.value if isinstance(duration.value, (int, float)) and math.isfinite(duration.value) else minimum
            duration.value = min(plan_view.MAX_DURATION_S, max(minimum, value + delta))

        # ------------------------------------------------------------------ Analyze
        frozen = [None]          # View in Fly: {run, row, t, at, offset, t0, mode, armed}
        analyze_state = {"config": None, "run": None, "cursor": None, "stamp": 0, "panel": None, "panel_stamp": 0}

        async def view_in_fly(run_id, directory, at):
            """Open a completed recording in Fly, frozen at the nearest recorded truth sample."""
            from .analyze_view import _runs
            view = manager.snapshot(include_history=False)
            if view.get("active") or view.get("queue_position") or launch_pending[0]:
                return "View in Fly is available when no flight is running or queued."
            if view.get("run_id") != run_id:
                await asyncio.to_thread(manager.load_completed, run_id)
            run = _runs(directory)
            hit = await asyncio.to_thread(run.truth_row, at)
            if hit is None:
                return "This recording has no FDM truth to show."
            armed = None
            for item in run.meta.get("armed", []):
                if item["time_s"] <= hit["time_s"]:
                    armed = item["armed"]
            frozen[0] = {"run": run_id, "row": hit["row"], "t": hit["time_s"], "at": at, "offset": hit["offset_s"],
                         "t0": run.t0, "mode": run.mode_at(hit["time_s"]), "armed": armed}
            analyze_state["run"], analyze_state["cursor"] = run_id, at
            set_view("flight")
            # Open Fly at its top (frozen banner, 3D view), not at Analyze's scroll position.
            ui.run_javascript("requestAnimationFrame(() => window.scrollTo({top: 0}))")
            return f"Opened in Fly at {hit['time_s']:.3f} s"

        analyze_controller = AnalyzeController(analyze, manager, on_view_in_fly=view_in_fly, browser=_browser_id())
        analyze.on("panel", lambda e: analyze_state.update(panel=e.args))

        def frozen_view(view):
            """The shown recording as it was at the frozen sample (truth row, mode and arming then)."""
            f = frozen[0]
            if f is None:
                return view
            if view.get("run_id") != f["run"] or view.get("active"):
                frozen[0] = None
                return view
            row, t_sim = f["row"], f["row"].get("time_s")
            shown = dict(view)
            shown.update(truth=row, time_s=t_sim, estimate=None, frozen=True, free_time_s=t_sim - f["t0"],
                         history=tuple(h for h in view.get("history") or () if h["time_s"] <= t_sim), estimates=())
            if f["mode"] is not None:
                shown.update(mode=f["mode"]["mode"], mode_name=f["mode"]["name"])
            shown["armed"] = f["armed"]
            return shown

        def open_analyze(run_id=None, cursor=None):
            frozen[0] = None
            if run_id is not None:
                analyze_state["run"], analyze_state["cursor"] = run_id, cursor
                analyze_state["stamp"] += 1
            set_view("analyze")

        def analyze_config(view):
            own_active = view.get("active") and not view.get("spectating")
            runs = manager.completed_runs()
            blocked = ("A flight is running; View in Fly opens recordings after it ends." if view.get("active") else
                       "Your plan is queued; View in Fly opens recordings after it starts and ends." if view.get("queue_position") else
                       "Starting a flight…" if launch_pending[0] else None)
            tools = None if public else [{"label": "Model Lab", "href": "/model-lab"}, {"label": "Simulation Review", "href": "/simulation"},
                                         {"label": "Stability", "href": "/stability"}, {"label": "CG window", "href": "/cg-sweep"},
                                         {"label": "Latest Model Lab Run", "href": "/analyze"}]
            running = view.get("run_id") if own_active else None
            return {"runs": [{"id": k, "label": v} for k, v in runs.items() if k != running],
                    "run": analyze_state["run"], "cursor": analyze_state["cursor"], "cursorStamp": analyze_state["stamp"],
                    "fly": {"ok": blocked is None, "reason": blocked}, "tools": tools, "public": bool(public),
                    "empty": "No completed recordings yet. Fly a plan; its recording appears here when the flight ends."}

        frozen_back.on_click(lambda: set_view("analyze"))
        frozen_release.on_click(lambda: (frozen.__setitem__(0, None), refresh()))
        analyze_short.on_click(lambda: open_analyze(manager.snapshot(include_history=False).get("run_id")))

        async def analyze_recording_clicked():
            if recording.value is None:
                return
            history_dialog.close()
            open_analyze(recording.value)
        analyze_recording.on_click(analyze_recording_clicked)

        refreshing = [False]

        def refresh():
            # Field changes made during a refresh (recipe sync, option lists) do not start a nested one.
            if refreshing[0]:
                return
            refreshing[0] = True
            try:
                refresh_view()
            finally:
                refreshing[0] = False
                for item in deferred:
                    item.flush()

        def refresh_view():
            view = frozen_view(settle_view(manager.snapshot(include_history=False)))
            frozen_panel.set_visibility(frozen[0] is not None and page_mode[0] == "fly")
            if frozen[0] is not None:
                f = frozen[0]
                frozen_text.text = (f"Recorded flight {f['run']} · frozen at t = {f['t']:.3f} s "
                                    f"(requested {f['at']:.3f} s; nearest FDM sample, offset {1000*f['offset']:+.1f} ms) · not live, nothing is running")
            if page_mode[0] == "analyze":
                config = analyze_config(view)
                if config != analyze_state["config"]:
                    analyze_state["config"] = config
                    analyze.configure(config)
            active = view["active"]
            spectating = bool(view.get("spectating"))
            queued = bool(view.get("queue_position"))
            own_active = active and not spectating
            interval[0] = refresh_interval(own_active=own_active, launching=launch_pending[0],
                                           spectating=spectating, queued=queued)
            queue_banner.set_visibility(queued)
            if queued:
                queue_banner.text = view["queue_text"] + (" Meanwhile you are watching a flight that is running now."
                                                          if spectating else "")
            clock_speed = pace.update(view, time.monotonic())
            pace_panel.set_visibility(clock_speed is not None)
            if clock_speed is not None:
                pace_readout.text = f"{clock_speed:.2f}× real time"
            locked = active or launch_pending[0] or queued
            activity = ({"title": "Preparing your flight", "detail": "Validating the setup and starting the local simulator.",
                         "elapsed_s": time.monotonic()-launch_started[0], "estimate": "Usually 1–2 min before flight · may take longer"}
                        if launch_pending[0] else None if spectating else startup_activity(view))
            startup_panel.set_visibility(activity is not None)
            if activity:
                startup_title.text = activity["title"]
                startup_detail.text = activity["detail"]
                startup_elapsed.text = f"Elapsed {activity['elapsed_s']:.0f} s"
                if not launch_pending[0] and view.get("time_s") is not None:
                    startup_elapsed.text += f" · sim clock {view['time_s']:.1f} s"
                startup_estimate.text = activity["estimate"]
            start.text = "Starting…" if launch_pending[0] else "Start flight"
            # Show the actual recipe when a shared session or recording changes.
            # After synchronization, completed-run fields can be edited for a new flight.
            if view.get("flight_setup") and setup_run[0] != view.get("run_id") and not spectating:
                shown_setup = FlightSetup(**view["flight_setup"]).validate()
                if shown_setup.aircraft in AIRCRAFT:   # an earlier aircraft is shown, never planned
                    apply_setup(shown_setup)
                setup_run[0] = view.get("run_id")
                cleared_failure[0] = None
            if awaiting_queue[0] and own_active:
                awaiting_queue[0] = False
                if page_mode[0] == "plan":
                    set_view("flight")   # the queued flight this page submitted has started
            if not queued and not own_active:
                awaiting_queue[0] = False
            # The session's queued plan is authoritative in every tab of this visitor (never a
            # spectated flight's setup). A tab's own different draft is kept and shown again if
            # the visitor leaves the queue.
            queued_plan = getattr(manager, "queued_setup", None) if queued and not own_active else None
            if isinstance(queued_plan, FlightSetup):
                try:
                    shown = selected_setup()
                except ValueError:
                    shown = None
                if shown != queued_plan:
                    if draft_before_queue[0] is None:
                        draft_before_queue[0] = shown if shown is not None else "invalid"
                    apply_setup(queued_plan)
            elif draft_before_queue[0] is not None and not own_active and not launch_pending[0]:
                previous, draft_before_queue[0] = draft_before_queue[0], None
                if isinstance(previous, FlightSetup):
                    apply_setup(previous)   # left the queue: this tab's own draft returns
            elif own_active:
                draft_before_queue[0] = None
            prototype_setup = aircraft.value in PT15_PROFILES
            hover_setup = not forward_start(initial_point.value)
            prototype_forward = prototype_setup and not hover_setup
            ground_setup = initial_point.value == "ground"
            try:
                draft = selected_setup()
                plan_summary.text = flight_plan_text(draft)
                blocking = ""
            except ValueError as exc:
                draft = exc
                blocking = str(exc)
                plan_summary.text = "Check the flight settings."
            refresh_plan(view, draft, locked=locked, queued=queued, spectating=spectating, own_active=own_active)
            blocker = launch_blocker(view)
            start.set_enabled(blocker is None)
            start_short.set_enabled(blocker is None)
            start_short.set_visibility(not active and not queued and not spectating)
            start_short.text = "Starting…" if activity else "Fly again" if view.get("run_id") else "Start"
            start_short.props('aria-label="Start a new flight with the plan shown in Plan"')
            stop.text = "Leave queue" if queued and not own_active else "Stop"
            stop.props(f'aria-label="{"Leave the queue" if queued and not own_active else "Stop flight"}"')
            stop.set_enabled(own_active or queued)
            stop.set_visibility(own_active or queued)
            for field in (aircraft, initial_point, maneuver, duration, altitude, atmosphere, elevation, temperature, cg_case, transition_parameters,
                          wind_speed, wind_from, gust, failure, failure_time, pusher, failure_on, duration_down,
                          duration_up, reset_button):
                field.set_enabled(not locked)
            forward_choices = aircraft.value in PT15_PROFILES
            transition_choices.set_visibility(forward_choices)
            cg_card_row.set_visibility(forward_choices)
            speed.set_enabled(not locked and not hover_setup)
            # Keep numeric limits numeric; props strings also reach server-side sanitization.
            altitude.min = 3 if ground_setup else 6
            altitude.max = 30 if ground_setup else 110 if hover_setup else 1000
            altitude_label.text = "Takeoff height · m AGL" if ground_setup else "Initial height · m AGL"
            duration_label.text = "Hover time · s" if ground_setup else "Duration · s"
            speed.min = 0 if hover_setup else 22
            speed.max = 26 if prototype_forward else 30
            duration.min = MIN_DURATION.get(maneuver.value, 15)
            setup_hint.text = (hover_hint(plan_model()) if hover_setup else
                               "Air-start at six-axis trim · provisional pusher estimate.")
            if prototype_forward:
                setup_hint.text = "PT1.5 forward air start at computed six-axis trim for the selected speed and simulation CG. ±30° proposed travel; frozen forward parameters. Lift motors remain off; fixed-wing modes are available. Physical CG is unconfirmed."
            if maneuver.value == "interactive":
                setup_hint.text += " Interactive means you can request mode changes. Pilot sticks remain neutral; no scripted input is applied."
            if maneuver.value == "back_transition":
                setup_hint.text = "Start in the selected FW trim, settle for 10 s, then request QLOITER. Firmware stops the pusher, brakes and hands over to lift motors. Requires at least 10 s of confirmed low-speed hover. Frozen gains; physical CG/inertia remain provisional."
            if maneuver.value in DOUBLETS and hover_setup:
                setup_hint.text = "Hover pilot doublet: 10 s settling, positive and negative 2 s pulses, then neutral QHOVER recovery. Pitch/roll command attitude; yaw commands stick input. Lift collective uses QSTABILIZE around calculated hover thrust; motor PWM is nonlinear. QHOVER does not hold horizontal position. Frozen logged gains; minimum 45 s."
            if maneuver.value in DOUBLETS and not hover_setup:
                setup_hint.text += f" Doublets use MANUAL only for the physical input, then FBWA for recovery. Each pulse lasts {DOUBLETS[maneuver.value]['pulse_s']:g} s. Throttle amplitude is capped symmetrically by available trim headroom and recorded. Input-delivery checks do not establish stability."
            setup_hint.text += " Simulation time is free-flight time; calibration and arming run first."
            if hover_setup and not ground_setup:
                setup_hint.text += " Hover attitude uses lift motor mixing. ArduPilot also commands ailerons/elevator; rudder is centered in QHOVER/QSTABILIZE. Surface authority depends on airflow. The lift PWM plot uses Q_M_PWM_MIN/MAX; zero startup values mean no signal."
            if ground_setup:
                setup_hint.text = "Start on the ground → VTOL takeoff → timed hover → landing. Climb and landing are additional to hover time. Flat ground and provisional landing gear."
            if maneuver.value == "transition":
                setup_hint.text = ("PT1.5 diagnostic · 10 s hover → FBWA → 5 s pusher ramp. "
                                   "CG uses body axes: x forward, y right, z down; source moments at (0,0,0). "
                                   "The base export is numerically restored to its source origin before transfer to CG. Earlier transition passes used the old reference handling. "
                                   f"The selected CG is x {1000*TRANSITION_CG_X[cg_case.value]:+g} mm, z {1000*TRANSITION_CG_Z:+g} mm: a target, not a measurement. Corrected-model transition acceptance is recorded separately. Physical CG remains unconfirmed. "
                                   "Frozen parameters; trim is recomputed for the selected CG.")
            if maneuver.value in MIN_DURATION:
                setup_hint.text += f" This maneuver sequence needs at least {MIN_DURATION[maneuver.value]} s."
            setup_hint.text += (" Your flight stops shortly after you close this page." if public else
                                " Closing this tab keeps the run active; Stop flight ends it.")
            recording.set_enabled(not locked)
            open_recording.set_enabled(not locked and recording.value is not None)
            history_button.set_enabled(not locked)
            options = manager.completed_runs()
            if options != recording.options:
                recording.set_options(options)
            manifest = view.get("manifest") or {}
            if not isinstance(manifest.get("aircraft", {}), dict):
                manifest = {**manifest, "aircraft": {}}   # unreadable aircraft metadata is missing metadata
            displayed_aircraft, aircraft_source = aircraft_for_view(view, current_models, aircraft.value)
            if aircraft_source in ("selected", "planned"):
                # The profile with the chosen pusher option, not the profile's default one.
                option = (view.get("flight_setup") or {}).get("pusher") if aircraft_source == "planned" else pusher.value
                displayed_aircraft = plan_models.get((displayed_aircraft.get("id"), option)) or displayed_aircraft
            firmware_text, model_text = recording_versions(manifest)
            aircraft_readout.text = f"{firmware_text} · Provisional simulation"
            if model_text:
                aircraft_readout.text += f" · Model {model_text}"
            if manifest:
                aircraft_readout.text += " · Displaying " + (str(displayed_aircraft.get("label") or aircraft_name(displayed_aircraft) or "aircraft not recorded")
                                                             if aircraft_source == "recorded" else "aircraft not recorded")
            aircraft_readout.text += f" · AeroDB {displayed_aircraft.get('aero_database_version') or 'not recorded'}"
            cg = body_vector(displayed_aircraft.get("cg_body_xyz_m"))
            if not manifest and forward_choices:
                cg = [TRANSITION_CG_X[cg_case.value], 0, TRANSITION_CG_Z]
            origin = displayed_aircraft.get("moment_center_body_xyz_m")
            cg_readout.text = (f"Simulation CG body xyz (m, target, not measured): {'not recorded' if cg is None else cg} · "
                               f"Source moment center (m): {'not recorded' if origin is None else origin} · x forward / z down")
            cg_summary.set_visibility(cg is not None and (bool(manifest) or forward_choices))
            if cg is not None:
                cg_summary.text = ("Recorded simulation CG" if manifest and not active else "Simulation CG (target, not measured)") + ": " + \
                    " · ".join(f"{axis} {1000*value:+g} mm" for axis, value in zip("xyz", cg)) + " · body axes"
            is_back = manifest.get("test_kind") == "back_transition"
            is_transition = manifest.get("test_kind") in ("quad_transition", "back_transition")
            metric_labels["longest_forward_without_lift_s"].text = "Accepted hover interval" if is_back else "Accepted forward interval"
            metric_labels["hover_peak_abs_pitch_deg"].text = "Initial forward peak pitch" if is_back else "Initial hover peak pitch"
            metrics_note.text = "Acceptance covers a sustained interval; pitch and altitude extremes cover the whole released flight. The initial peak covers its first 10 s."
            metrics_panel.set_visibility(is_transition)
            metrics_note.set_visibility(is_transition)
            for key, value in transition_metrics(view).items():
                unit = "s" if key.endswith("_s") else "m" if key.endswith("_m") else "°"
                metric_readouts[key].text = "—" if value is None else f"{value:.1f}{'' if unit == '°' else ' '}{unit}"
            forward_trim = manifest.get("forward_trim") or {}
            trim_readout.text = (f"Forward trim at {forward_trim['speed_m_s']:g} m/s: elevator "
                                 f"{math.degrees(forward_trim['control']['de']):+.2f}° · "
                                 f"pusher {100*forward_trim['control']['throttle']:.1f}% · "
                                 f"parameters: {manifest.get('transition_plan', {}).get('parameter_set', manifest.get('forward_parameter_set', 'unknown'))}"
                                 if forward_trim else "Forward trim is computed for the selected speed and CG when the flight initializes.")
            trim_readout.set_visibility(bool(forward_trim) or forward_choices)
            context = manifest if manifest else {"parameter_overlay": {"Q_ENABLE": int(hover_setup or maneuver.value == "back_transition")}}
            mode_options = session_modes(context)
            if mode_select.options != mode_options:
                mode_select.set_options(mode_options, value=18 if 18 in mode_options else 5)
            if not view.get("interactive") and view.get("mode") in mode_options:
                mode_select.value = view["mode"]
            mode_help.text = MODE_HELP.get(mode_select.value, "Choose a flight mode.")
            forward_mode = 18 in mode_options and (mode_select.value in PLANE_MODES or mode_select.value == 25)
            if forward_mode:
                mode_help.text += " The electric pusher is estimated; forward-flight results depend on the simulation CG."
            mode_scope.text = vehicle_scope(displayed_aircraft, vtol=18 in mode_options)
            mode_limits.text = ("Pusher: simulation estimate, not bench validated. CG and inertia remain unconfirmed. Servo travel is proposed at ±30°, with uncalibrated linkage. Earlier forward-CG passes used ±20° travel. "
                                "No ground contact or mission upload. AUTOLAND is unavailable for QuadPlane." if 18 in mode_options else
                                "Air-start simulation: no runway/contact model, mission upload or guided-target entry.")
            if 18 not in mode_options and displayed_aircraft.get("id") in PT15_PROFILES:
                mode_limits.text = "PT1.5 forward trim air start · lift off · fixed-wing modes only. Pusher hardware, CG and inertia remain provisional; no runway/contact model."
            if manifest.get("ground_contact"):
                mode_limits.text = "AUTO flies the built-in takeoff, hover and landing mission. Flat-ground gear is provisional; forward transition remains unvalidated."
                if mode_select.value in (10, 13, 20, 21):
                    mode_help.text = "This ground session includes physical gear contact and an uploaded VTOL mission. Mode changes are disabled while the automatic sequence runs."
            mode_limits.text += " Simulation CG (target, not measured) and provisional aircraft model. Control data cover β=0 only; flight outside that plane uses endpoint assumptions."
            error.text = view.get("error") or ""
            error.set_visibility(bool(error.text))
            historical = not active and view.get("run_id") is not None
            plan_again.set_visibility(historical)
            analyze_short.set_visibility(historical and view.get("report") is not None)
            mode_name = view.get("mode_name")
            current_mode.text = mode_name if mode_name else "Mode —"
            mode_title = f"{MODE_LABELS.get(view.get('mode'), 'Flight mode')} · {mode_name}" if mode_name else "Flight mode: awaiting firmware"
            if mode_title_shown[0] != mode_title:
                mode_title_shown[0] = mode_title
                current_mode.props(f'title="{mode_title}"')
            arm_state.text, arm_tone = arming_badge(view)
            arm_state.classes(replace=f"fd-arm-badge fd-arm-{arm_tone}")
            command = view.get("command") or {}
            pending = command.get("status") in ("queued", "sent", "accepted")
            enabled = (active and view.get("interactive") and view["status"] == "FREE FLIGHT"
                       and not view.get("stale_truth") and not view.get("stale_mavlink") and not view.get("error")
                       and view.get("mode_controls_ready", True))
            mode_select.set_enabled(enabled and not pending)
            apply_mode.set_enabled(enabled and not pending)
            mode_controls.set_visibility(bool(view.get("interactive")) and not spectating)
            command_text = command.get("text", "")
            if command.get("status") in ("rejected", "timeout"):
                target = MODE_NAMES.get(command.get("mode"), "Mode")
                command_text = f"{target} request {command['status']}: {command_text}"
            command_status.text = command_text
            command_status.classes(replace="text-sm text-amber-200" if command.get("status") in ("rejected", "timeout") else "text-sm text-sky-200")
            control_hint.text = ("Choose a mode, then select Change mode. The firmware confirms each request." if enabled else
                                 "Saved recording frozen at the sample selected in Analyze. Nothing is running." if view.get("frozen") else
                                 "Saved recording · displays show the last sample. Edit the plan above to start a new flight." if historical else
                                 "This test controls flight modes automatically." if active and manifest and not view.get("interactive") else
                                 "Calibrating and arming — mode controls unlock when ready." if active else
                                 "Motors cannot arm until a flight is started.")
            stale = view.get("stale_mavlink") or view.get("stale_truth")
            link_status.text = "Recorded" if historical else "Link closing" if view.get("finishing") else "Link waiting" if active and (view.get("truth") is None or view.get("awaiting_firmware")) else "Link stale" if active and stale else "Link live" if active else "Offline"
            health = view.get("health") or {}
            fix, satellites = health.get("gps_fix"), health.get("satellites")
            gps_status.text = "GPS: " + ("unknown" if fix is None else f"{'3D fix' if fix >= 3 else 'no 3D fix'} · {satellites if satellites is not None else '—'} satellites")
            ekf = health.get("ekf_ok")
            ekf_status.text = "Navigation: " + ("unknown" if ekf is None else "ready" if ekf else "initializing")
            ekf_status.classes(replace="text-amber-200" if ekf is False else "text-slate-300")
            faults = health.get("sensor_faults", [])
            system_status.text = "Checks: " + (", ".join(faults) if faults else "healthy" if health.get("system_known") else "pending")
            system_status.classes(replace="text-amber-200" if faults else "text-slate-300")
            # A saved recording already says so beside the flight time; no link state to show.
            link_status.classes(replace="fd-line-link " + ("fd-link-recorded" if historical else "fd-link-stale" if active and stale else
                                                           "fd-link-live" if active and view.get("truth") is not None else "fd-link-idle"))
            voltage, remaining = health.get("battery_v"), health.get("battery_pct")
            battery_status.text = "Battery (sim): " + ("unknown" if voltage is None else f"{voltage:.1f} V") + ("" if remaining is None else f" · {remaining}%")
            battery_status.set_visibility(voltage is not None)
            title, detail, tone, step_index = flight_story(view)
            if launch_pending[0]:
                title, detail, tone, step_index = "Preparing your flight", activity["detail"], "neutral", 1
            if spectating:
                title = "Watching another visitor's flight · " + title.replace("your flight", "the flight")
                step_index = 0
            flight_title.text, flight_detail.text = title, detail
            # Readiness during startup and in the Engineering view (failed checks also reach Messages).
            readiness_panel.set_visibility(bool(view.get("run_id") or active) and (bool(activity) or view_mode[0] == "engineering"))
            flight_panel.classes(remove="fd-result-neutral fd-result-success fd-result-error fd-result-warning", add=f"fd-result-{tone}")
            flight_name.text = maneuver.options.get(maneuver.value, "") if isinstance(maneuver.options, dict) else ""
            aircraft_tag.text = aircraft_name(displayed_aircraft) or "Unknown aircraft"
            # Own live flights are labelled in the 3D view; the bar names only other scopes.
            display_scope.text = ("WATCHING · READ-ONLY" if spectating else "SAVED RECORDING" if historical
                                  else "" if active else "FLIGHT STATUS")
            display_scope.set_visibility(bool(display_scope.text))
            for index, step in enumerate(workflow_steps):
                step.classes(replace="nicegui-row fd-workflow-step items-center gap-3 " + ("fd-step-current" if index == step_index else "fd-step-done" if index < step_index else ""))
                if index == step_index:
                    step.props('aria-current="step"')
                else:
                    step.props(remove="aria-current")
            if active and view.get("run_id"):
                seen_active.add(view["run_id"])
            state_label, state_tone = session_state(view, launching=launch_pending[0], queued=queued, spectating=spectating,
                                                    seen_active=view.get("run_id") in seen_active)
            if status_shown[0] != (state_label, state_tone):
                status_shown[0] = (state_label, state_tone)
                status.text = state_label
                status.classes(replace=f"fd-session-status fd-state-{state_tone}")
            source_label.text = ("SITL · watching another visitor's flight, read-only" if spectating else
                                 "SITL · recording" if historical else "SITL · live" if active else "SITL")
            recorded_setup = view.get("flight_setup") or {}
            target_time = recorded_setup.get("duration_s") or manifest.get("scenario_options", {}).get("duration_s")
            flight_time = view.get("free_time_s")
            timed = flight_time is not None and target_time is not None and target_time > 0
            flight_progress.set_visibility(timed)
            flight_duration.set_visibility(timed)
            if timed:
                # Half-percent steps: the bar looks the same and is sent a few times a second, not ten.
                flight_progress.value = round(min(1, max(0, flight_time/target_time))*200)/200
                flight_duration.text = f"{flight_time:.1f} / {target_time:g} s"
            overview_context.text = detail
            transition_run = manifest.get("test_kind") == "quad_transition"
            acceptance_note.text = (FORWARD_TRANSITION_ACCEPTANCE if transition_run else
                                    "Each automatic test checks its recorded duration and scenario-specific limits. Hover checks include attitude, altitude and lift motor range. Interactive sessions record completion; they do not establish flight stability.")
            if is_back:
                acceptance_note.text = BACK_TRANSITION_ACCEPTANCE
            if manifest.get("doublet_plan"):
                acceptance_note.text = "Doublet checks verify both actual physical input lobes, neutral input restoration, recorded duration and attitude envelope. Returned-near-trim response is reported separately. Nonzero sideslip uses unmeasured β assumptions."
            acceptance_note.text += " These are simulation results from a provisional model; the physical aircraft and its CG still need validation."
            if transition_run and view.get("report") and "mode_evidence" not in view["report"]:
                acceptance_note.text += " This archived verdict uses its original checks, which confirmed FBWA at the end; stronger heartbeat reanalysis is saved separately."
            messages = view.get("notifications", [])
            visible = [m for m in messages if message_filter.value == "All messages" or m["severity"] <= 4]
            stamp_messages = (view.get("run_id"), message_filter.value, repr(visible))
            if last_messages[0] != stamp_messages:
                zero = flight_time_origin(view) or 0.
                message_table.rows = [{**m, "id": i, "time": f"T{m['time_s']-zero:+.1f} s"} for i, m in reversed(list(enumerate(visible)))]
                message_table.update()
                last_messages[0] = stamp_messages
            warning_count = sum(m['severity'] <= 4 for m in messages)
            warning_label = "warning" if warning_count == 1 else "warnings"
            messages_tab.props(f'label="Messages · {warning_count} recorded {warning_label}"' if warning_count and historical else f'label="Messages · {warning_count} {warning_label}"' if warning_count else 'label="Messages"')
            message_count.text = f"{len(visible)} shown · {len(messages)} recent messages" + (" · past events from this recording" if historical else " · latest 200 retained")
            row = view["truth"]
            values_status.text, values_stale = flight_values_status(view)
            values_panel.classes(add="fd-values-stale" if values_stale else "", remove="" if values_stale else "fd-values-stale")
            for key, value in numeric_flight_values(view).items():
                if key in value_readouts:
                    value_readouts[key].text = value
            update_fly(view, displayed_aircraft, historical)
            model = (view.get("manifest") or {}).get("control_model")
            if model:
                travel = model["assumed_travel_deg"]
                travel_readout.text = (f"Assumed travel: elevator ±{travel['elevator']:g}° · aileron ±{travel['aileron']:g}° · rudder ±{travel['rudder']:g}° · "
                                       f"{'linear extrapolation' if model['deflection_policy'] == 'linear' else 'endpoint hold'} · uncalibrated. " + control_coverage_text(displayed_aircraft))
            elif row is not None:
                travel_readout.text = "Recorded travel setup: see manifest. " + control_coverage_text(displayed_aircraft)
            else:
                travel_readout.text = (f"Assumed surface travel ±{30 if prototype_setup else 20}° · linear extrapolation · uncalibrated. "
                                       + control_coverage_text(displayed_aircraft))
            show_alerts(flight_alerts(view), bool(view.get("run_id")) or active)
            if row is None:
                progress.text = activity["title"] if activity else "Select a flight test to begin."
                connection.text = "Waiting for firmware" if active else "Firmware not running"
                aero_readout.text = ""
                report.text = ""
                run_label.text = "" if view["run_id"] is None else f"Run: {view['run_id']}"
                return
            t = row["time_s"]
            free = view["free_time_s"]
            progress.text = f"Simulator clock {t:.1f} s · " + ("calibrating / arming on ground" if free is None and manifest.get("ground_contact") else
                                              "calibrating / arming" if free is None else
                                              f"{free:.1f} s since takeoff command" if manifest.get("ground_contact") else f"{free:.1f} s free flight")
            def angle(value, form=".3f"):
                return f"{value:{form}}°" if isinstance(value, (int, float)) and math.isfinite(value) else "—"
            de = (row.get("control") or {}).get("de")
            # Older recordings may lack the air-relative angles: show a dash, not an error.
            aero_readout.text = (f"α {angle(row.get('alpha_deg'))} · β {angle(row.get('beta_deg'))} · Elevator "
                                 f"{angle(math.degrees(de) if isinstance(de, (int, float)) else None, '+.2f')}")
            connection.text = (("LIVE · " if active else "RUN ENDED · Last sample: ") +
                               f"{'ARMED' if view['armed'] else 'DISARMED'} · "
                               f"Mode {view.get('mode_name') or view['mode']} · "
                               f"EKF flags {view['ekf_flags']} · Physics {row['physics_rate_hz']} Hz · "
                               f"{'BOOTSTRAP HOLD' if row['hold'] else 'FIRMWARE CONTROL'}")
            run_label.text = f"Run: {view['run_id']} · Logs: {view['directory']}"
            displayed_directory[0] = view.get("directory")
            result = view["report"]
            if result is not None:
                rms = result.get("attitude_rms_error_deg")
                if result.get("test_kind") in ("quad_transition", "back_transition"):
                    report.text = transition_result_text(result, row)
                elif result.get("test_kind") == "control_doublet":
                    report.text = doublet_result_text(result)
                elif result.get("test_kind") == "quad_hover" and rms:
                    report.text = (f"{view['status']} · Nominal hover · Roll / pitch RMS {rms[0]:.3f}° / {rms[1]:.3f}° · "
                                   f"Altitude error ≤{result['settled_max_altitude_error_m']:.2f} m · "
                                   f"Horizontal drift {result['horizontal_displacement_m']:.1f} m (QHOVER)")
                elif result.get("test_kind") == "manual_elevator_demo":
                    report.text = (f"{view['status']} · MANUAL elevator input · "
                                   f"Pitch excursion {result['pitch_excursion_deg']:.2f}° · "
                                   f"Final pitch error {result['final_5s_pitch_error_deg']:.2f}°")
                else:
                    report.text = (f"{view['status']} · " + (f"FDM target tracking · Roll / pitch RMS {rms[0]:.4f}° / {rms[1]:.4f}°" if rms else result.get("error", "Run ended")))
            else:
                report.text = ""
            put(timing, timing_text(result) if result is not None else "")
            # Display updates only; no physics or MAVLink calls from a browser timer.
            if view_mode[0] == "plots" and plots:
                fresh = refreshed_figures(manager, figure_cache, view, last_plot[0])
                if fresh is not None:
                    last_plot[0], figures = fresh
                    for name, figure in figures.items():
                        plots[name].figure = figure
                        plots[name].update()
                    plots["Doublet input"].set_visibility(bool(manifest.get("doublet_plan")))

        aircraft.on_value_change(lambda: aircraft_changed())
        initial_point.on_value_change(lambda: point_changed())
        maneuver.on_value_change(lambda: maneuver_changed())
        altitude.on_value_change(lambda: conditions_changed())
        speed.on_value_change(lambda: conditions_changed())
        atmosphere.on_value_change(lambda: atmosphere_changed())
        for airfield_field in (elevation, temperature):
            airfield_field.on_value_change(lambda: airfield_changed())
        duration.on_value_change(lambda: (None if syncing_setup[0] else adjusted.__setitem__(0, None), refresh()))
        cg_case.on_value_change(lambda: (refresh(), schedule_cg_card()))
        pusher.on_value_change(lambda: (refresh(), schedule_cg_card()))
        compare_button.on_click(lambda: compare_file(compare_path.value or ""))
        compare_upload.on_upload(compare_uploaded)
        ui.timer(.5, schedule_cg_card, once=True)
        transition_parameters.on_value_change(lambda: refresh())
        for field in (wind_speed, wind_from, gust, failure, failure_time):
            field.on_value_change(lambda: refresh())
        failure_on.on_value_change(lambda: (cleared_failure.__setitem__(0, None), refresh()))
        duration_down.on_click(lambda: step_duration(-5))
        duration_up.on_click(lambda: step_duration(5))
        reset_button.on_click(reset_plan)
        save_plan.on_click(save_plan_clicked)
        leave_queue.on_click(stop_clicked)
        lift_part.on("click", lambda: set_focus("lift"))
        pusher_part.on("click", lambda: set_focus("pusher"))
        ui.add_head_html("<style>" + Path(__file__).with_name("plan_theme.css").read_text() + "</style>")
        ui.add_head_html("<style>" + Path(__file__).with_name("analyze_theme.css").read_text() + "</style>")
        set_view(requested_view, push=False)
        # The passive observer publishes at 10 Hz. Hidden plots are not rebuilt,
        # and an unchanged attitude sample is not sent to the browser again.
        detail_tabs.on_value_change(lambda: refresh())

        def tick():
            refresh()
            refresh_timer.interval = interval[0]  # see refresh_interval; plots follow plot_key
        refresh_timer = ui.timer(.1, tick)
