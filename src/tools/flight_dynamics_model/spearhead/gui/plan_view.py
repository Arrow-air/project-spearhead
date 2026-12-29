"""Plan view: a small presentation model of the flight plan, derived from the backend.

Nothing here is a second configuration database. Every number and choice comes from the
existing sources and is only rearranged for display:

==========================  =========================================================
Aircraft and propulsion     ``aircraft.aircraft_summary`` of the selected profile
CG cases                    ``flight_setup.TRANSITION_CGS`` (names, approximate static
                            margins, elevator limit) and ``TRANSITION_CG_X`` / ``_Z``
Maneuvers, points, limits   ``flight_setup`` and ``FlightSetup.validate``
Failures                    ``flight_setup.FAILURES``, checked with ``FlightSetup.validate``
Motor identity              ``fly_view.LIFT_MOTORS`` (FDM order, ArduPilot number, GLB node)
Phase timing                the runners' command functions (see ``flight_sequence``)
Air at the airfield         ``atmosphere.Atmosphere`` (every derived value; none here)
Wind and gusts              ``flight_setup.GUST_START_S`` / ``GUST_DURATION_S``, ``wind``
==========================  =========================================================

The backend stays authoritative: the page submits a ``FlightSetup``, which validates again
when the flight starts.
"""

from __future__ import annotations

import math
import re
from dataclasses import replace

from ..atmosphere import equivalent_airspeed
from .flight_setup import (DOUBLET_LABELS, EARLIER_AIRCRAFT, FAILURES, GUST_DURATION_S, GUST_START_S, HOVER_DOUBLET_LABELS,
                           MIN_DURATION, TRANSITION_CG_X, TRANSITION_CG_Z, TRANSITION_CGS, TRANSITION_PARAMETERS,
                           FlightSetup, forward_start)
from .fly_view import LIFT_LOCATIONS, LIFT_MOTORS

PLAN_FORMAT = "spearhead-flight-plan"
PLAN_FORMAT_VERSION = 2   # 2 adds the atmosphere fields; version 1 plans still load
MAX_DURATION_S = 600
_SM = re.compile(r"SM ≈ ([0-9]+(?:\.[0-9]+)?) %")


def _finite(value):
    return isinstance(value, (int, float)) and not isinstance(value, bool) and math.isfinite(value)


# ------------------------------------------------------------------ centre of gravity

def cg_cases():
    """The selectable CG cases in their backend order, with what their labels state.

    The static margin is the approximate value in the backend label (October AeroDB estimate at
    22 m/s); it is not recomputed here. ``position`` places the case on an aft-to-forward scale
    spanning the defined cases only: it is not a stability ranking.
    """
    xs = [TRANSITION_CG_X[key] for key in TRANSITION_CGS]
    lo, hi = min(xs), max(xs)
    cases = []
    for key, label in TRANSITION_CGS.items():
        match = _SM.search(label)
        x = TRANSITION_CG_X[key]
        cases.append({
            "id": key,
            "name": label.split(" · ")[0],
            "label": label,
            "x_mm": round(1000*x, 1),
            "z_mm": round(1000*TRANSITION_CG_Z, 1),
            "static_margin_pct": float(match.group(1)) if match else None,
            "elevator_limited": "elevator-limited" in label,
            "default": "default" in label,
            "position": 0.5 if hi == lo else round((x-lo)/(hi-lo), 4),
        })
    return cases


def cg_case(key):
    return next(case for case in cg_cases() if case["id"] == key)


# ------------------------------------------------------------------ aircraft

def part_model(part):
    """The model name of one component, or ``None`` when the metadata does not name it."""
    return part.get("model") if isinstance(part, dict) and isinstance(part.get("model"), str) else None


def _size(part):
    if not isinstance(part, dict):
        return None
    diameter, pitch = part.get("diameter_in"), part.get("pitch_in")
    return f"{diameter:g}×{pitch:g} in" if _finite(diameter) and _finite(pitch) else None


def aircraft_panel(summary):
    """What the left column shows about the simulated configuration.

    Values are the model's: masses, CG and inertia are build estimates, not measurements. A
    profile either gives the pusher its own supply voltage or shares the nominal lift voltage.
    """
    summary = summary or {}
    pusher = summary.get("pusher_estimate") if isinstance(summary.get("pusher_estimate"), dict) else {}
    limit = pusher.get("output_limit")
    cg = summary.get("cg_body_xyz_m")
    return {
        "id": summary.get("id"),
        "label": summary.get("label"),
        "mass_kg": summary.get("mass_kg") if _finite(summary.get("mass_kg")) else None,
        "voltage_v": summary.get("battery_voltage_v") if _finite(summary.get("battery_voltage_v")) else None,
        "pusher_voltage_v": summary.get("pusher_voltage_v") if _finite(summary.get("pusher_voltage_v")) else None,
        "voltage_note": ("Nominal voltage of the 12S lift pack. The pusher has its own 12S pack at the same nominal "
                         "voltage. Thrust uses these constant voltages; sag is only reported to the firmware's battery monitor."
                         if _finite(summary.get("pusher_voltage_v")) else
                         "Nominal pack voltage of the model. It feeds both the lift curve and the pusher "
                         "estimate; the PT1.5 build carries a separate pusher battery, which this profile "
                         "does not represent separately."),
        "tail_incidence_deg": summary.get("tail_incidence_deg") if _finite(summary.get("tail_incidence_deg")) else None,
        "lift": {"count": len(LIFT_MOTORS), "motor": part_model(summary.get("lift_motor")),
                 "esc": part_model(summary.get("lift_esc")), "propeller": part_model(summary.get("lift_propeller")),
                 "size": _size(summary.get("lift_propeller"))},
        "pusher": {"installed": summary.get("pusher_installed") is not False,
                   "motor": part_model(pusher.get("motor")), "esc": part_model(pusher.get("esc")),
                   "propeller": part_model(pusher.get("propeller")), "size": _size(pusher.get("propeller")),
                   "option": pusher.get("option"), "label": pusher.get("label"),
                   "output_limit_pct": round(100*limit, 2) if _finite(limit) else None,
                   "current_limit_a": pusher.get("sustainable_current_a") if _finite(pusher.get("sustainable_current_a")) else None,
                   "current_limit_label": pusher.get("current_limit_label")},
        "profile_cg_mm": [round(1000*c, 1) for c in cg] if isinstance(cg, list) and len(cg) == 3 and all(map(_finite, cg)) else None,
        "moment_center_mm": ([round(1000*c, 1) for c in summary["moment_center_body_xyz_m"]]
                             if isinstance(summary.get("moment_center_body_xyz_m"), list) else None),
        "aero_database_version": summary.get("aero_database_version"),
        "geometry_version": summary.get("geometry_version"),
        "description": summary.get("description"),
    }


# ------------------------------------------------------------------ atmosphere

def atmosphere_panel(air, height_m=0., *, true_airspeed=0., chord_m=None):
    """Derived air values for the page, all computed by ``atmosphere.Atmosphere``.

    ``height_m`` is where the aircraft starts (0 on the ground). The Reynolds number is a
    diagnostic: the aerodynamic coefficients do not depend on it.
    """
    field, start = air.at(0.), air.at(height_m)
    values = start.as_dict()
    return {**values, "elevation_m": air.elevation_m, "height_m": height_m,
            "field_temperature_c": field.temperature_k-273.15, "isa_offset_k": air.isa_offset_k,
            "field_density_kg_m3": field.density,
            "equivalent_airspeed_m_s": equivalent_airspeed(true_airspeed, start.density) if true_airspeed else None,
            "reynolds": start.reynolds(true_airspeed, chord_m) if true_airspeed and chord_m else None}


def start_height(setup):
    """Height above the airfield at release; ``altitude_m`` is the takeoff target of a ground start."""
    return 0. if setup.initial_point == "ground" else float(setup.altitude_m)


def isa_offset_text(offset_k):
    return "standard temperature" if abs(offset_k) < .05 else f"ISA {offset_k:+.1f} °C".replace("-", "−")


def motor_markers(summary):
    """Marker data for the viewer: GLB node, ArduPilot motor number, location and hardware.

    The lift order and numbering come from ``fly_view.LIFT_MOTORS`` (FDM order FR, RR, RL, FL =
    ArduPilot motors 1, 4, 2, 3); the failure codes from ``flight_setup.FAILURES``.
    """
    panel = aircraft_panel(summary)
    markers = []
    for corner, number, node in LIFT_MOTORS:
        code = f"lift_{corner.lower()}_out"
        markers.append({"node": node, "id": f"M{number}", "location": LIFT_LOCATIONS[corner], "kind": "lift",
                        "motor": panel["lift"]["motor"], "propeller": panel["lift"]["propeller"],
                        "failure": code if code in FAILURES else None})
    if panel["pusher"]["installed"]:
        markers.append({"node": "Pusher_prop", "id": "P", "location": "Pusher", "kind": "pusher",
                        "motor": panel["pusher"]["motor"], "propeller": panel["pusher"]["propeller"],
                        "failure": "pusher_out" if "pusher_out" in FAILURES else None})
    return markers


def failure_target(code):
    """``(marker id, location)`` for a failure code, or ``None`` for failures without a motor."""
    for corner, number, _ in LIFT_MOTORS:
        if code == f"lift_{corner.lower()}_out":
            return f"M{number}", LIFT_LOCATIONS[corner]
    return ("P", "Pusher") if code == "pusher_out" else None


# ------------------------------------------------------------------ failures

def failure_options(setup):
    """Every failure with whether this setup allows it, judged by ``FlightSetup.validate``.

    The failure time is moved inside the flight for the check only, so a failure is offered
    when its component and the maneuver allow it; the time itself is validated separately.
    """
    try:
        replace(setup, failure="none").validate()
    except (ValueError, TypeError):
        # The rest of the setup is invalid: availability cannot be judged yet (``None``).
        return [{"id": code, "label": label, "available": None, "reason": None, "target": failure_target(code)}
                for code, label in FAILURES.items() if code != "none"]
    options = []
    for code, label in FAILURES.items():
        if code == "none":
            continue
        time_s = setup.failure_time_s if 0 <= setup.failure_time_s < setup.duration_s else 0.
        try:
            replace(setup, failure=code, failure_time_s=time_s).validate()
            reason = None
        except ValueError as exc:
            reason = str(exc)
        options.append({"id": code, "label": label, "available": reason is None, "reason": reason,
                        "target": failure_target(code)})
    return options


def compatible_failure(setup):
    """The setup with an incompatible failure removed, and what was removed (or ``None``)."""
    if setup.failure == "none":
        return setup, None
    option = next(item for item in failure_options(setup) if item["id"] == setup.failure)
    if option["available"] is not False:
        return setup, None
    return replace(setup, failure="none"), {"failure": setup.failure, "label": FAILURES[setup.failure],
                                            "reason": option["reason"]}


# ------------------------------------------------------------------ flight sequence

def _step(title, detail, start=None, end=None):
    return {"title": title, "detail": detail, "start_s": start, "end_s": end}


def flight_sequence(setup):
    """The planned phases, with times only where the runner fixes them.

    Times count from release (ground starts: from lift spin-up). The timings mirror the runners'
    command functions, which the tests check directly:

    - hover → forward: ``transition.transition_command`` requests QHOVER before 10 s, then FBWA;
      the pusher ramps over 5 s once FBWA is confirmed, a moment the plan cannot know.
    - forward → hover: ``back_transition.back_transition_command`` holds FBWA until 10 s, then
      requests QLOITER.
    - hover doublets: ``hover_doublets.hover_doublet_plan`` (10 s settle, two 2 s pulses,
      recovery from 15 s).
    - forward doublets: ``doublets.doublet_plan`` (10 s trim, two pulses of ``pulse_s``, recovery
      one second later).

    Requested modes are requests: the firmware confirms them, and a planned transition may not
    complete. Ground missions are event-driven: takeoff and landing take as long as they take.
    """
    duration = float(setup.duration_s)
    hover = not setup.is_forward
    if setup.initial_point == "ground":
        steps = [_step("Takeoff", "VTOL climb · event-driven"),
                 _step("Hover", f"{duration:g} s hover"),
                 _step("Landing", "VTOL descent · event-driven")]
        return {"steps": steps, "timed": False, "duration_s": duration, "clock": "from lift spin-up",
                "note": "Takeoff and landing are not part of the hover time; their length is not fixed."}
    start = (f"Hover · {setup.altitude_m:g} m" if hover else f"Trim · {setup.speed_m_s:g} m/s")
    if setup.maneuver == "transition":
        steps = [_step("Hover", "QHOVER", 0., 10.), _step("Transition", "FBWA requested · pusher ramp 5 s after confirmation", 10.),
                 _step("Forward flight", "FBWA · if the handover completes")]
        note = "Passing needs a firmware handover and 10 s of forward flight without lift support."
    elif setup.maneuver == "back_transition":
        steps = [_step("Forward flight", "FBWA trim", 0., 10.), _step("Braking", "QLOITER requested", 10.),
                 _step("Hover", "QLOITER · if confirmed")]
        note = "Passing needs at least 10 s of confirmed low-speed hover."
    elif setup.maneuver in DOUBLET_LABELS and hover:
        from ..sitl.hover_doublets import hover_doublet_plan
        # Timing only: the synthetic parameters below do not affect start, pulse or recovery.
        plan = hover_doublet_plan(setup.maneuver, {"Q_M_THST_HOVER": .5, "Q_A_ANGLE_MAX": 15.})
        mode = "QSTABILIZE" if plan["excitation_mode"] == 17 else "QHOVER"
        steps = [_step(start, "QHOVER settle", 0., plan["start_s"]-1),
                 _step("Input", f"{mode} · {HOVER_DOUBLET_LABELS[setup.maneuver].split(' · ')[-1]} · "
                       f"{plan['pulse_s']:g} s each way from {plan['start_s']:g} s", plan["start_s"]-1, plan["recovery_at_s"]),
                 _step("Recovery", "QHOVER · sticks neutral", plan["recovery_at_s"])]
        note = "The input is delivered only in a confirmed mode; recovery is observed, not guaranteed."
    elif setup.maneuver in DOUBLET_LABELS:
        from ..sitl.doublets import DOUBLETS
        pulse, begin = DOUBLETS[setup.maneuver]["pulse_s"], 10.
        recovery = begin+2*pulse+1   # doublets.doublet_plan
        steps = [_step(start, "FBWA", 0., begin-1),
                 _step("Input", f"MANUAL · {DOUBLET_LABELS[setup.maneuver].split(' · ')[-1]} · "
                       f"{pulse:g} s each way from {begin:g} s", begin-1, recovery),
                 _step("Recovery", "FBWA", recovery)]
        note = "Input-delivery checks do not establish stability."
    elif setup.maneuver == "hold":
        steps = [_step("Air start", start), _step("Hold", "QHOVER" if hover else "FBWA"),
                 _step("Checks", "after the flight")]
        note = "Acceptance is judged on the recorded flight."
    elif setup.maneuver == "interactive":
        steps = [_step("Air start", start), _step("Interactive", "mode changes on request · sticks neutral")]
        note = "No scripted input; you may request flight modes."
    else:
        steps = [_step("Air start", start), _step(MANEUVER_TITLE.get(setup.maneuver, setup.maneuver), "scripted")]
        note = None
    for step in steps:
        if step["start_s"] is not None and step["start_s"] >= duration:
            step["beyond_end"] = True
    return {"steps": steps, "timed": True, "duration_s": duration, "clock": "from release", "note": note}


MANEUVER_TITLE = {"steps": "Pitch / roll steps", "plus": "Attitude disturbance", "minus": "Attitude disturbance",
                  "elevator": "Elevator doublet", "manual": "Surface checks"}


def planned_events(setup):
    """Gust and failure on the flight clock, with whether they fall inside the flight."""
    duration = float(setup.duration_s)
    clock = "from lift spin-up" if setup.initial_point == "ground" else "from release"
    events = []
    if setup.gust_m_s:
        start, end = GUST_START_S, GUST_START_S+GUST_DURATION_S
        within = "inside" if end <= duration else "partial" if start < duration else "outside"
        events.append({"kind": "gust", "start_s": start, "end_s": end, "within": within,
                       "label": f"Gust +{setup.gust_m_s:g} m/s · {start:g}–{end:g} s"})
    if setup.failure != "none":
        target = failure_target(setup.failure)
        name = f"{target[1]} · {target[0]}" if target else FAILURES[setup.failure]
        events.append({"kind": "failure", "start_s": float(setup.failure_time_s), "end_s": None,
                       "within": "inside" if 0 <= setup.failure_time_s < duration else "outside",
                       "label": f"{name} cut at {setup.failure_time_s:g} s · scheduled"})
    return {"clock": clock, "events": events}


# ------------------------------------------------------------------ readiness

def plan_check(setup_or_error):
    """Readiness of a draft: blocking errors, engineering warnings, assumptions and notes.

    ``setup_or_error`` is a validated ``FlightSetup`` or the ``ValueError`` its validation raised.
    A ready plan is a valid configuration, not a prediction that the maneuver will succeed.
    """
    if isinstance(setup_or_error, Exception):
        return {"level": "invalid", "title": "Invalid configuration", "blocking": [str(setup_or_error)],
                "warnings": [], "assumptions": [], "info": []}
    setup = setup_or_error
    warnings, assumptions, info = [], [], []
    for event in planned_events(setup)["events"]:
        if event["kind"] == "gust" and event["within"] == "outside":
            warnings.append(f"The gust starts at {event['start_s']:g} s, after this {setup.duration_s:g} s flight ends: it will not occur.")
        elif event["kind"] == "gust" and event["within"] == "partial":
            warnings.append(f"The gust lasts until {event['end_s']:g} s; this {setup.duration_s:g} s flight ends during it.")
    case = cg_case(setup.cg_case)
    if case["elevator_limited"]:
        warnings.append(f"{case['name']} CG: elevator authority is limited at this CG.")
    if setup.air is not None and setup.maneuver == "back_transition":
        from ..sitl.transition import transition_parameters
        eas = equivalent_airspeed(setup.speed_m_s, setup.air.density(setup.altitude_m))
        minimum = transition_parameters(setup.transition_parameters)["AIRSPEED_MIN"]
        if eas < minimum:
            warnings.append(f"In this air {setup.speed_m_s:g} m/s true airspeed is {eas:.1f} m/s equivalent airspeed, below the "
                            f"firmware's AIRSPEED_MIN of {minimum:g} m/s. The firmware does not complete its forward "
                            "startup there, so this test ends before release. Start faster.")
    if setup.failure != "none":
        info.append(f"{FAILURES[setup.failure]} is scheduled at {setup.failure_time_s:g} s; the firmware is not told.")
    assumptions.append("CG, mass and inertia are simulation estimates, not measurements.")
    if setup.air is not None:
        assumptions.append("Wooden pusher propeller: no data exists for it; the map of another propeller of the same size stands in.")
        assumptions.append("Tail at −2°: local CFD increments for 17–28 m/s, held constant outside. The model is not "
                           "validated for hover or transition control margins.")
        offset = setup.air.isa_offset_k
        if abs(offset) >= .05:
            assumptions.append(f"The firmware assumes standard temperature; this air is {isa_offset_text(offset)}. Its "
                               "airspeed ratio and motor compensation carry that error, as on the aircraft. The simulated "
                               "barometer does not show the height error a real one would have.")
    if setup.maneuver == "interactive":
        info.append("Interactive: pilot sticks stay neutral; request modes during the flight.")
    level = "attention" if warnings else "ready"
    title = "Ready to simulate" if level == "ready" else "Ready · check the notes"
    return {"level": level, "title": title, "blocking": [], "warnings": warnings, "assumptions": assumptions, "info": info}


# ------------------------------------------------------------------ export

def plan_export(setup, summary=None, *, firmware=None):
    """A reproducible, documented JSON plan. No paths, visitor data or runtime state.

    ``setup`` holds exactly the ``FlightSetup`` fields; ``FlightSetup(**plan["setup"])``
    rebuilds it. ``model`` identifies the configuration it was planned against.
    """
    setup = setup.validate()
    summary = summary or {}
    pusher = summary.get("pusher_estimate") if isinstance(summary.get("pusher_estimate"), dict) else {}
    return {
        "format": PLAN_FORMAT,
        "format_version": PLAN_FORMAT_VERSION,
        "setup": setup.as_dict(),
        "described": {
            "maneuver": setup.maneuver, "scenario": setup.scenario,
            "cg_body_xyz_m": [TRANSITION_CG_X[setup.cg_case], 0., TRANSITION_CG_Z],
            "transition_parameters": TRANSITION_PARAMETERS.get(setup.transition_parameters),
            "min_duration_s": MIN_DURATION.get(setup.maneuver, 15), "max_duration_s": MAX_DURATION_S,
            "times": "seconds after release (ground starts: after lift spin-up)",
            "wind_from": "meteorological: direction the wind blows from, degrees clockwise from north",
            "altitude_m": "initial height above the airfield, m AGL (ground starts: takeoff target)",
            "speed_m_s": "initial true airspeed, m/s",
            "atmosphere": None if setup.air is None else {**setup.air.record(),
                                                          "initial": setup.air.at(start_height(setup)).as_dict()},
            "gust": {"start_s": GUST_START_S, "duration_s": GUST_DURATION_S, "shape": "1-cosine",
                     "added_to": "steady wind, same direction"} if setup.gust_m_s else None,
        },
        "model": {"aircraft_id": summary.get("id"), "aircraft_label": summary.get("label"),
                  "aero_database_version": summary.get("aero_database_version"),
                  "geometry_version": summary.get("geometry_version"),
                  "pusher_option": pusher.get("option"), "firmware": firmware},
    }


def plan_from_export(data):
    """The ``FlightSetup`` of an exported plan (validated)."""
    if not isinstance(data, dict) or data.get("format") != PLAN_FORMAT or data.get("format_version") not in (1, PLAN_FORMAT_VERSION):
        raise ValueError("Not a Spearhead flight plan of a supported version")
    setup = data["setup"]
    if data["format_version"] == 1 and setup.get("aircraft") not in EARLIER_AIRCRAFT:
        raise ValueError("A version 1 plan names an aircraft without a recorded atmosphere")
    return FlightSetup(**setup).validate()


# ------------------------------------------------------------------ viewer overlay

def plan_overlay(setup_or_error, summary, *, focus=None, editable=True, label=None, cg_key=None):
    """The numbers and short labels the viewer needs to annotate the stationary aircraft.

    ``focus`` is ``"lift"``, ``"pusher"`` or a marker id the user inspects. A scheduled failure
    is shown as scheduled, never as having happened.
    """
    setup = None if isinstance(setup_or_error, Exception) else setup_or_error
    # The CG marker follows the selected case even while another field is invalid.
    key = setup.cg_case if setup else cg_key
    case = cg_case(key) if key in TRANSITION_CGS else None
    failure = None
    if setup and setup.failure != "none":
        target = failure_target(setup.failure)
        failure = {"code": setup.failure, "marker": target[0] if target else None,
                   "time_s": float(setup.failure_time_s),
                   "text": f"Scheduled · {target[0] if target else FAILURES[setup.failure]} cut at {setup.failure_time_s:g} s"}
    wind = None
    if setup and (setup.wind_speed_m_s or setup.gust_m_s):
        wind = {"from_deg": float(setup.wind_from_deg), "speed_m_s": float(setup.wind_speed_m_s),
                "gust_m_s": float(setup.gust_m_s)}
    return {"v": 1, "editable": bool(editable), "label": label,
            "cg": None if case is None else {"x_mm": case["x_mm"], "text": f"CG {case['x_mm']:g} mm"},
            "markers": motor_markers(summary), "focus": focus, "failure": failure, "wind": wind}


def is_forward_point(point):
    return forward_start(point)
