"""Numeric flight instruments from observed FDM state and firmware outputs."""

import math

VALUE_LABELS = {
    "airspeed": "True airspeed · m/s", "altitude": "Altitude · m", "climb": "Climb rate · m/s",
    "heading": "Heading · °", "roll_rate": "Roll rate · °/s", "pitch_rate": "Pitch rate · °/s",
    "yaw_rate": "Yaw rate · °/s", "pusher": "Pusher command · %",
    "lift_fl": "Lift FL · µs", "lift_fr": "Lift FR · µs", "lift_rl": "Lift RL · µs", "lift_rr": "Lift RR · µs",
    "elevator": "Elevator · °", "pusher_current": "Pusher current · A",
    "battery": "Lift pack · V / A", "battery_used": "Lift pack used · mAh", "wind": "Wind · m/s",
}
# Measured elevator coverage of the 11 October control delivery.
MEASURED_ELEVATOR_DEG = 15.
# The neutral (alpha, beta) table is from 25 m/s only. The 11 October neutral cases at
# 10 and 15 m/s show markedly lower lift (CL at alpha 0: 0.08 and 0.27 vs 0.36), so
# forward flight between these speeds rests on 25 m/s coefficients.
LOW_SPEED_DATA_M_S = (3., 20.)
# Per-cell voltage under load treated as low for the 12S lift pack.
LOW_CELL_V = 3.5


def numeric_flight_values(view):
    values = dict.fromkeys(VALUE_LABELS, "—")
    row = view.get("truth")
    if row is None:
        return values
    x = row.get("state") or []

    def display(value, digits=2):
        if not isinstance(value, (int, float)) or not math.isfinite(value):
            return "—"
        if abs(value) < .5 * 10**-digits:
            value = 0.
        return f"{value:.{digits}f}"

    if len(x) >= 12 and all(math.isfinite(v) for v in x):
        phi, theta = x[6:8]
        # State velocities are body-frame components; climb is earth vertical.
        down = -math.sin(theta)*x[3] + math.sin(phi)*math.cos(theta)*x[4] + math.cos(phi)*math.cos(theta)*x[5]
        # True airspeed is the recorded air-relative speed only. Groundspeed (inertial
        # speed) is never shown in its place; rows without it show a dash.
        values.update(airspeed=display(row.get("true_airspeed_m_s")), altitude=display(-x[2]),
                      climb=display(-down), heading=display(round(math.degrees(x[8]) % 360, 1) % 360, 1))
        for key, value in zip(("roll_rate", "pitch_rate", "yaw_rate"), x[9:12]):
            values[key] = display(math.degrees(value), 1)
    values["pusher"] = display(100*(row.get("control") or {}).get("throttle"), 1) if (row.get("control") or {}).get("throttle") is not None else "—"
    control = row.get("control") or {}
    if isinstance(control.get("de"), (int, float)):
        values["elevator"] = display(math.degrees(control["de"]), 1)
    pusher = row.get("pusher") or {}
    if isinstance(pusher.get("current_a"), (int, float)):
        values["pusher_current"] = display(pusher["current_a"], 1)
    battery = (row.get("sensor") or {}).get("battery") or {}
    if isinstance(battery.get("voltage"), (int, float)):
        values["battery"] = f"{display(battery['voltage'], 1)} / {display(battery.get('current'), 0)}"
    if isinstance(row.get("battery_consumed_mah"), (int, float)):
        values["battery_used"] = display(row["battery_consumed_mah"], 0)
    wind = row.get("wind_ned_m_s")
    values["wind"] = display(math.hypot(wind[0], wind[1]), 1) if wind else "0.0" if "wind_ned_m_s" in row else "—"
    pwm = row.get("pwm") or []
    for key, index in (("lift_fr", 4), ("lift_rr", 7), ("lift_rl", 5), ("lift_fl", 6)):
        if len(pwm) > index and pwm[index] != 0:
            values[key] = display(pwm[index], 0)
    return values


def earth_velocity(state):
    """NED velocity (north, east, down) in m/s from a truth state, or None.

    ``state[3:6]`` is the inertial velocity in body axes (u, v, w) and ``state[6:9]`` the ZYX
    Euler angles; the rotation is the standard body-to-NED direction cosine matrix.
    """
    if not isinstance(state, (list, tuple)) or len(state) < 9:
        return None
    u, v, w, phi, theta, psi = state[3:9]
    if not all(isinstance(x, (int, float)) and math.isfinite(x) for x in (u, v, w, phi, theta, psi)):
        return None
    cf, sf, ct, st, cp, sp = math.cos(phi), math.sin(phi), math.cos(theta), math.sin(theta), math.cos(psi), math.sin(psi)
    north = ct*cp*u + (sf*st*cp - cf*sp)*v + (cf*st*cp + sf*sp)*w
    east = ct*sp*u + (sf*st*sp + cf*cp)*v + (cf*st*sp - sf*cp)*w
    down = -st*u + sf*ct*v + cf*ct*w
    return north, east, down


def speed_values(row):
    """The three speeds of one truth row, in m/s, each None when unavailable.

    ``true_airspeed`` is the recorded air-relative speed (never derived here);
    ``groundspeed`` the horizontal earth-relative speed; ``inertial_speed`` the magnitude of the
    full 3-D inertial velocity, which is what the hover acceptance checks use.
    """
    row = row or {}
    state = row.get("state")
    tas = row.get("true_airspeed_m_s")
    tas = float(tas) if isinstance(tas, (int, float)) and not isinstance(tas, bool) and math.isfinite(tas) else None
    ned = earth_velocity(state)
    return {"true_airspeed": tas,
            "groundspeed": None if ned is None else math.hypot(ned[0], ned[1]),
            "inertial_speed": None if ned is None else math.sqrt(sum(c*c for c in state[3:6]))}


def air_value(row, index):
    """Recorded air-relative value of a history row: 0 TAS m/s, 1 alpha deg, 2 beta deg, or None.

    Live rows carry them as ``true_airspeed_m_s``/``alpha_deg``/``beta_deg``; display history
    rows as ``air``. Missing or non-finite values stay None so plots show a gap.
    """
    air = row.get("air")
    if air is None:
        air = tuple(row.get(key) for key in ("true_airspeed_m_s", "alpha_deg", "beta_deg"))
    value = air[index] if len(air) > index else None
    return float(value) if isinstance(value, (int, float)) and not isinstance(value, bool) and math.isfinite(value) else None


def _number(value):
    return isinstance(value, (int, float)) and not isinstance(value, bool) and math.isfinite(value)


# The runner's work after its planned end: close the physics log (join up to 3 s), analyse the
# flight, stop the firmware (terminate, wait up to 5 s, then kill), join again (2 s) and write
# report.json. About 4 s in the live SITL runs; this bound leaves room for a loaded host. It is a
# display limit only: no runner or session timeout depends on it.
FINALIZING_LIMIT_S = 30.


def simulation_ended_age(view):
    """Seconds since the runner marked its planned end (``sitl.lifecycle``), or None.

    Only an active run that has neither an error nor a stop request counts; the marker is never
    written by a failed or stopped flight.
    """
    if not view.get("active") or view.get("error") or view.get("status") in ("STOPPED", "ERROR"):
        return None
    ended = view.get("simulation_ended")
    age = ended.get("age_s") if isinstance(ended, dict) else None
    return age if _number(age) and age >= 0 else None


def flight_finishing(view):
    """True while the runner finalises a flight that reached its planned end.

    Evidence is the runner's own marker, written when its flight loop ends at the planned
    duration (or, for the ground mission, at landing), not the elapsed flight time: a stream that
    stops shortly before the end is a fault. The state lasts at most ``FINALIZING_LIMIT_S``; a
    runner that has not finished by then is shown as stale again (``settle_view``).
    """
    age = simulation_ended_age(view)
    return age is not None and age <= FINALIZING_LIMIT_S


def settle_view(view):
    """The snapshot as the page presents it; the snapshot itself is not modified.

    - Finalising (``flight_finishing``): ``finishing`` is set and the stale flags are cleared,
      so the planned shutdown is not reported as a lost connection.
    - Finalising for longer than ``FINALIZING_LIMIT_S``: ``finalizing_overdue_s`` is set and the
      stale flags are kept, so the page shows STALE with a critical alert.
    - Startup hold before the firmware's first heartbeat: ``awaiting_firmware`` is set and the
      MAVLink stale flag is cleared; the startup line reports progress. After the first
      heartbeat, a silent firmware is reported as stale as before.

    Errors and stop requests are never settled: they keep their own state.
    """
    age = simulation_ended_age(view)
    awaiting = (bool(view.get("active")) and not view.get("error") and view.get("status") not in ("STOPPED", "ERROR")
                and bool((view.get("truth") or {}).get("hold")) and view.get("mode") is None
                and bool(view.get("stale_mavlink")))
    if age is None and not awaiting:
        return view
    view = dict(view)
    if age is not None and age <= FINALIZING_LIMIT_S:
        view.update(finishing=True, stale_truth=False, stale_mavlink=False)
    elif age is not None:
        view["finalizing_overdue_s"] = age
    elif awaiting:
        view.update(awaiting_firmware=True, stale_mavlink=False)
    return view


def flight_values_status(view):
    if view.get("truth") is None:
        return "WAITING FOR FLIGHT DATA", False
    if view.get("active"):
        if view.get("finishing"):
            return "FLIGHT COMPLETE · SAVING", False
        if view.get("stale_truth") or view.get("stale_mavlink"):
            return "STALE · LAST RECEIVED VALUES", True
        if view["truth"].get("hold"):
            return "STARTUP · AIRCRAFT HELD", False
        return "LIVE", False
    if view.get("frozen"):
        return "RECORDED · SELECTED SAMPLE", False
    return "RECORDED · LAST SAMPLE", False


def live_alerts(row, cells=12):
    """Short warnings a test engineer should see while flying, from one frame record."""
    if row is None or row.get("hold"):
        return []
    alerts = []
    if row.get("failure_active"):
        alerts.append("Failure injected")
    control = row.get("control") or {}
    if isinstance(control.get("de"), (int, float)) and abs(math.degrees(control["de"])) > MEASURED_ELEVATOR_DEG:
        alerts.append(f"Elevator beyond measured ±{MEASURED_ELEVATOR_DEG:g}° CFD data")
    elif row.get("control_coverage_exceeded"):
        alerts.append("Outside measured aerodynamic data")
    pusher = row.get("pusher") or {}
    if pusher.get("above_sustainable_current"):
        # The configured limit of this run's pusher; older rows without it get no number.
        limit = pusher.get("sustainable_current_a")
        alerts.append(f"Pusher above {limit:g} A {pusher.get('current_limit_label', 'sustainable current')}"
                      if isinstance(limit, (int, float)) and math.isfinite(limit) else
                      f"Pusher above its {pusher.get('current_limit_label', 'sustainable current')}")
    airspeed = row.get("true_airspeed_m_s")
    if isinstance(airspeed, (int, float)) and LOW_SPEED_DATA_M_S[0] <= airspeed < LOW_SPEED_DATA_M_S[1]:
        alerts.append("Below 20 m/s: wing-body aero from 25 m/s data; 10–15 m/s CFD shows less lift")
    voltage = ((row.get("sensor") or {}).get("battery") or {}).get("voltage")
    if isinstance(voltage, (int, float)) and voltage < LOW_CELL_V*cells:
        alerts.append(f"Lift pack below {LOW_CELL_V:g} V/cell")
    return alerts


# Live alerts that describe model coverage rather than the flight itself.
MODEL_ALERT_PREFIXES = ("Elevator beyond measured", "Outside measured aerodynamic data", "Below 20 m/s")


def flight_alerts(view):
    """Alerts for one snapshot, grouped by kind, with nothing dropped.

    ``critical``: lost or stale simulator/firmware connections and compromised simulation timing. ``operational``: injected
    failures and current or voltage limits. ``model``: aerodynamic coverage, extrapolation and
    low-speed data notes; ``model_summary`` merges the overlapping ones into one line and
    ``model`` keeps every original message for the details view.
    """
    row = view.get("truth")
    active = bool(view.get("active"))
    critical, model = [], []
    # Before the first truth row the run is still starting, which the status line reports.
    if active and row is not None and view.get("stale_truth"):
        critical.append("FDM connection stale")
    if active and row is not None and view.get("stale_mavlink"):
        critical.append("MAVLink connection stale")
    if _number(view.get("finalizing_overdue_s")):
        critical.append(f"Recording not finished {view['finalizing_overdue_s']:.0f} s after the planned end")
    if view.get("timing_compromised"):
        critical.append("Simulation timing compromised: result not reliable")
    alerts = live_alerts(row)
    operational = [a for a in alerts if not a.startswith(MODEL_ALERT_PREFIXES)]
    model = [a for a in alerts if a.startswith(MODEL_ALERT_PREFIXES)]
    extrapolated = []
    if row is not None:
        if row.get("control_coverage_exceeded"):
            model.append("Model uses estimates outside measured aerodynamic data")
        extrapolated = list((row.get("control_coverage") or {}).get("extrapolated_surfaces", []))
        if extrapolated:
            model.append("Control deflection extrapolated: " + ", ".join(extrapolated))
    parts = []
    for alert in alerts:
        if alert.startswith("Elevator beyond measured"):
            parts.append(alert + (" · extrapolated" if "elevator" in extrapolated else ""))
        elif alert.startswith("Outside measured aerodynamic data"):
            parts.append(alert)
        elif alert.startswith("Below 20 m/s"):
            parts.append("Below 20 m/s: aerodynamics from 25 m/s data")
    others = [s for s in extrapolated if not (s == "elevator" and any(p.startswith("Elevator beyond") for p in parts))]
    if others:
        parts.append("Control deflection extrapolated: " + ", ".join(others))
    if row is not None and row.get("control_coverage_exceeded") and not parts:
        parts.append("Model uses estimates outside measured aerodynamic data")
    historical = not active and view.get("run_id") is not None
    return {"critical": critical, "operational": operational, "model": model,
            "model_summary": " · ".join(parts), "recorded": historical}
