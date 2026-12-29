"""What happened in an automated flight, next to whether its acceptance interval was met.

Acceptance looks for one sustained interval. It says nothing about the rest of the flight, so a
report also records the firmware's transition messages, the injected failure and when it took
effect, the altitude lost afterwards and the state at the end. Nothing here changes a verdict.

Times are seconds after release. Firmware messages carry the simulation time at which the runner
received them, a fraction of a second after the firmware sent them.
"""

import math

import numpy as np

from .truth_log import free_records

# A drop of this size below the altitude at the failure, or at the end of the accepted interval,
# is stated as a warning. It is a reporting threshold, not an acceptance limit.
ALTITUDE_LOSS_WARNING_M = 10.
STARTED, REACHED, DONE = "Transition started", "Transition airspeed reached", "Transition done"
WAITING, TIMED_OUT = "Transition airspeed wait", "Transition failed"
FAILURE_LABELS = {"lift_fr_out": "front right lift motor out", "lift_rr_out": "rear right lift motor out",
                  "lift_rl_out": "rear left lift motor out", "lift_fl_out": "front left lift motor out",
                  "pusher_out": "pusher cut", "battery_low": "low battery"}
MODES = {5: "FBWA", 11: "RTL", 17: "QSTABILIZE", 18: "QHOVER", 19: "QLOITER", 20: "QLAND", 21: "QRTL"}


def qualifying_intervals(t, qualifies):
    """Every stretch of at least two consecutive qualifying samples, in seconds after release."""
    flags = np.concatenate(([False], np.asarray(qualifies, dtype=bool), [False]))
    edges = np.flatnonzero(flags[1:] != flags[:-1])
    return [{"start_s": float(t[a]), "end_s": float(t[b-1]), "duration_s": float(t[b-1]-t[a])}
            for a, b in zip(edges[::2], edges[1::2]) if b-a > 1]


def failure_label(kind):
    return FAILURE_LABELS.get(kind, str(kind).replace("_", " "))


def _relation(interval, failure_at):
    if failure_at is None or interval["end_s"] <= failure_at:
        return "before"
    return "after" if interval["start_s"] >= failure_at else "spans"


def _timeline(events, release_at, failure_at, failure_kind, intervals):
    rows = []
    for event in events:
        at, name = event.get("time_s"), event.get("event")
        if not isinstance(at, (int, float)) or at < release_at:
            continue
        text = {"mode_requested": f"Runner requested {MODES.get(event.get('mode'), event.get('mode'))}",
                "forward_mode_confirmed": "Firmware confirmed FBWA",
                "cruise_command_started": "Script starts moving to the cruise command",
                "cruise_command_reached": "Cruise command reached",
                "cruise_command_withdrawn": f"Cruise command withdrawn: {event.get('reason')}",
                "firmware_message": f"Firmware: {event.get('text')}",
                "release": "Released"}.get(name)
        if text is not None:
            rows.append({"time_s": float(at-release_at), "event": text})
    if failure_at is not None:
        rows.append({"time_s": failure_at, "event": f"Injected failure active: {failure_label(failure_kind)}"})
    for interval in intervals:
        rows.append({"time_s": interval["start_s"], "event": "Acceptance limits met"})
        rows.append({"time_s": interval["end_s"], "event": f"Acceptance limits no longer met or flight ended, after {interval['duration_s']:.2f} s"})
    return sorted(rows, key=lambda row: row["time_s"])


def flight_record(path, release_at, *, events, failure, satisfied, intervals=(), required_s=None):
    """Summary, timeline and warnings of a released flight; ``None`` when nothing was released."""
    time, altitude, speed, recorded, climb, tilt, active = [], [], [], [], [], [], []
    if release_at is None:
        return None
    for row in free_records(path):
        if row["time_s"] < release_at:   # A ground start waits, not held, until the lift motors spin.
            continue
        x = row["state"]
        time.append(row["time_s"]); altitude.append(-x[2]); active.append(bool(row.get("failure_active")))
        air = row.get("true_airspeed_m_s")
        recorded.append(air is not None)
        speed.append(math.sqrt(x[3]**2+x[4]**2+x[5]**2) if air is None else air)
        sp, cp, st, ct = math.sin(x[6]), math.cos(x[6]), math.sin(x[7]), math.cos(x[7])
        climb.append(st*x[3]-sp*ct*x[4]-cp*ct*x[5]); tilt.append((math.degrees(x[6]), math.degrees(x[7])))
    if not time:
        return None
    t = np.array(time)-release_at
    altitude = np.array(altitude)
    kind = None if failure is None else failure["kind"]
    first = next((i for i, flag in enumerate(active) if flag), None)
    failure_at = None if first is None else float(t[first])
    intervals = [{**interval, "relative_to_failure": _relation(interval, failure_at)} if kind else dict(interval)
                 for interval in intervals]
    accepted = next((i for i in intervals if required_s is not None and i["duration_s"] >= required_s), None)
    messages = [(float(e["time_s"]-release_at), str(e.get("text", ""))) for e in events
                if e.get("event") == "firmware_message" and e.get("time_s", -math.inf) >= release_at]
    firmware = {key: [at for at, text in messages if text.startswith(prefix)] for key, prefix in
                (("waiting_s", WAITING), ("started_s", STARTED), ("airspeed_reached_s", REACHED),
                 ("done_s", DONE), ("timeout_s", TIMED_OUT))}

    def loss_after(at):
        later = altitude[t >= at]
        return float(max(0., later[0]-later.min())) if len(later) else 0.

    altitude_record = {"start_m": float(altitude[0]), "minimum_m": float(altitude.min()), "minimum_at_s": float(t[altitude.argmin()]),
                       "maximum_m": float(altitude.max()), "maximum_at_s": float(t[altitude.argmax()]), "final_m": float(altitude[-1]),
                       "loss_after_failure_m": None if failure_at is None else loss_after(failure_at),
                       "loss_after_accepted_interval_m": None if accepted is None else loss_after(accepted["end_s"])}
    final = {"time_s": float(t[-1]), "altitude_m": float(altitude[-1]), "climb_rate_m_s": float(climb[-1]),
             "true_airspeed_m_s" if recorded[-1] else "inertial_speed_m_s": float(speed[-1]),
             "roll_deg": tilt[-1][0], "pitch_deg": tilt[-1][1],
             "within_acceptance_limits": bool(intervals and intervals[-1]["end_s"] == float(t[-1])) if required_s is not None else None}
    speed_name = "true airspeed" if recorded[-1] else "inertial speed"
    state = f"{altitude[-1]:.0f} m, {speed[-1]:.1f} m/s {speed_name}, {'climbing' if climb[-1] >= 0 else 'descending'} at {abs(climb[-1]):.1f} m/s"
    warnings = []
    for at in firmware["timeout_s"]:
        later = [done for done in firmware["done_s"] if done > at]
        again = any(e.get("event") == "mode_requested" and e.get("mode") == 5 and e["time_s"]-release_at >= at for e in events)
        retry = "after the test script requested FBWA again" if again else "on a later attempt"
        warnings.append(f"The firmware's transition timed out at {at:.1f} s. " +
                        (f"It completed at {later[0]:.1f} s, {retry}." if later else "It did not complete afterwards."))
    if kind:
        if failure_at is None:
            warnings.append(f"The {failure_label(kind)} failure set for {failure['start_s']:g} s never became active.")
        else:
            text = f"Failure injected: {failure_label(kind)} at {failure_at:.1f} s."
            if satisfied and accepted is not None:
                text += {"before": f" The accepted interval ended before it, at {accepted['end_s']:.1f} s.",
                         "spans": f" The accepted interval ({accepted['start_s']:.1f}–{accepted['end_s']:.1f} s) began before it and ended after it.",
                         "after": f" The accepted interval ({accepted['start_s']:.1f}–{accepted['end_s']:.1f} s) lies entirely after it."}[accepted["relative_to_failure"]]
                text += " This does not show that the aircraft recovered from the failure."
            warnings.append(text)
    after_failure, after_interval = altitude_record["loss_after_failure_m"], altitude_record["loss_after_accepted_interval_m"]
    if after_failure is not None and after_failure >= ALTITUDE_LOSS_WARNING_M:
        warnings.append(f"Altitude fell {after_failure:.0f} m after the failure.")
    elif after_interval is not None and after_interval >= ALTITUDE_LOSS_WARNING_M:
        warnings.append(f"Altitude fell {after_interval:.0f} m after the accepted interval.")
    if satisfied and final["within_acceptance_limits"] is False:
        warnings.append(f"The flight ended outside the acceptance limits: {state}.")
    elif satisfied and warnings:
        warnings.append(f"Final state: {state}.")
    return {"acceptance": {"satisfied": bool(satisfied), "required_interval_s": required_s, "qualifying_intervals": intervals},
            "firmware_transition": {**firmware, "timed_out": bool(firmware["timeout_s"]),
                                    "completed_after_timeout": bool(firmware["timeout_s"] and any(d > firmware["timeout_s"][0] for d in firmware["done_s"]))},
            "failure": None if kind is None else {"kind": kind, "scheduled_s": float(failure["start_s"]), "first_active_s": failure_at},
            "altitude": altitude_record, "final_state": final, "warnings": warnings,
            "timeline": _timeline(events, release_at, failure_at, kind, intervals)}


def add_flight_record(report, output, release_at, *, events, failure, required_s=None):
    """Put the record into ``report``. A damaged log must not cost the runner its report."""
    path = output / "truth.jsonl"
    if not path.exists():
        return
    try:
        report["flight_record"] = flight_record(path, release_at, events=events, failure=failure, satisfied=report["passed"],
                                                intervals=report.get("qualifying_intervals", ()), required_s=required_s)
    except (OSError, ValueError, KeyError, TypeError, IndexError) as exc:
        report["flight_record_error"] = repr(exc)
