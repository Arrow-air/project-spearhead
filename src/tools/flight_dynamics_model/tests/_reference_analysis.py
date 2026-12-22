"""The post-flight analyses as they were before they read truth logs one record at a time
(copied from 3c50600 unchanged but for one relative import, now at the top), as the
reference for test_truth_analysis.py."""

import json
from pathlib import Path

import numpy as np

from spearhead.sitl.metrics import ELEVATOR_PULSES, STEPS, command_at, step_response  # noqa: F401
from spearhead.sitl.transition import confirmed_forward_samples, confirmed_mode_samples  # noqa: F401
from spearhead.sitl.back_transition import HOVER_MODE  # noqa: F401



# metrics.py
def analyse_truth(path, initial, scenario, duration, perturbation=None):
    rows = [json.loads(line) for line in Path(path).open()]
    free = [r for r in rows if not r["hold"]]
    if not free:
        raise ValueError("No hold-free physics frames")
    t = np.array([r["time_s"] for r in free])
    t -= t[0]
    state = np.array([r["state"] for r in free])
    pwm = np.array([r["pwm"][:4] for r in free])
    attitude = np.rad2deg(state[:, 6:8])
    target = np.rad2deg(initial[6:8]) if scenario == "manual" else np.array([0., np.trunc(np.rad2deg(initial[7])*100)/100])
    target_series = np.tile(target, (len(t), 1))
    if scenario == "steps":
        for i, ti in enumerate(t):
            axis, _, amplitude = command_at(ti)
            if axis is not None:
                target_series[i, axis] += amplitude
    error = attitude-target_series
    saturated = np.any((pwm <= 1000) | (pwm >= 2000), axis=1)
    run_lengths = []
    count = 0
    dt = float(np.median(np.diff(t)))
    for flag in saturated:
        if flag:
            count += 1
        else:
            run_lengths.append(count*dt)
            count = 0
    run_lengths.append(count*dt)
    speed = np.linalg.norm(state[:, 3:6], axis=1)
    rms = np.sqrt(np.mean(error**2, axis=0))
    steps = []
    recovery = []
    if perturbation is not None and any(perturbation):
        for axis in range(2):
            outside = np.flatnonzero(abs(error[:, axis]) > .1)
            recovery.append(0. if not len(outside) else
                            (None if outside[-1] == len(t)-1 else float(t[outside[-1]+1])))
    if scenario == "steps":
        for start, axis, _ in STEPS:
            selected = (t >= start) & (t < start+12)
            if not np.any(selected) or t[selected][-1] < start+11.9:
                raise ValueError("Incomplete step test")
            _, _, amplitude = command_at(start)
            response = step_response(t[selected]-start, attitude[selected, axis], target[axis]+amplitude, amplitude)
            steps.append({"start_s": start, "axis": ["roll", "pitch"][axis], **response})
    return {"passed": bool(t[-1] >= duration-.05 and max(rms) < .5 and max(run_lengths) < 1
                            and all(step["passed"] for step in steps)
                            and all(value is not None and value < 5 for value in recovery)),
            "free_flight_s": float(t[-1]), "physics_frames": len(free),
            "target_attitude_deg": target.tolist(), "attitude_rms_error_deg": rms.tolist(),
            "attitude_peak_error_deg": np.max(abs(error), axis=0).tolist(),
            "final_state": state[-1].tolist(), "speed_range_m_s": [float(min(speed)), float(max(speed))],
            "release_altitude_m": float(-state[0, 2]),
            "max_altitude_deviation_m": float(np.max(abs(state[:, 2]-state[0, 2]))),
            "max_altitude_deviation_from_air_start_m": float(np.max(abs(state[:, 2]-initial[2]))),
            "saturation_fraction": float(np.mean(saturated)), "max_saturation_s": max(run_lengths),
            "alpha_range_deg": [min(r["alpha_deg"] for r in free), max(r["alpha_deg"] for r in free)],
            "beta_range_deg": [min(r["beta_deg"] for r in free), max(r["beta_deg"] for r in free)],
            "outside_control_coverage_fraction": float(np.mean([r["control_coverage_exceeded"] for r in free])),
            "extrapolated_deflection_fraction": float(np.mean([bool((r.get("control_coverage") or {}).get("extrapolated_surfaces")) for r in free])),
            "disturbance_recovery_s": recovery, "steps": steps}


# metrics.py
def analyse_elevator_truth(path, initial, trim, duration, *, surface_limit_deg=5.):
    """Separate input-demonstration checks, not nominal FBWA tracking criteria."""
    report = analyse_truth(path, initial, "manual", duration)
    rows = [json.loads(line) for line in Path(path).open()]
    free = [r for r in rows if not r["hold"]]
    t = np.array([r["time_s"] for r in free])
    t -= t[0]
    elevator = np.rad2deg([r["control"]["de"] for r in free])
    baseline = float(np.rad2deg(trim.de))
    pitch = np.rad2deg([r["state"][7] for r in free])
    pulses = []
    for start, end, delta in ELEVATOR_PULSES:
        # RC updates at 20 Hz; assess the interior, excluding command latency.
        selected = (t >= start+.2) & (t <= end-.1)
        measured = None if not selected.any() else float(np.median(elevator[selected])-baseline)
        ok = measured is not None and abs(measured-delta) < .03 and selected.sum() >= 100
        pulses.append({"start_s": start, "end_s": end, "requested_delta_deg": delta,
                       "measured_delta_deg": measured, "passed": bool(ok)})
    after = t >= duration-5
    final_error = float(np.max(abs(pitch[after]-np.rad2deg(initial[7])))) if after.any() else None
    excursion = float(np.max(abs(pitch-np.rad2deg(initial[7]))))
    neutral = ((t < 9.8) | (t > 13.2))
    checks = {"complete_duration": report["free_flight_s"] >= duration-.05,
              "both_physical_pulses": all(p["passed"] for p in pulses),
              "neutral_surface_restored": bool(neutral.any() and np.max(abs(elevator[neutral]-baseline)) < .03),
              "visible_pitch_excursion": excursion >= 2.,
              "attitude_envelope": bool(np.max(abs(pitch)) < 15),
              "common_alpha_coverage": report["alpha_range_deg"][0] >= -5 and report["alpha_range_deg"][1] <= 0,
              "surface_travel": bool(np.max(abs(elevator)) <= surface_limit_deg),
              "no_saturation": report["max_saturation_s"] == 0,
              "returned_near_trim": final_error is not None and final_error < .5}
    report.update(passed=bool(all(checks.values())), test_kind="manual_elevator_demo",
                  demonstration_checks=checks, elevator_pulses=pulses,
                  elevator_range_deg=[float(min(elevator)), float(max(elevator))],
                  assumed_elevator_limit_deg=surface_limit_deg,
                  pitch_range_deg=[float(min(pitch)), float(max(pitch))],
                  pitch_excursion_deg=excursion, final_5s_pitch_error_deg=final_error,
                  trim_attitude_deg=report.pop("target_attitude_deg"),
                  attitude_excursion_rms_deg=report.pop("attitude_rms_error_deg"))
    return report


# doublets.py
def analyse_doublet(path, initial, plan, duration, release_at, *, telemetry_path=None):
    rows = [json.loads(line) for line in Path(path).open() if line.strip()]
    rows = [row for row in rows if not row["hold"]]
    if not rows or release_at is None:
        return {"passed": False, "test_kind": "control_doublet", "reason": "No free-flight doublet data", "doublet_plan": plan}
    times = np.array([r["time_s"] for r in rows]); t = times-release_at
    states = np.array([r["state"] for r in rows])
    actual = np.array([r["control"][plan["surface"]] for r in rows])
    if plan["unit"] == "deg":
        actual = np.rad2deg(actual)
    delta = actual-plan["trim_value"]
    manual, _ = confirmed_mode_samples(times, telemetry_path or Path(path).with_name("telemetry.jsonl"), 0)
    fbwa, _ = confirmed_mode_samples(times, telemetry_path or Path(path).with_name("telemetry.jsonl"), 5)
    pulses = []
    tolerance = .12 if plan["unit"] == "deg" else .003
    for index, sign in enumerate((1, -1)):
        start = plan["start_s"]+index*plan["pulse_s"]; end = start+plan["pulse_s"]
        selected = (t >= start+.2) & (t < end-.1)
        measured = float(np.median(delta[selected])) if selected.any() else None
        delivered = bool(selected.sum() >= 10 and manual[selected].all() and
                         np.max(abs(delta[selected]-sign*plan["amplitude"])) <= tolerance)
        pulses.append({"start_s": start, "end_s": end, "requested": sign*plan["amplitude"], "measured": measured, "delivered": delivered})
    neutral = (t >= plan["start_s"]+2*plan["pulse_s"]+.2) & (t < plan["recovery_at_s"]-.1)
    restored = bool(neutral.sum() >= 10 and manual[neutral].all() and np.max(abs(delta[neutral])) <= tolerance)
    attitude = np.rad2deg(states[:, 6:9]-initial[6:9]); attitude[:, 2] = np.rad2deg(np.unwrap(states[:, 8])-initial[8])
    rates = np.rad2deg(states[:, 9:12]); speed = np.linalg.norm(states[:, 3:6], axis=1)
    tail = t >= max(plan["recovery_at_s"]+5, duration-5)
    recovery = bool(tail.any() and np.max(abs(attitude[tail, :2])) <= 2 and np.max(abs(rates[tail])) <= 1 and
                    np.max(abs(speed[tail]-np.linalg.norm(initial[3:6]))) <= 1.5)
    checks = {"complete_duration": bool(t[-1] >= duration-.05), "both_inputs_delivered": all(p["delivered"] for p in pulses),
              "confirmed_recovery_mode": bool(fbwa[-1]),
              "neutral_input_restored": restored, "bounded_attitude": bool(np.max(abs(np.rad2deg(states[:, 6]))) <= 20 and
                                                                           np.max(abs(np.rad2deg(states[:, 7]))) <= 15)}
    return {"passed": all(checks.values()), "test_kind": "control_doublet", "experiment_checks": checks,
            "doublet_plan": plan, "pulses": pulses, "free_flight_s": float(t[-1]),
            "peak_attitude_change_deg": np.max(abs(attitude), axis=0).tolist(),
            "peak_rate_deg_s": np.max(abs(rates), axis=0).tolist(), "speed_range_m_s": [float(speed.min()), float(speed.max())],
            "max_altitude_deviation_m": float(np.max(abs(-states[:, 2]+initial[2]))), "returned_near_trim": recovery,
            "outside_control_coverage_fraction": float(np.mean([r.get("control_coverage_exceeded", False) for r in rows])),
            "interpretation": "Input experiment checks; recovery is reported separately. Yaw heading need not return. MANUAL excitation followed by frozen FBWA recovery."}


# back_transition.py
def analyse_back_transition(path, release_at, duration, initial_altitude, final_mode, idle_pwm=1185):
    rows = [json.loads(line) for line in Path(path).open() if line.strip()]
    rows = [r for r in rows if not r["hold"]]
    if not rows or release_at is None:
        return {"passed": False, "test_kind": "back_transition", "reason": "No free-flight frames"}
    times = np.array([r["time_s"] for r in rows]); t = times-release_at
    state = np.array([r["state"] for r in rows]); pwm = np.array([r["pwm"] for r in rows])
    speed = np.linalg.norm(state[:, 3:6], axis=1); tilt = np.rad2deg(state[:, 6:8]); altitude = -state[:, 2]
    # The inertial vertical rate comes from the recorded body state and attitude.
    phi, theta = state[:, 6], state[:, 7]
    vertical = -np.sin(theta)*state[:, 3]+np.sin(phi)*np.cos(theta)*state[:, 4]+np.cos(phi)*np.cos(theta)*state[:, 5]
    confirmed, evidence = confirmed_mode_samples(times, Path(path).with_name("telemetry.jsonl"), HOVER_MODE)
    hover = ((t >= 10) & confirmed & (speed <= 2) & (abs(vertical) <= 1) & (np.max(abs(tilt), axis=1) <= 10)
             & (abs(altitude-initial_altitude) <= 15) & (np.min(pwm[:, 4:8], axis=1) > idle_pwm)
             & np.array([r["control"]["throttle"] <= .002 for r in rows]))
    longest = current = 0.
    for i in range(1, len(t)):
        current = current+times[i]-times[i-1] if hover[i] and hover[i-1] else 0.
        longest = max(longest, current)
    checks = {"free_duration": bool(t[-1] >= duration-.02), "confirmed_qloiter": bool(final_mode == HOVER_MODE and confirmed[-1]),
              "sustained_hover": bool(longest >= 10), "final_hover_state": bool(hover[-1])}
    return {"passed": all(checks.values()), "test_kind": "back_transition", "checks": checks,
            "free_duration_s": float(t[-1]), "longest_hover_s": float(longest), "final_true_airspeed_m_s": float(speed[-1]),
            "peak_abs_pitch_deg": float(np.max(abs(tilt[:, 1]))), "altitude_loss_m": float(max(0, initial_altitude-altitude.min())),
            "initial_forward_peak_pitch_deg": float(np.max(abs(tilt[t < 10, 1]))) if np.any(t < 10) else None,
            "final_lift_pwm_us": pwm[-1, 4:8].tolist(), "final_pusher_fraction": float(rows[-1]["control"]["throttle"]),
            "mode_evidence": {"available": evidence, "mode": "QLOITER", "maximum_age_s": 2., "required_during_hover_interval": True}}


# hover_doublets.py
def analyse_hover_doublet(path, release_at, duration, initial, plan):
    rows = [json.loads(line) for line in Path(path).open() if line.strip()]
    rows = [r for r in rows if not r["hold"]]
    base = {"passed": False, "test_kind": "control_doublet", "doublet_plan": plan}
    if not rows or release_at is None:
        return dict(base, reason="No free hover doublet frames")
    times = np.array([r["time_s"] for r in rows]); t = times-release_at
    x = np.array([r["state"] for r in rows]); pwm = np.array([r["pwm"][4:8] for r in rows])
    telemetry = Path(path).with_name("telemetry.jsonl")
    records = [json.loads(line) for line in telemetry.open() if line.strip()] if telemetry.exists() else []
    rc = [(r["fdm_time_s"], r["message"].get(f"chan{plan['channel']}_raw")) for r in records
          if r["message"].get("mavpackettype") == "RC_CHANNELS"]
    rc = [(time, value) for time, value in rc if value is not None and 900 <= value <= 2100]
    rt = np.array([time-release_at for time, _ in rc]); rv = np.array([value for _, value in rc])
    excitation, _ = confirmed_mode_samples(times, telemetry, plan["excitation_mode"])
    recovered, _ = confirmed_mode_samples(times, telemetry, 18)
    pulses = []
    for index, sign in enumerate((1, -1)):
        start = plan["start_s"]+index*plan["pulse_s"]; end = start+plan["pulse_s"]
        selected = (rt >= start+.3) & (rt < end-.1)
        physical = (t >= start+.3) & (t < end-.1)
        target = round(plan["neutral_pwm"]+sign*plan["amplitude"]*plan["pwm_per_unit"])
        delivered = bool(selected.sum() >= 3 and physical.any() and excitation[physical].all() and
                         np.max(abs(rv[selected]-target)) <= 2)
        measured = float((np.median(rv[selected])-plan["neutral_pwm"])/plan["pwm_per_unit"]) if selected.any() else None
        pulses.append({"start_s": start, "end_s": end, "requested": sign*plan["amplitude"],
                       "measured": measured, "rc_pwm_us": target, "delivered": delivered})
    neutral = (rt >= 14.3) & (rt < 14.9)
    restored = bool(neutral.sum() >= 3 and np.max(abs(rv[neutral]-plan["neutral_pwm"])) <= 2)
    attitude = np.rad2deg(x[:, 6:9]-np.asarray(initial)[6:9]); attitude[:, 2] = np.rad2deg(np.unwrap(x[:, 8])-initial[8])
    rates = np.rad2deg(x[:, 9:12]); tail = t >= duration-5
    # QHOVER holds altitude and attitude, not horizontal position or original heading.
    near_trim = bool(tail.any() and np.max(abs(np.rad2deg(x[tail, 6:8]))) < 2 and np.max(abs(rates[tail])) < 1)
    checks = {"complete_duration": bool(t[-1] >= duration-.05), "both_inputs_delivered": all(p["delivered"] for p in pulses),
              "neutral_input_restored": restored, "confirmed_recovery_mode": bool(recovered[-1]),
              "bounded_attitude": bool(np.max(abs(np.rad2deg(x[:, 6:8]))) <= 20),
              "motor_range": bool(np.all((pwm >= 1100) & (pwm <= 1940))),
              "pusher_off": bool(max(r["control"]["throttle"] for r in rows) <= .01)}
    return dict(base, passed=all(checks.values()), experiment_checks=checks, pulses=pulses,
                free_flight_s=float(t[-1]), peak_attitude_change_deg=np.max(abs(attitude), axis=0).tolist(),
                peak_rate_deg_s=np.max(abs(rates), axis=0).tolist(),
                max_altitude_deviation_m=float(np.max(abs(-x[:, 2]+initial[2]))),
                final_altitude_offset_m=float(-x[-1, 2]+initial[2]),
                horizontal_displacement_m=float(np.linalg.norm(x[-1, :2]-x[0, :2])),
                lift_pwm_range_us=[int(pwm.min()), int(pwm.max())], returned_near_trim=near_trim,
                interpretation="Actual RC_CHANNELS proves pilot input delivery; FDM states and lift PWM record the response. QHOVER recovery holds altitude/attitude, not position or original yaw. Collective uses QSTABILIZE and the existing motor linearization; no controller tuning.")


# transition.py
def analyse_transition(path, release_at, duration, initial_altitude, final_mode, idle_lift_pwm=1185,
                       *, telemetry_path=None):
    rows = []
    with Path(path).open() as stream:
        for line in stream:
            row = json.loads(line)
            if not row["hold"]:
                rows.append(row)
    if not rows or release_at is None:
        return {"passed": False, "transition_completed": False,
                "reason": "No released physics frames"}
    times = np.array([r["time_s"] for r in rows])
    t = times - release_at
    x = np.array([r["state"] for r in rows])
    pwm = np.array([r["pwm"] for r in rows])
    # Air-relative speed when recorded (wind runs); inertial speed for older recordings.
    speed = np.array([r["true_airspeed_m_s"] if r.get("true_airspeed_m_s") is not None else float(np.linalg.norm(r["state"][3:6]))
                      for r in rows])
    altitude = -x[:, 2]
    tilt = np.rad2deg(x[:, 6:8])
    confirmed, evidence = confirmed_forward_samples(
        times, telemetry_path or Path(path).with_name("telemetry.jsonl"))
    forward = ((t >= 10) & confirmed & (speed >= 20) & (speed <= 30)
               & (np.max(pwm[:, 4:8], axis=1) <= idle_lift_pwm)
               & (np.max(abs(tilt), axis=1) <= 15)
               & (abs(altitude - initial_altitude) <= 15))
    longest = current = 0.
    for i in range(1, len(t)):
        current = current + t[i] - t[i-1] if forward[i] and forward[i-1] else 0.
        longest = max(longest, current)
    checks = {"free_duration": bool(t[-1] >= duration - .02),
              "confirmed_fbwa": final_mode == 5,
              "sustained_forward_without_lift": bool(longest >= 10)}
    return {"passed": all(checks.values()), "checks": checks,
            "transition_completed": all(checks.values()),
            "free_duration_s": float(t[-1]),
            "longest_forward_without_lift_s": float(longest),
            "max_true_airspeed_m_s": float(speed.max()),
            "final_true_airspeed_m_s": float(speed[-1]),
            "altitude_range_m": [float(altitude.min()), float(altitude.max())],
            "pitch_range_deg": [float(tilt[:, 1].min()), float(tilt[:, 1].max())],
            "peak_abs_pitch_deg": float(abs(tilt[:, 1]).max()),
            "altitude_loss_m": float(max(0, initial_altitude-altitude.min())),
            "hover_peak_abs_pitch_deg": float(abs(tilt[(t >= 0) & (t < 10), 1]).max())
                                       if np.any((t >= 0) & (t < 10)) else None,
            "mode_evidence": {"source": "recorded HEARTBEAT", "available": evidence,
                              "maximum_age_s": 2., "required_during_forward_interval": True},
            "final_lift_pwm_us": pwm[-1, 4:8].tolist(),
            "final_pusher_pwm_us": int(pwm[-1, 2]),
            "idle_lift_pwm_us": idle_lift_pwm,
            "acceptance": f"10 continuous seconds in heartbeat-confirmed FBWA (maximum age 2 s) at 20–30 m/s, lift PWM <= armed-idle {idle_lift_pwm}, roll/pitch <=15 degrees, altitude within 15 m; final FBWA and full requested duration"}


# ground_flight.py
def analyse_ground(path, target, duration, normal_arm, mission_accepted, disarmed, events):
    rows = [json.loads(line) for line in Path(path).open()]
    x = np.array([row["state"] for row in rows])
    t = np.array([row["time_s"] for row in rows])
    altitude = -x[:, 2]
    contact = np.array([row["ground"]["contact"] for row in rows])
    hover = (altitude > target-1) & (altitude < target+1) & (np.abs(x[:, 5]) < .5)
    # Bound settled hover by contiguous samples, not scattered passages in climb/descent.
    spans = np.split(np.flatnonzero(hover), np.flatnonzero(np.diff(np.flatnonzero(hover)) != 1)+1)
    hover_time = max((t[s[-1]]-t[s[0]] for s in spans if len(s)), default=0.)
    phases = {e["phase"]: e["time_s"] for e in events if e["event"] == "phase"}
    mission_hover_time = phases.get("LANDING", 0)-phases.get("HOVER", 0)
    checks = {"normal_arm": normal_arm, "mission_accepted": mission_accepted,
              "initial_ground_contact": bool(contact[0]), "actual_liftoff": bool(np.any(~contact & (altitude > 1))),
              "target_reached": bool(max(altitude) >= target-.5),
              "mission_hover_dwell": bool(mission_hover_time >= duration-.2),
              "settled_hover": bool(hover_time >= max(5, duration-3)),
              "landed_on_gear": bool(contact[-1] and abs(x[-1, 5]) < .1),
              "firmware_disarmed": disarmed, "attitude_envelope": bool(np.max(abs(np.rad2deg(x[:, 6:8]))) < 15),
              "pusher_off": all(row["control"]["throttle"] == 0 for row in rows)}
    return {"passed": all(checks.values()), "checks": checks, "hover_duration_s": float(hover_time),
            "mission_hover_duration_s": mission_hover_time,
            "altitude_range_m": [float(min(altitude)), float(max(altitude))],
            "max_tilt_deg": float(np.max(abs(np.rad2deg(x[:, 6:8])))),
            "final_speed_m_s": float(np.linalg.norm(x[-1, 3:6])),
            "final_ground_normal_force_n": rows[-1]["ground"]["normal_force_n"]}
