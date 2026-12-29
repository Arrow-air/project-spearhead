"""Closed-loop reproduction of a recorded PT1.5 transition with ArduPlane SITL (opt-in diagnostic).

Runs the pinned firmware with the controller and estimator parameters recorded in flight against the
shared FDM with the ``inonu_pt15`` research profile: hover, a full-throttle FBWA transition (or AUTO to a
loiter), then back to QHOVER. A failed transition is left to the firmware. It reports what happened and has no pass/fail result: the recorded wind, mass, CG and
inertia are unknown, so agreement with a flight cannot be an acceptance check. Nothing in the
Flight Deck, the existing runners or their presets reads this module.

    python -m spearhead.sitl.field_test --binary .sitl/arduplane-X --output DIR [--config FILE]
"""

import argparse
from dataclasses import replace
import json
import math
from pathlib import Path
import socket
import subprocess
import threading
import time

import numpy as np
import yaml

from ..aircraft import aircraft_summary
from ..inonu import inonu_pt15
from ..propulsion import hover_trim_control
from ..wind import WindField
from . import FIRMWARE_TAG, PARAMETER_FILE, SITL_HOME, sitl_home_argument
from .actuators import ActuatorMap, Channel
from .backend import CONFIG_ROOT, Session, fdm_commit, serve, sha256, verify_firmware
from .physics import Physics

OPTIONAL = {"mission", "aileron_reversed", "roll_stick"}
FIELDS = {"firmware", "parameters", "parameter_overrides", "servo3_max_us", "mass_kg", "cg_body_xyz_m",
          "tail_delta", "lift_voltage_v", "altitude_m", "travel_deg", "wind"}
# The firmware wants its gyro at 1.8 times the recorded 300 Hz loop rate or faster.
RATE_HZ = 600
QSTABILIZE, QHOVER, FBWA, AUTO = 17, 18, 5, 10
HOVER_S, RAMP_S = 10., 1.


class TerminalVoltage:
    """Constant pack telemetry equal to the voltage the FDM uses for lift thrust, so that the
    firmware's recorded voltage compensation sees a consistent supply. No sag or capacity model."""

    consumed_ah = 0.

    def __init__(self, voltage):
        self.voltage = voltage

    def pack_current(self, control, params, *lift_loads):
        return 0.

    def consume(self, current, dt):
        pass

    def reading(self, current):
        return {"voltage": self.voltage, "current": 0.}


def load_field_setup(path=None):
    """Validate the field-test file; returns (params, mapping, wind, config, recorded parameters)."""
    path = Path(path or CONFIG_ROOT/"field_test_log54.yaml").resolve()
    config = yaml.safe_load(path.read_text())
    if not isinstance(config, dict) or set(config)-OPTIONAL != FIELDS or config["firmware"] != FIRMWARE_TAG:
        raise ValueError("Invalid field-test configuration")
    cg = np.asarray(config["cg_body_xyz_m"], dtype=float)
    voltage, altitude = float(config["lift_voltage_v"]), float(config["altitude_m"])
    if cg.shape != (3,) or not np.isfinite(cg).all() or not 36 <= voltage <= 50.4 or not 40 <= altitude <= 100:
        raise ValueError("Field test needs a finite CG, 36-50.4 V and a start at 40-100 m")
    mission = config.get("mission")
    if mission is not None and (set(mission) != {"forward_m", "right_m", "radius_m", "altitude_m"}
                                or not all(math.isfinite(v) for v in mission.values())
                                or abs(mission["radius_m"]) < 1 or not 20 <= mission["altitude_m"] <= 100):
        raise ValueError("A mission needs a finite loiter centre and radius and an altitude of 20-100 m")
    stick = config.get("roll_stick")
    if stick is not None and (set(stick) != {"start_s", "end_s", "pwm_us"} or not 0 <= stick["start_s"] < stick["end_s"]
                              or not 1000 <= stick["pwm_us"] <= 2000):
        raise ValueError("A roll stick input needs start_s < end_s after forward entry and 1000-2000 us")
    travel = config["travel_deg"]
    params = inonu_pt15(servo3_max_us=config["servo3_max_us"], mass_kg=float(config["mass_kg"]),
                        tail_delta=bool(config["tail_delta"]))
    params = replace(params, cg_body_xyz=cg, lift_voltages_v=(voltage,)*4, control_deflection_policy="linear",
                     control_surface_limits_deg=tuple(float(travel[k]) for k in ("elevator", "aileron", "rudder")))
    # Virtual conventional surfaces on 1, 2, 4; FDM motor order FR, RR, RL, FL on outputs 5, 8, 6, 7.
    mapping = ActuatorMap(Channel(1, reverse=bool(config.get("aileron_reversed", False)), travel_deg=travel["aileron"]),
                          Channel(2, reverse=True, travel_deg=travel["elevator"]),
                          Channel(3, minimum=1050, maximum=config["servo3_max_us"]),
                          Channel(4, travel_deg=travel["rudder"]),
                          tuple(Channel(n) for n in (5, 8, 6, 7)))
    recorded = json.loads((path.parent/config["parameters"]).read_text())["parameters"]
    return params, mapping, WindField.from_config(config["wind"]), config, recorded


def firmware_parameters(config, recorded):
    """Recorded controller settings plus the outputs, inputs and sensors the simulation replaces."""
    values = {**recorded,
              "Q_ENABLE": 1, "Q_M_PWM_MIN": 1000, "Q_M_PWM_MAX": 2000, "Q_M_HOVER_LEARN": 0,
              "SERVO3_FUNCTION": 70, "SERVO3_MIN": 1050, "SERVO3_MAX": config["servo3_max_us"], "SERVO3_TRIM": 1050,
              **{f"SERVO{n}_FUNCTION": 28+n for n in range(5, 9)},
              "ARMING_SKIPCHK": 0, "AHRS_EKF_TYPE": 3, "EK3_ENABLE": 1, "SIM_RATE_HZ": RATE_HZ,
              # No airspeed sensor, as flown: the firmware uses its synthetic estimates.
              "ARSPD_TYPE": 0, "ARSPD_USE": 0, "FLTMODE_CH": 0,
              "BATT_MONITOR": 4, "RC1_DZ": 30, "RC2_DZ": 30, "RC3_DZ": 30, "RC4_DZ": 30}
    return {**values, **config["parameter_overrides"]}


class LoiterMission:
    """Upload of a VTOL transition followed by one loiter, placed relative to the start and its heading (north)."""

    def __init__(self, mission):
        self.accepted = False
        self.requested = -10.
        north, east = mission["forward_m"], mission["right_m"]
        latitude = SITL_HOME[0]+math.degrees(north/6378137.)
        longitude = SITL_HOME[1]+math.degrees(east/(6378137.*math.cos(math.radians(SITL_HOME[0]))))
        # (command, param 1, param 3, latitude, longitude, altitude)
        self.items = [(16, 0., 0., *SITL_HOME[:2], 0.), (3000, 4., 0., 0., 0., 0.),
                      (18, 5., mission["radius_m"], latitude, longitude, mission["altitude_m"])]

    def update(self, link, message, now):
        if self.accepted:
            return
        target = link.target_system, link.target_component
        if now-self.requested > 5:
            link.mav.mission_count_send(*target, len(self.items))
            self.requested = now
        kind = None if message is None else message.get_type()
        if kind in ("MISSION_REQUEST", "MISSION_REQUEST_INT"):
            command, p1, p3, latitude, longitude, altitude = self.items[message.seq]
            link.mav.mission_item_int_send(*target, message.seq, 6, command, 0, 1, p1, 0, p3, 0,
                                           round(latitude*1e7), round(longitude*1e7), altitude)
        elif kind == "MISSION_ACK":
            if message.type != 0:
                raise RuntimeError("Firmware rejected the mission")
            self.accepted = True


def pilot(elapsed, forward_s, throttle_us=2000, forward_mode=FBWA):
    """(mode, RC3) a given time after release: hover, forward flight for ``forward_s``, then QHOVER."""
    if elapsed < 3:
        return QSTABILIZE, None
    if elapsed < HOVER_S or elapsed >= HOVER_S+forward_s:
        return QHOVER, 1500
    return forward_mode, round(1000+(throttle_us-1000)*min(1., (elapsed-HOVER_S)/RAMP_S))


def run(binary, output, *, config=None, params=None, forward_s=16., return_s=20., port=19702, mavlink_port=16460,
        instance=0, wall_timeout=600., speedup=1):
    """Fly the profile once. ``params`` replaces the FDM model for a before/after comparison."""
    from pymavlink import mavutil
    model, mapping, wind, settings, recorded = load_field_setup(config)
    params = params or model
    state = np.zeros(12)
    state[2] = -settings["altitude_m"]
    trim = hover_trim_control(params)
    physics = Physics(params, state, battery=TerminalVoltage(settings["lift_voltage_v"]), wind=wind)
    physics.rate_hz = RATE_HZ
    output = Path(output).resolve()
    output.mkdir(parents=True, exist_ok=False)
    values = firmware_parameters(settings, recorded)
    overlay = output/"field.parm"
    overlay.write_text((CONFIG_ROOT/PARAMETER_FILE).read_text()+"\n"+"".join(f"{k} {v}\n" for k, v in values.items()))
    manifest = {"test_kind": "field_test", "diagnostic_only": True, "config": settings, "firmware": verify_firmware(binary),
                "aircraft": aircraft_summary(params), "parameter_sha256": sha256(overlay), "fdm_commit": fdm_commit(),
                "forward_s": forward_s, "hover_trim": list(trim.lift_motor_throttles),
                "limitations": ["mass, CG, inertia and wind are assumptions", "steady uniform wind, no turbulence",
                                "static lift map: no axial or edgewise inflow, wake interaction or rotor lag"]}
    (output/"manifest.json").write_text(json.dumps(manifest, indent=2, default=str)+"\n")
    session, stop, errors, events = Session(physics, mapping), threading.Event(), [], []
    report = {"test_kind": "field_test", "diagnostic_only": True, "completed": False}

    def event(name, **data):
        events.append({"time_s": physics.time, "event": name, **data})

    process = link = released = armed = None
    mission = LoiterMission(settings["mission"]) if settings.get("mission") else None
    forward_mode, forward_seen = FBWA if mission is None else AUTO, False
    with socket.socket(socket.AF_INET, socket.SOCK_DGRAM) as sock:
        sock.bind(("127.0.0.1", port))

        def backend():
            try:
                serve(sock, session, output/"truth.jsonl", stop, timeout_s=20)
            except Exception as exc:
                errors.append(repr(exc))
        worker = threading.Thread(target=backend, daemon=True)
        worker.start()
        try:
            with (output/"sitl.log").open("x") as log:
                process = subprocess.Popen(
                    [str(Path(binary).resolve()), "--model", "JSON:127.0.0.1", "--home", sitl_home_argument(),
                     "--rate", str(RATE_HZ), "--speedup", str(speedup), "--instance", str(instance),
                     "--sim-port-out", str(port), "--base-port", str(mavlink_port),
                     "--rc-in-port", str(mavlink_port+500), "--defaults", str(overlay), "--wipe"],
                    cwd=output, stdout=log, stderr=subprocess.STDOUT)
                deadline, last = time.monotonic()+wall_timeout, dict.fromkeys(("rc", "mode", "arm", "beat"), -10.)
                mode, home = None, False
                while time.monotonic() < deadline:
                    if errors or not worker.is_alive() or process.poll() is not None:
                        raise RuntimeError(f"Simulation stopped: {errors}")
                    if link is None:
                        try:
                            link = mavutil.mavlink_connection(f"tcp:127.0.0.1:{mavlink_port}", source_system=255, retries=1)
                        except OSError:
                            stop.wait(.1)
                            continue
                    message, now = link.recv_match(blocking=True, timeout=.02), physics.time
                    kind = None if message is None else message.get_type()
                    if kind == "HEARTBEAT":
                        link.target_system, link.target_component = message.get_srcSystem(), message.get_srcComponent()
                        link.mav.heartbeat_send(6, 8, 0, 0, 4)
                        if message.custom_mode != mode:
                            mode = message.custom_mode
                            event("mode", mode=mode)
                            forward_seen = forward_seen or mode == forward_mode
                        if message.base_mode & 128 and armed is None:
                            armed = now
                            event("armed")
                    elif kind == "STATUSTEXT":
                        event("firmware_message", text=message.text)
                    if mode is None:
                        continue
                    elapsed = -1. if released is None else now-released
                    if elapsed >= HOVER_S+forward_s+return_s:
                        break
                    wanted, throttle = pilot(elapsed, forward_s, forward_mode=forward_mode)
                    if wanted == forward_mode and forward_seen:
                        wanted = mode   # a mode change by the firmware (failed transition) stands
                    if mission is not None and now > 24:
                        mission.update(link, message, now)
                    if now > 22 and not home:
                        link.mav.command_int_send(link.target_system, link.target_component, 0, 179, 0, 0, 0, 0, 0, 0,
                                                  round(SITL_HOME[0]*1e7), round(SITL_HOME[1]*1e7), SITL_HOME[2])
                        home = True
                    if mode != wanted and now-last["mode"] >= .3:
                        link.mav.set_mode_send(link.target_system, 1, wanted)
                        last["mode"] = now
                    if now >= 25 and armed is None and now-last["arm"] >= 3 and (mission is None or mission.accepted):
                        if now > 90:
                            raise RuntimeError("Normal arming did not succeed")
                        link.mav.command_long_send(link.target_system, link.target_component, 400, 0, 1, 0, 0, 0, 0, 0, 0)
                        last["arm"] = now
                    if throttle is None:
                        # Manual Q throttle near hover until release; the vehicle is held until lift matches weight.
                        throttle = 1000 if armed is None else hold_throttle(session, mapping, params, last)
                    stick = settings.get("roll_stick")
                    roll = stick["pwm_us"] if stick and stick["start_s"] <= elapsed-HOVER_S < stick["end_s"] else 1500
                    if now-last["rc"] >= .05:
                        link.mav.rc_channels_override_send(link.target_system, link.target_component,
                                                           roll, 1500, throttle, 1500, 1500, 1500, 1500, 1500)
                        last["rc"] = now
                    if armed is not None and released is None and now-armed > 4 and last.get("lift", 0) and \
                            abs(last["lift"]-1) < .03:
                        session.release()
                        released = now
                        event("release", pwm=list(session.last_frame.pwm[:8]))
                else:
                    raise TimeoutError("Wall-clock deadline exceeded")
            report["completed"] = True
        except Exception as exc:
            report["error"] = repr(exc)
        finally:
            stop.set()
            if process is not None and process.poll() is None:
                process.terminate()
                try:
                    process.wait(timeout=5)
                except subprocess.TimeoutExpired:
                    process.kill()
                    process.wait()
            worker.join(timeout=3)
            if link is not None:
                link.close()
    report.update(released_at_s=released, events=events, backend_errors=errors)
    if released is not None:
        report["metrics"] = analyse(output/"truth.jsonl", released, forward_s, params)
    (output/"report.json").write_text(json.dumps(report, indent=2)+"\n")
    return report


def hold_throttle(session, mapping, params, memory):
    """Throttle stick that makes the held aircraft's lift equal its weight (integral search)."""
    from ..propulsion import lift_propulsion
    force, _, _ = lift_propulsion(mapping.control(session.last_frame.pwm), params)
    memory["lift"] = -force[2]/(params.mass*params.g)
    memory["stick"] = float(np.clip(memory.get("stick", 1300.)+.8*(1-memory["lift"]), 1000, 1900))
    return round(memory["stick"])


def analyse(path, released, forward_s, params):
    """Truth-based numbers for the comparison table; the same quantities are taken from the flight log."""
    t, x, pwm = [], [], []
    with Path(path).open() as stream:
        for line in stream:
            row = json.loads(line)
            if not row["hold"]:
                t.append(row["time_s"]-released)
                x.append(row["state"])
                pwm.append(row["pwm"][:8])
    t, x, pwm = np.array(t), np.array(x), np.array(pwm, dtype=float)
    lift, speed = pwm[:, 4:8], np.linalg.norm(x[:, 3:6], axis=1)
    height, tilt = -x[:, 2], np.degrees(x[:, 6:8])
    result = {}
    for name, a, b in (("hover", 5., HOVER_S), ("forward", HOVER_S, HOVER_S+forward_s), ("return", HOVER_S+forward_s, math.inf)):
        k = (t >= a) & (t < b)
        if k.sum() < 2:
            continue
        rise = np.flatnonzero(k & (speed > 5)), np.flatnonzero(k & (speed > 17))
        result[name] = {"lift_pwm_mean_c5_to_c8": lift[k].mean(0).round(0).tolist(), "lift_pwm_max": float(lift[k].max()),
                        "saturated_fraction": float((lift[k] >= 1949).mean()),
                        "speed_max_m_s": float(speed[k].max()), "speed_end_m_s": float(speed[k][-1]),
                        "height_loss_m": float(height[k][0]-height[k].min()), "height_gain_m": float(height[k].max()-height[k][0]),
                        "pitch_range_deg": tilt[k, 1][[tilt[k, 1].argmin(), tilt[k, 1].argmax()]].tolist(),
                        "roll_max_deg": float(np.abs(tilt[k, 0]).max()),
                        "acceleration_5_to_17_m_s2": float(12/(t[rise[1][0]]-t[rise[0][0]]))
                        if name == "forward" and len(rise[0]) and len(rise[1]) and rise[1][0] > rise[0][0] else None}
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--binary", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--config")
    parser.add_argument("--forward-s", type=float, default=16.)
    args = parser.parse_args()
    report = run(args.binary, args.output, config=args.config, forward_s=args.forward_s)
    print(json.dumps(report, indent=2))
    raise SystemExit(0 if report["completed"] else 1)


if __name__ == "__main__":
    main()
