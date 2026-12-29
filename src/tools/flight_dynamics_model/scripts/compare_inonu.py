"""Run from the FDM root with python -m scripts.compare_inonu [--bin45 PATH]."""
import argparse
from dataclasses import replace
import math

import numpy as np

from spearhead.aircraft import load_aircraft_config
from spearhead.inonu import inonu_pt15
from spearhead.propulsion import hover_collective
from spearhead.pusher import estimate_pusher
from spearhead.sitl.physics import full_trim


def compare(params):
    p = replace(params, control_deflection_policy="linear", control_surface_limits_deg=(30.,)*3)
    v = p.pusher_voltage_v if p.pusher_voltage_v is not None else p.battery.voltage_v
    t22 = estimate_pusher(p.pusher_system, v, 1., 22., p.rho)["thrust_n"]
    try:
        x, c = full_trim(p, speed=22.)
    except ValueError as exc:
        if not str(exc).startswith("No full six-axis trim"):
            raise
        trim = "no trim found"
    else:
        required = estimate_pusher(p.pusher_system, v, c.throttle, float(x[3]), p.rho)["thrust_n"]
        trim = f"need {required:.2f} N, alpha {math.degrees(math.atan2(x[5], x[3])):.2f} deg, de {math.degrees(c.de):.2f} deg"
    print(f"{p.mass:g} kg, rho {p.rho}, static {p.Tmax:.2f} N, axial 22 m/s {t22:.2f} N, "
          f"hover collective {hover_collective(p):.3f}, {trim}")


def inspect_log(path):
    """Fixed windows in the team's log 45. Ground velocity is not true airspeed."""
    from pymavlink import mavutil
    log = mavutil.mavlink_connection(path)
    pwm, velocity = [], []
    try:
        while (msg := log.recv_match(type=["RCOU", "XKF1"])) is not None:
            t = msg.TimeUS * 1e-6
            if msg.get_type() == "RCOU":
                pwm.append((t, msg.C3))
            elif msg.C == 0:
                yaw = math.radians(msg.Yaw)
                velocity.append((t, msg.VN*math.cos(yaw) + msg.VE*math.sin(yaw),
                                 msg.VN, msg.VE, msg.VD, math.radians(msg.Pitch), yaw))
    finally:
        log.close()
    if not pwm or not velocity:
        raise ValueError("Missing RCOU or XKF1 core 0")
    for start in (465., 800.):
        def window(rows):
            return np.array([row for row in rows if start <= row[0] < start+6])
        rc, vel = window(pwm), window(velocity)
        for series in (rc, vel):
            if len(series) < 2 or np.diff(np.r_[start, series[:, 0], start+6]).max() > .3:
                raise ValueError("Missing samples in log 45 window")
        slope = np.polyfit(vel[:, 0]-start, vel[:, 1], 1)[0]
        # Project delta-v onto the local body X axis at each interval midpoint.
        # This avoids interpreting rotating heading as longitudinal acceleration.
        pitch, yaw = vel[:, 5], vel[:, 6]
        axis = np.column_stack((np.cos(pitch)*np.cos(yaw), np.cos(pitch)*np.sin(yaw), -np.sin(pitch)))
        dt = np.diff(vel[:, 0])
        dv = np.diff(vel[:, 2:5], axis=0)
        dv[:, 2] -= 9.80665*dt
        specific = np.sum(dv*(axis[:-1]+axis[1:])*.5) / dt.sum()
        print(f"{start:g}–{start+6:g} s, C3 {rc[:, 1].min():g}–{rc[:, 1].max():g} us, "
              f"along-heading ground velocity slope {slope:.3f} m/s², "
              f"mean pitch {math.degrees(pitch.mean()):.2f} deg, net body X specific force {specific:.3f} m/s²")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bin45")
    args = parser.parse_args()
    print("PR 35 baseline")
    compare(load_aircraft_config("pt15"))
    for endpoint in (1495, 1940):
        for delta in (False, True):
            print(f"190 KV, endpoint {endpoint} us, local tail correction {delta}")
            for mass in (22., 25.):
                compare(inonu_pt15(servo3_max_us=endpoint, mass_kg=mass, tail_delta=delta))
    if args.bin45:
        inspect_log(args.bin45)
