"""Offline RCOU/ESC replay. Run python -m scripts.replay_inonu --log54 FILE [--log45 FILE]."""
import argparse
import csv
from pathlib import Path

from functools import lru_cache

import numpy as np

from spearhead.inonu import MOTOR_ORDER, RAW_RPM_SCALE, inonu_pt15, predict_raw_rpm, replay_frame
from spearhead.propulsion import lift_propulsion, pusher_performance
from spearhead.controls import Control


def load(path, endpoint):
    from pymavlink import mavutil
    reader = mavutil.mavlink_connection(str(path))
    pwm, channels, params = [], [[] for _ in range(4)], {}
    try:
        while (m := reader.recv_match(type=["PARM", "RCOU", "ESC"])) is not None:
            if m.get_type() == "PARM":
                params[m.Name] = m.Value
            elif m.get_type() == "RCOU":
                pwm.append([m.TimeUS/1e6, m.C3, m.C5, m.C6, m.C7, m.C8])
            elif 4 <= m.Instance <= 7:
                channels[m.Instance-4].append([m.TimeUS/1e6, m.Volt, m.RawRPM])
    finally:
        reader.close()
    expected = {"SERVO3_MIN": 1050, "SERVO3_MAX": endpoint, "SERVO3_FUNCTION": 70,
                "Q_M_PWM_MIN": 1000, "Q_M_PWM_MAX": 2000,
                **{f"SERVO{i}_FUNCTION": 28+i for i in range(5, 9)}}
    if any(params.get(k) != v for k, v in expected.items()):
        raise ValueError("Check the recorded output mapping and endpoints")
    return np.array(pwm), [np.array(ch) for ch in channels]


def interpolate(t, series, gap):
    """Interpolate bracketed samples only. Refuse missing spans and clock resets."""
    if len(series) < 2 or np.any(np.diff(series[:, 0]) <= 0):
        raise ValueError("Missing or non-monotone telemetry")
    j = np.searchsorted(series[:, 0], t)
    if np.any(j == 0) or np.any(j == len(series)) or np.any(series[j, 0]-series[j-1, 0] > gap):
        raise ValueError("Unbracketed or missing telemetry")
    return np.column_stack([np.interp(t, series[:, 0], col) for col in series[:, 1:].T])


def replay(data, endpoint, start, end, output=None):
    pwm, channels = data
    base = inonu_pt15(servo3_max_us=endpoint, mass_kg=25)
    t = np.arange(start, end, .01)
    commands = interpolate(t, pwm, .15)
    volts = np.column_stack([interpolate(t, ch[:, :2], 1.6)[:, 0] for ch in channels])
    @lru_cache(maxsize=1024)
    def pusher_sweep(command):
        # Airspeed is not independently known. These are sensitivity points, not TAS estimates.
        control = Control(0., 0., 0., command)
        return [pusher_performance(control, base, speed)["thrust_n"] for speed in (0., 10., 20., 25.)]

    result = []
    for cmd, v in zip(commands, volts):
        params, ctrl = replay_frame(base, cmd[0], cmd[1:], v)
        force, moment, samples = lift_propulsion(ctrl, params)
        result.append([-force[2], *moment, *(s["rpm"] for s in samples),
                       *pusher_sweep(ctrl.throttle)])
    result = np.array(result)
    if output is not None:
        with output.open("x", newline="") as fp:
            writer = csv.writer(fp)
            writer.writerow(["time_s", "c3_us", "lift_n", "mx_nm", "my_nm", "mz_nm",
                             "rpm_fr", "rpm_rr", "rpm_rl", "rpm_fl", "pusher_n_at_0mps", "pusher_n_at_10mps",
                             "pusher_n_at_20mps", "pusher_n_at_25mps"])
            writer.writerows(np.column_stack((t, commands[:, 0], result)))
    errors = []
    for j, motor in enumerate(MOTOR_ORDER):
        ch = channels[motor-1]
        z = ch[(ch[:, 0] >= start+.8) & (ch[:, 0] <= t[-1])]
        # Running regime only. No spin-up or spin-down identification.
        z = z[(z[:, 2] > 0) & (np.interp(z[:, 0], t, commands[:, motor]) > 1200)]
        rpm = result[:, 4+j]
        predictions = []
        for tau in (0., .025, .05, .075, .1, .15, .3):
            y = rpm[0]*RAW_RPM_SCALE
            series = []
            for value in rpm:
                y = predict_raw_rpm(value, y, .01, tau=tau)
                series.append(y)
            predictions.append(np.interp(z[:, 0], t, series))
        errors.append(np.array(predictions).T - z[:, 2, None])
    err = np.vstack(errors)
    if not len(err):
        raise ValueError("No matching RawRPM samples")
    print(start, end, len(err), "RMSE, scaled static and 25/50/75/100/150/300 ms",
          np.sqrt(np.mean(err**2, axis=0)).round(2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--log54", type=Path, required=True)
    parser.add_argument("--log45", type=Path)
    parser.add_argument("--csv", type=Path, help="New file for log 54 lift loads")
    args = parser.parse_args()
    log = load(args.log54, 1940)
    replay(log, 1940, 226, 470, args.csv)
    if args.log45:
        log = load(args.log45, 1495)
        replay(log, 1495, 449, 482)
        replay(log, 1495, 797, 858)
