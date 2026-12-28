"""Replay a PT1.5 field log through the shared FDM: loads, accelerations and short open-loop horizons.

    python -m scripts.validate_inonu --log FILE --window hover:300:322 --window forward:815:857 [--json OUT]

Needs pymavlink. For every window it reports, per model, the residual against the IMU, the disagreement
between the IMU and the differentiated EKF velocity, and the RMS error of open-loop predictions that
restart from the measured state. Nothing is fitted. The recorded wind is unknown: ``--wind N,E`` runs one
scenario. No position, coordinate or file path is written to the output.
"""
import argparse
from dataclasses import replace
import json
from pathlib import Path

import numpy as np

from spearhead.aircraft import load_aircraft_config
from spearhead.field_log import SurfaceCalibration, read_dataflash, reconstruct
from spearhead.field_replay import coverage_summary, load_residuals, open_loop
from spearhead.inonu import inonu_pt15
from spearhead.rotations import euler_body_to_ned

HORIZONS = (.1, .25, .5, 1., 2.)


def models(endpoint):
    """The same recorded inputs drive every model; only the physical description differs."""
    linear = {"control_deflection_policy": "linear", "control_surface_limits_deg": (30.,)*3}
    before = load_aircraft_config("pt15")
    low, high = before.pusher_system.esc["pwm_range_us"]
    updated = replace(inonu_pt15(servo3_max_us=endpoint, mass_kg=24, tail_delta=True), **linear)
    return {
        # The profile before the campaign: 22 kg, 380 KV pusher, hot-day density, October tail.
        "before": replace(before, aircraft_id="pt15_inonu", pusher_system=replace(
            before.pusher_system, output_limit=(endpoint-low)/(high-low)), **linear),
        "190 KV, October tail, 22 kg": replace(inonu_pt15(servo3_max_us=endpoint, mass_kg=22), **linear),
        "updated, 24 kg": updated,
        "updated, 24 kg, CG x -0.10 m": replace(updated, cg_body_xyz=np.array([-.10, 0., .065])),
    }


def rms(values):
    return np.sqrt(np.mean(np.square(values), axis=0)).round(4).tolist()


def evaluate(params, flight, parameters, *, wind=(0., 0., 0.), every_s=.5, horizons=HORIZONS):
    calibration = SurfaceCalibration()
    r = load_residuals(params, flight, calibration=calibration, parameters=parameters, wind_ned=wind)
    force, angular = r.specific_force_model-r.specific_force_imu, r.angular_acceleration_model-r.angular_acceleration_measured
    result = {"specific_force_mean": force.mean(0).round(4).tolist(), "specific_force_rms": rms(force),
              "angular_acceleration_mean": angular.mean(0).round(4).tolist(), "angular_acceleration_rms": rms(angular),
              "imu_minus_velocity_derived_rms": rms(r.specific_force_imu-r.specific_force_velocity), "tail_increment_coverage": coverage_summary(r.tail_coverage), "open_loop": {}}
    dt = float(np.median(np.diff(flight.t)))
    for horizon in horizons:
        errors = []
        starts = np.flatnonzero(flight.t+horizon <= flight.t[-1]+1e-9)[::max(1, int(round(every_s/dt)))]
        for start in starts:
            _, model, measured = open_loop(params, flight, start, horizon, calibration=calibration,
                                           parameters=parameters, wind_ned=wind, step=.02)
            velocity = euler_body_to_ned(*model[6:9]) @ model[3:6] - euler_body_to_ned(*measured[6:9]) @ measured[3:6]
            attitude = np.degrees(np.angle(np.exp(1j*(model[6:9]-measured[6:9]))))   # wrapped to +/-180 deg
            errors.append(np.r_[attitude, np.degrees(model[9:12]-measured[9:12]), velocity, measured[2]-model[2]])
        if errors:
            values = rms(errors)
            result["open_loop"][str(horizon)] = {"restarts": len(errors), "attitude_deg": values[:3],
                                                 "rate_deg_s": values[3:6], "velocity_ned_m_s": values[6:9],
                                                 "height_m": values[9]}
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--log", type=Path, required=True)
    parser.add_argument("--window", action="append", required=True, help="name:start:end in seconds of log time")
    parser.add_argument("--wind", default="0,0", help="steady scenario wind velocity north,east (m/s)")
    parser.add_argument("--cutoff-hz", type=float, default=3.)
    parser.add_argument("--json", type=Path)
    args = parser.parse_args()
    log = read_dataflash(args.log)
    endpoint = log.parameters["SERVO3_MAX"]
    wind = (*(float(v) for v in args.wind.split(",")), 0.)
    output = {}
    for text in args.window:
        name, start, end = text.rsplit(":", 2)
        flight = reconstruct(log, float(start), float(end), cutoff_hz=args.cutoff_hz)
        output[name] = {label: evaluate(params, flight, log.parameters, wind=wind)
                        for label, params in models(endpoint).items()}
        for label, r in output[name].items():
            print(f"{name:14s} {label:30s} specific force RMS {r['specific_force_rms']} m/s², "
                  f"angular acceleration RMS {r['angular_acceleration_rms']} rad/s²")
    if args.json:
        args.json.write_text(json.dumps(output, indent=1)+"\n")


if __name__ == "__main__":
    main()
