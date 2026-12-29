"""Build the PT1.5 lift curve: MAD V8013 150KV + AMPX 80A + FLUXER PRO 26x7.8.

The manufacturer sheet (`data/propulsion/mad_v8013_150_fluxer26_source.json`)
gives one 48 V throttle sweep at sea level and 25 C. The FDM lift lookup takes
battery voltage and throttle. This script fits the equations of
`spearhead/lift_motor.py` to the sheet; `lift_motor` then solves them at any air
density. It also writes the curve at 1.021 kg/m^3 that the November profile reads:

    Propeller (static):  T = Ct(RPM) rho n^2 D^4,  Q = Cq(RPM) rho n^2 D^5
                         Ct, Cq linear in RPM, fitted to the sheet and held
                         constant outside the measured RPM range.
    Motor and ESC:       throttle * V = RPM/Kv + R_eq (I0 + Q/Kt)
                         I_battery = (throttle * V) (I0 + Q/Kt) / (eta_ESC V)
                         R_eq and I0 fitted to the sheet thrust and current
                         through this closed-loop model,
                         eta_ESC = 0.97 as for the pusher estimates.

Rows below the sheet's first throttle (30 %) come from the same model and are
marked `model_below_sheet`. All rows are static: no inflow, ground effect,
thermal or battery-sag model.

Writes `data/propulsion/mad_v8013_150_fluxer26_rho1021.csv` and
`data/propulsion/mad_v8013_150_fluxer26_fit.json` (or --output-dir).
"""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares

from spearhead.lift_motor import THROTTLES, VOLTAGES, operating_point, write_curve

FDM_ROOT = Path(__file__).resolve().parents[1]
PROPULSION = FDM_ROOT / "data/propulsion"
SOURCE = PROPULSION / "mad_v8013_150_fluxer26_source.json"
GRAVITY = 9.80665
ESC_EFFICIENCY = .97
TARGET_DENSITY = 1.021


def load_sheet(path=SOURCE):
    data = json.loads(Path(path).read_text())
    table = np.asarray(data["samples"], dtype=float)
    columns = {name: table[:, i] for i, name in enumerate(data["columns"])}
    return data, columns


def fit(data, sheet):
    spec, prop = data["specifications"], data["propeller_specifications"]
    kv = float(spec["kv_rpm_per_v"])
    kt = 60/(2*np.pi*kv)
    diameter = prop["diameter_in"]*.0254
    rho = float(data["test_density_kg_m3"])
    rpm, torque = sheet["rpm"], sheet["torque_nm"]
    n = rpm/60
    ct = sheet["thrust_gf"]*GRAVITY/1000/(rho*n**2*diameter**4)
    cq = torque/(rho*n**2*diameter**5)
    ct_line, cq_line = np.polyfit(rpm, ct, 1), np.polyfit(rpm, cq, 1)
    throttle, voltage, current = sheet["throttle"], sheet["voltage_v"], sheet["current_a"]

    def residual(p):
        resistance, idle = p
        winding = idle+torque/kt
        motor_voltage = rpm/kv+resistance*winding
        return np.r_[(motor_voltage-throttle*voltage)/voltage,
                     (motor_voltage*winding/(ESC_EFFICIENCY*voltage)-current)/current]

    # Start from the open-loop fit (measured torque and RPM), then refine R_eq and I0
    # on the closed-loop thrust and current the curve actually reproduces.
    start = least_squares(residual, [.1, 2.], bounds=([0, 0], [1, 10])).x
    model = dict(kv=kv, kt=kt, diameter_m=diameter, ct_line=[float(x) for x in ct_line],
                 cq_line=[float(x) for x in cq_line], rpm_range=[float(rpm.min()), float(rpm.max())],
                 test_density=rho, esc_efficiency=ESC_EFFICIENCY)

    def closed_loop(p):
        trial = dict(model, resistance=p[0], idle=p[1])
        errors = []
        for i, command in enumerate(throttle):
            point = operating_point(trial, voltage[i], command, rho)
            errors += [point["thrust_n"]/(sheet["thrust_gf"][i]*GRAVITY/1000)-1, point["current_a"]/current[i]-1]
        return np.asarray(errors)

    resistance, idle = (float(x) for x in least_squares(closed_loop, start, bounds=([0, 0], [1, 10])).x)
    return dict(model, resistance=resistance, idle=idle)


def validation(model, sheet):
    rows = []
    for i, throttle in enumerate(sheet["throttle"]):
        point = operating_point(model, sheet["voltage_v"][i], throttle, model["test_density"])
        rows.append(dict(throttle=float(throttle),
                         thrust_error=point["thrust_n"]/(sheet["thrust_gf"][i]*GRAVITY/1000)-1,
                         current_error=point["current_a"]/sheet["current_a"][i]-1,
                         rpm_error=point["rpm"]/sheet["rpm"][i]-1,
                         torque_error=point["torque_nm"]/sheet["torque_nm"][i]-1))
    summary = {key: float(np.max(np.abs([row[key] for row in rows])))
               for key in ("thrust_error", "current_error", "rpm_error", "torque_error")}
    return rows, summary


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--output-dir", type=Path, default=PROPULSION)
    args = parser.parse_args()
    data, sheet = load_sheet()
    model = fit(data, sheet)
    rows, summary = validation(model, sheet)
    curve_path = args.output_dir/"mad_v8013_150_fluxer26_rho1021.csv"
    write_curve(curve_path, model, TARGET_DENSITY, float(sheet["throttle"].min()))
    source_hash = hashlib.sha256(SOURCE.read_bytes()).hexdigest()
    record = {
        "source": SOURCE.name, "source_sha256": source_hash,
        "curve": curve_path.name, "curve_sha256": hashlib.sha256(curve_path.read_bytes()).hexdigest(),
        "target_density_kg_m3": TARGET_DENSITY, "test_density_kg_m3": model["test_density"],
        "voltages_v": list(VOLTAGES), "throttles": list(THROTTLES),
        "equations": __doc__.split("\n\n")[1].strip(),
        "kv_rpm_per_v": model["kv"], "diameter_m": model["diameter_m"], "esc_efficiency_assumed": ESC_EFFICIENCY,
        "equivalent_resistance_ohm": model["resistance"], "no_load_current_a": model["idle"],
        "ct_vs_rpm_polyfit": model["ct_line"], "cq_vs_rpm_polyfit": model["cq_line"],
        "coefficient_rpm_range": model["rpm_range"],
        "max_abs_error_vs_sheet": summary, "validation_rows": rows,
        "limitations": [
            "One manufacturer sweep at 48 V; other voltages come from the motor model.",
            "Static thrust only: no inflow, ground effect, rotor-speed dynamics or thermal limits.",
            "Rows below 30 % throttle are model extrapolation (basis model_below_sheet).",
            "Sheet is for the V8013 IPE edition; installed PRO edition to be confirmed.",
            "No installed bench test yet; the curve is a provisional surrogate.",
        ],
    }
    fit_path = args.output_dir/"mad_v8013_150_fluxer26_fit.json"
    fit_path.write_text(json.dumps(record, indent=2)+"\n")
    print(json.dumps({key: record[key] for key in ("equivalent_resistance_ohm", "no_load_current_a",
                                                    "max_abs_error_vs_sheet")}, indent=2))


if __name__ == "__main__":
    main()
