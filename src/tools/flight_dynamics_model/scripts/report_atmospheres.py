"""Atmosphere, propulsion, trim and aerodynamic tables of the default PT1.5 over the supported air.

    python scripts/report_atmospheres.py [--output report.md] [--json report.json]

Static engineering values from the shared FDM; no firmware. Closed-loop results need SITL. A row that
cannot hover or trim says why. Nothing here is flight validation.
"""

import argparse
from dataclasses import replace
import json
import math
from pathlib import Path

import numpy as np

from spearhead.aero import aero_model
from spearhead.aircraft import DEFAULT_AIRCRAFT, load_aircraft_config
from spearhead.atmosphere import PRESETS, Atmosphere, equivalent_airspeed
from spearhead.controls import Control
from spearhead.params import with_atmosphere
from spearhead.propulsion import hover_trim_control, lift_curve, lift_propulsion, pusher_performance
from spearhead.sitl import ardupilot_isa_density
from spearhead.sitl.physics import full_trim

SPIN_MAX = .95          # Q_M_SPIN_MAX: the firmware never commands more
EXTRA = {"0 m, −20 °C": (0., -20.), "600 m, 28 °C": (600., 28.), "3000 m, 45 °C": (3000., 45.)}
HEIGHT_M = 100.


def airfields():
    return {**{p.label: Atmosphere(p.elevation_m, p.temperature_c) for p in PRESETS.values()},
            **{label: Atmosphere(*values) for label, values in EXTRA.items()}}


def aircraft(air):
    return replace(with_atmosphere(load_aircraft_config(DEFAULT_AIRCRAFT), air), control_deflection_policy="linear",
                   control_surface_limits_deg=(30., 30., 30.))


def atmosphere_row(air):
    values = air.at(0.).as_dict()
    actual, assumed = air.at(0.).density, ardupilot_isa_density(air.elevation_m)
    # Barometric height at 80 m AGL: the real pressure profile read with the standard atmosphere.
    from spearhead.atmosphere import pressure_altitude_m
    baro = pressure_altitude_m(air.at(80.).pressure_pa)-pressure_altitude_m(air.at(0.).pressure_pa)
    return {**values, "firmware_density_kg_m3": assumed, "firmware_tas_error_pct": 100*(math.sqrt(actual/assumed)-1),
            "baro_height_at_80_m": baro}


def hover_row(params):
    control = hover_trim_control(params)
    _, _, samples = lift_propulsion(control, params)
    curve, voltage = lift_curve(params), params.battery.voltage_v
    maximum = curve.lookup(voltage, SPIN_MAX)
    weight = params.mass*params.g
    mean = {key: float(np.mean([s[key] for s in samples])) for key in ("thrust_n", "current_a", "rpm", "torque_nm")}
    return {"throttle_pct": [100*u for u in control.lift_motor_throttles], **{f"mean_{k}": v for k, v in mean.items()},
            "max_thrust_n": maximum["thrust_n"], "max_current_a": maximum["current_a"],
            "thrust_to_weight": 4*maximum["thrust_n"]/weight,
            "busiest_rotor_pct": 100*max(s["thrust_n"] for s in samples)/maximum["thrust_n"],
            "above_sustainable_current": max(s["current_a"] for s in samples) > params.lift_system.motor["sustainable_current_a"]}


def trim_row(params, speed):
    rho = params.density_at(HEIGHT_M)
    available = pusher_performance(Control(0, 0, 0, 1.), params, speed, rho)
    row = {"tas_m_s": speed, "eas_m_s": equivalent_airspeed(speed, rho), "available_thrust_n": available["thrust_n"],
           "full_throttle_current_a": available["current_a"]}
    try:
        state, control = full_trim(params, speed, HEIGHT_M)
    except ValueError as error:
        return {**row, "error": str(error)}
    sample = pusher_performance(control, params, float(state[3]), rho)
    alpha = math.degrees(math.atan2(state[5], state[3]))
    _, _, info = aero_model(state[3:6], np.zeros(3), control, params, rho=rho)
    return {**row, "alpha_deg": alpha, "elevator_deg": math.degrees(control.de), "rudder_deg": math.degrees(control.dr),
            "throttle_pct": 100*float(control.throttle), "required_thrust_n": sample["thrust_n"], "current_a": sample["current_a"],
            "rpm": sample["rpm"], "control_coverage": bool(info["control_data_coverage"]["within_measured_coverage"]),
            "tail": info["tail_increment_coverage"][0]}


def aero_rows(params, air):
    """The independently reviewed condition: 22 m/s TAS, alpha 2 deg, and unit commands of each surface."""
    a = math.radians(2.)
    velocity, rho, rows = 22.*np.array([math.cos(a), 0., math.sin(a)]), air.density(0.), {}
    cases = {"neutral": Control(0, 0, 0, 0), "elevator −5°": Control(math.radians(-5), 0, 0, 0),
             "aileron +5°": Control(0, math.radians(5), 0, 0), "rudder +5°": Control(0, 0, math.radians(5), 0),
             "p q r 0.2 rad/s": Control(0, 0, 0, 0)}
    for name, control in cases.items():
        rates = np.full(3, .2) if name.startswith("p") else np.zeros(3)
        force, moment, info = aero_model(velocity, rates, control, params, rho=rho)
        rows[name] = {"qbar_pa": float(info["qbar"]), "loads": [*force.tolist(), *moment.tolist()]}
    return rows


def build():
    report = {}
    for label, air in airfields().items():
        params = aircraft(air)
        try:
            hover = hover_row(params)
        except ValueError as error:
            hover = {"error": str(error)}
        report[label] = {"atmosphere": atmosphere_row(air), "hover": hover,
                         "trims": [trim_row(params, speed) for speed in (22., 24., 26.)], "aero": aero_rows(params, air),
                         "reynolds": {str(int(v)): air.at(0.).reynolds(v, params.cref) for v in (15., 22., 26.)}}
    return report


def _table(header, rows):
    return ["| "+" | ".join(header)+" |", "|"+"---|"*len(header), *("| "+" | ".join(row)+" |" for row in rows), ""]


def markdown(report):
    lines = ["# PT1.5 over the supported air: static model values", "",
             "Model estimates (24 kg estimated mass, target CG, nominal 44.4 V packs). Not flight validation.", ""]
    lines += ["## Atmosphere at the airfield", ""]+_table(
        ["Airfield", "T °C", "p hPa", "ρ kg/m³", "ρ/ρ₀", "Pressure alt. m", "Density alt. m", "Density the firmware assumes",
         "Firmware TAS error", "Baro height at 80 m"],
        [[k, f"{a['temperature_c']:.1f}", f"{a['pressure_pa']/100:.1f}", f"{a['density_kg_m3']:.4f}", f"{a['density_ratio']:.4f}",
          f"{a['pressure_altitude_m']:.0f}", f"{a['density_altitude_m']:.0f}", f"{a['firmware_density_kg_m3']:.4f}",
          f"{a['firmware_tas_error_pct']+0.:+.1f} %".replace("-0.0", "0.0").replace("+0.0", "0.0"), f"{a['baro_height_at_80_m']:.1f} m"]
         for k, r in report.items() for a in [r["atmosphere"]]])
    lines += ["## Hover at the airfield", ""]+_table(
        ["Airfield", "Throttle front / rear %", "RPM", "Thrust N", "Torque N·m", "Current A", "Max thrust N at 95 %", "Thrust/weight",
         "Busiest rotor", "Above 24 A sustainable"],
        [[k, h["error"], *["—"]*8] if "error" in h else
         [k, f"{h['throttle_pct'][0]:.1f} / {h['throttle_pct'][1]:.1f}", f"{h['mean_rpm']:.0f}", f"{h['mean_thrust_n']:.1f}",
          f"{h['mean_torque_nm']:.2f}", f"{h['mean_current_a']:.1f}", f"{h['max_thrust_n']:.1f}", f"{h['thrust_to_weight']:.2f}",
          f"{h['busiest_rotor_pct']:.0f} %", "yes" if h["above_sustainable_current"] else "no"]
         for k, r in report.items() for h in [r["hover"]]])
    lines += [f"## Forward trim, {HEIGHT_M:g} m above the airfield", ""]+_table(
        ["Airfield", "TAS", "EAS", "α °", "Elevator °", "Throttle %", "Required N", "Available N", "Current A", "Controls in data", "Tail increment"],
        [[k, f"{t['tas_m_s']:g}", f"{t['eas_m_s']:.1f}", *([t["error"], *["—"]*3, f"{t['available_thrust_n']:.1f}", *["—"]*3] if "error" in t else
          [f"{t['alpha_deg']:.2f}", f"{t['elevator_deg']:.2f}", f"{t['throttle_pct']:.1f}", f"{t['required_thrust_n']:.1f}",
           f"{t['available_thrust_n']:.1f}", f"{t['current_a']:.1f}", "yes" if t["control_coverage"] else "no", t["tail"]])]
         for k, r in report.items() for t in r["trims"]])
    lines += ["## Aerodynamic loads at 22 m/s TAS, α 2°, β 0", "", "About the CG, −2° tail. Every component is proportional to q̄.", ""]+_table(
        ["Airfield", "Case", "q̄ Pa", "Fx N", "Fy N", "Fz N", "Mx N·m", "My N·m", "Mz N·m"],
        [[k, name, f"{case['qbar_pa']:.3f}", *(f"{v:.3f}" for v in case["loads"])] for k, r in report.items() for name, case in r["aero"].items()])
    lines += ["## Reynolds number (chord 0.457 m; diagnostic only)", ""]+_table(
        ["Airfield", "15 m/s", "22 m/s", "26 m/s"], [[k, *(f"{v/1e6:.3f} M" for v in r["reynolds"].values())] for k, r in report.items()])
    return "\n".join(lines)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--json", type=Path)
    args = parser.parse_args()
    report = build()
    if args.json:
        args.json.write_text(json.dumps(report, indent=1, ensure_ascii=False, default=float)+"\n")
    text = markdown(report)
    if args.output:
        args.output.write_text(text+"\n")
    print(text)


if __name__ == "__main__":
    main()
