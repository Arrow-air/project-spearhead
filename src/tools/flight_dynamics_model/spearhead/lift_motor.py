"""Static lift motor, speed controller and propeller equilibrium at any air density.

The manufacturer's bench sheet is one 48 V sweep at 1.184 kg/m^3. A fit of the sheet
(scripts/build_mad_lift_curve.py, data/propulsion/*_fit.json) gives

    Propeller:      T = Ct(RPM) rho n^2 D^4,   Q = Cq(RPM) rho n^2 D^5
                    Ct, Cq linear in RPM, constant outside the measured RPM range
    Motor and ESC:  throttle * V = RPM/Kv + R (I0 + Q/Kt)
                    I_battery = throttle (I0 + Q/Kt) / eta_ESC

``operating_point`` solves this for one density. Thinner air lets the rotor turn slightly faster at
the same throttle, so thrust and torque fall by less than the density does; no thrust multiplier is
used and nothing else corrects the lift for density.

``DensityPerformance`` tabulates the equations over throttle, voltage and density once per process and
interpolates linearly. The grid is fixed: it does not depend on the selected airfield, temperature or
altitude, so visitors cannot add tables.
"""

from bisect import bisect_right
import csv
from dataclasses import dataclass
from functools import lru_cache
import json
import math
import os
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

from ._paths import frozen_lookup, resolved_path

FIELDS = ("thrust_n", "current_a", "power_w", "rpm", "torque_nm")
VOLTAGES = (36.0, 40.0, 42.0, 44.4, 48.0, 50.4)
THROTTLES = tuple(round(.15 + .05*i, 2) for i in range(18))  # 0.15 ... 1.00
DENSITIES = tuple(round(.45 + .05*i, 2) for i in range(22))  # 0.45 ... 1.50 kg/m^3


def operating_point(model, voltage, throttle, rho):
    """Static steady state for a commanded throttle (duty), battery voltage and air density."""
    low, high = model["rpm_range"]
    ct1, ct0 = model["ct_line"]
    cq1, cq0 = model["cq_line"]
    diameter, kv, kt = model["diameter_m"], model["kv"], model["kt"]
    resistance, idle = model["resistance"], model["idle"]
    applied = throttle*voltage

    def torque(rpm):
        return (cq1*min(max(rpm, low), high)+cq0)*rho*(rpm/60)**2*diameter**5

    def balance(rpm):
        return rpm/kv+resistance*(idle+torque(rpm)/kt)-applied

    if balance(0.) >= 0:
        raise ValueError("No rotating solution below the idle voltage drop")
    rpm = brentq(balance, 0., applied*kv, xtol=1e-6)
    shaft_torque = torque(rpm)
    thrust = (ct1*min(max(rpm, low), high)+ct0)*rho*(rpm/60)**2*diameter**4
    current = applied*(idle+shaft_torque/kt)/(model["esc_efficiency"]*voltage)
    return dict(thrust_n=float(thrust), current_a=float(current), power_w=float(current*voltage),
                rpm=float(rpm), torque_nm=float(shaft_torque))


def model_from_fit(path):
    """The equations' constants from a stored fit."""
    record = json.loads(Path(path).read_text())
    kv = float(record["kv_rpm_per_v"])
    return dict(kv=kv, kt=60/(2*math.pi*kv), diameter_m=float(record["diameter_m"]),
                ct_line=record["ct_vs_rpm_polyfit"], cq_line=record["cq_vs_rpm_polyfit"],
                rpm_range=record["coefficient_rpm_range"], resistance=float(record["equivalent_resistance_ohm"]),
                idle=float(record["no_load_current_a"]), esc_efficiency=float(record["esc_efficiency_assumed"]))


@dataclass(frozen=True)
class DensityPerformance:
    """Bench tables of one motor over a fixed density grid."""

    densities: tuple
    curves: tuple          # a DensityLevel per density

    def at(self, rho):
        """The lift curve in air of this density; refuses densities outside the grid."""
        densities = self.densities
        if not densities[0] <= rho <= densities[-1]:
            raise ValueError(f"Air density {rho:.3f} kg/m³ is outside the lift model range "
                             f"{densities[0]:g}–{densities[-1]:g} kg/m³")
        step = densities[1]-densities[0]
        i = min(max(int((rho-densities[0])/step), 0), len(densities)-2)
        return DensitySlice(self.curves[i], self.curves[i+1], (rho-densities[i])/(densities[i+1]-densities[i]))


class DensitySlice:
    """A DensityPerformance at one density, with the lookups of propulsion.StaticPerformance."""

    __slots__ = ("low", "high", "weight")

    def __init__(self, low, high, weight):
        self.low, self.high, self.weight = low, high, weight

    @property
    def throttles(self):
        return self.low.throttles

    @property
    def voltages(self):
        return self.low.voltages

    def lookup(self, voltage_v, throttle):
        return self.lookup_many(voltage_v, (throttle,))[0]

    def lookup_many(self, voltage_v, throttles):
        """Trilinear in throttle, voltage and density. Runs every physics frame, so in one pass."""
        voltages, grid = self.low.voltages_list, self.low.throttles_list
        if not voltages[0] <= voltage_v <= voltages[-1]:
            raise ValueError(f"Lift voltage {voltage_v} V is outside the curve range {voltages[0]}–{voltages[-1]} V")
        if not all(math.isfinite(throttle) for throttle in throttles):
            raise ValueError("Lift throttle must be finite")
        i = min(bisect_right(voltages, voltage_v), len(voltages)-1)-1
        part = (voltage_v-voltages[i])/(voltages[i+1]-voltages[i])
        weights = [(rows, index, density*share) for rows, density in ((self.low.rows, 1-self.weight), (self.high.rows, self.weight))
                   for index, share in ((i, 1-part), (i+1, part)) if density*share]
        results = []
        for throttle in throttles:
            throttle = min(max(throttle, 0.), 1.)
            j = min(bisect_right(grid, throttle), len(grid)-1)-1
            t = (throttle-grid[j])/(grid[j+1]-grid[j])
            sums = [0.]*len(FIELDS)
            for rows, index, weight in weights:
                sums = [total+weight*(first+(second-first)*t)
                        for total, first, second in zip(sums, rows[index][j], rows[index][j+1])]
            results.append(dict(zip(FIELDS, sums)))
        return results


@dataclass(frozen=True)
class DensityLevel:
    """The bench table at one density: ``rows[voltage][throttle]`` holds FIELDS."""

    voltages: np.ndarray
    throttles: np.ndarray
    voltages_list: list
    throttles_list: list
    rows: list


def tabulate(model, densities=DENSITIES, voltages=VOLTAGES, throttles=THROTTLES):
    """Below the first throttle the table ramps linearly to motor-off, as the bench curves do."""
    curves = []
    grid = [0., *throttles]
    for rho in densities:
        rows = [[(0.,)*len(FIELDS), *(tuple(operating_point(model, voltage, throttle, rho)[field] for field in FIELDS)
                                      for throttle in throttles)] for voltage in voltages]
        curves.append(DensityLevel(np.array(voltages), np.array(grid), list(voltages), grid, rows))
    return DensityPerformance(tuple(densities), tuple(curves))


@lru_cache(maxsize=4)   # one entry per motor fit file, whatever atmospheres are flown
def _load(path, modified_ns, size):
    return tabulate(model_from_fit(path))


def load_density_performance(path):
    def checked():
        resolved = resolved_path(path)
        info = os.stat(resolved)
        return _load(str(resolved), info.st_mtime_ns, info.st_size)
    return frozen_lookup(("lift density model", os.fspath(path)), checked)


def write_curve(curve_path, model, density, sheet_from):
    """One density as the CSV the fixed-density profiles read."""
    with Path(curve_path).open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["voltage_v", "throttle", "thrust_n", "current_a", "power_w", "rpm", "torque_nm", "basis"])
        for voltage in VOLTAGES:
            for throttle in THROTTLES:
                point = operating_point(model, voltage, throttle, density)
                basis = "model_below_sheet" if throttle < sheet_from-1e-9 else "sheet_fit"
                writer.writerow([f"{voltage:.1f}", f"{throttle:.2f}", f"{point['thrust_n']:.3f}",
                                 f"{point['current_a']:.3f}", f"{point['power_w']:.2f}", f"{point['rpm']:.1f}",
                                 f"{point['torque_nm']:.4f}", basis])
