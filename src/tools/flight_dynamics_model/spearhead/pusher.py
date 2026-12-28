"""Provisional electric pusher estimate: motor equilibrium + APC propeller data.

APC coefficients are analytical, not a measured installed propulsion curve.
The equivalent DC resistance includes a fit to the manufacturer's motor/ESC
test sheet; it is not the published phase-to-phase winding resistance.
"""

from dataclasses import dataclass
from functools import lru_cache
import math
import os
from pathlib import Path
import re

import numpy as np

from ._fastmath import (BRENTQ_CONTINUE, BRENTQ_MAXITER, BRENTQ_NAN, BRENTQ_OK, BRENTQ_RTOL, bisect_left_span,
                        brentq_iterate, brentq_result, brentq_start, brentq_state, brentq_update, clip2,
                        interp_span, max2, min2)
from ._jit import kernel, table
from ._paths import frozen_lookup


@kernel
def _bracket(rpms, rpm):
    """RPM sections around ``rpm`` and the blend fraction (clamped to the outer two)."""
    count = len(rpms)
    high = min2(max2(bisect_left_span(rpms, 0, count, rpm), 1), count-1)
    low = high-1
    fraction = clip2((rpm-rpms[low])/(rpms[high]-rpms[low]), 0., 1.)
    return low, high, fraction


@kernel
def _power_coefficient(rpms, j, cp, starts, counts, rpm, advance_ratio):
    low, high, fraction = _bracket(rpms, rpm)
    cp0 = max2(0., interp_span(advance_ratio, j, cp, starts[low], counts[low], False, 0.))
    cp1 = max2(0., interp_span(advance_ratio, j, cp, starts[high], counts[high], False, 0.))
    return (1-fraction)*cp0 + fraction*cp1


@kernel
def _coefficients(rpms, j, ct, cp, starts, counts, rpm, advance_ratio):
    low, high, fraction = _bracket(rpms, rpm)
    outside = rpm < rpms[0] or rpm > rpms[len(rpms)-1]
    ct0 = cp0 = ct1 = cp1 = 0.
    for k in range(2):
        section = low if k == 0 else high
        start, count = starts[section], counts[section]
        outside = outside or advance_ratio > j[start+count-1] or advance_ratio < j[start]
        # Positive-thrust envelope only: beyond the last J, set thrust to
        # zero and hold endpoint power. Windmilling/braking is unmodelled.
        thrust = max2(0., interp_span(advance_ratio, j, ct, start, count, True, 0.))
        power = max2(0., interp_span(advance_ratio, j, cp, start, count, False, 0.))
        if k == 0:
            ct0, cp0 = thrust, power
        else:
            ct1, cp1 = thrust, power
    return (1-fraction)*ct0 + fraction*ct1, (1-fraction)*cp0 + fraction*cp1, outside


@dataclass(frozen=True)
class PropellerMap:
    rpms: np.ndarray
    sections: tuple[np.ndarray, ...]  # J, Ct, Cp

    def coefficients(self, rpm: float, advance_ratio: float):
        """Thrust and power coefficients at an RPM and advance ratio, and whether outside the data.

        Runs for every pusher operating point, so it uses scalar arithmetic (the kernel
        ``_coefficients``); ``_coefficients_numpy`` is the same calculation with numpy and
        gives identical results (tests/test_fastmath.py). Non-finite inputs take that path.
        """
        if not (math.isfinite(rpm) and math.isfinite(advance_ratio)):
            return self._coefficients_numpy(rpm, advance_ratio)
        ct, cp, outside = _coefficients(*self.tables(), float(rpm), float(advance_ratio))
        return float(ct), float(cp), bool(outside)

    def power_coefficient(self, rpm, advance_ratio):
        """Same Cp as coefficients(), without thrust or coverage during root finding."""
        if not (math.isfinite(rpm) and math.isfinite(advance_ratio)):
            return self._coefficients_numpy(rpm, advance_ratio)[1]
        rpms, j, _, cp, starts, counts = self.tables()
        return float(_power_coefficient(rpms, j, cp, starts, counts, float(rpm), float(advance_ratio)))

    def tables(self):
        """(RPMs, J, Ct, Cp, section starts, section lengths) as flat kernel tables, built once."""
        cached = self.__dict__.get("_tables")
        if cached is None:
            stacked = np.concatenate(self.sections).astype(float)
            counts = [len(section) for section in self.sections]
            starts = np.cumsum([0, *counts[:-1]]).tolist()
            cached = (table(self.rpms, np.float64), *(table(stacked[:, column], np.float64) for column in range(3)),
                      table(starts, np.int64), table(counts, np.int64))
            object.__setattr__(self, "_tables", cached)
        return cached

    def _coefficients_numpy(self, rpm: float, advance_ratio: float):
        high = int(np.clip(np.searchsorted(self.rpms, rpm), 1, len(self.rpms)-1))
        low = high-1
        fraction = float(np.clip((rpm-self.rpms[low])/(self.rpms[high]-self.rpms[low]), 0, 1))
        coefficients = []
        outside = rpm < self.rpms[0] or rpm > self.rpms[-1]
        for section in (self.sections[low], self.sections[high]):
            outside |= advance_ratio > section[-1, 0] or advance_ratio < section[0, 0]
            # Positive-thrust envelope only: beyond the last J, set thrust to
            # zero and hold endpoint power. Windmilling/braking is unmodelled.
            ct = np.interp(advance_ratio, section[:, 0], section[:, 1], right=0)
            cp = np.interp(advance_ratio, section[:, 0], section[:, 2])
            coefficients.append((max(0., ct), max(0., cp)))
        ct, cp = (1-fraction)*np.array(coefficients[0])+fraction*np.array(coefficients[1])
        return float(ct), float(cp), bool(outside)


@lru_cache(maxsize=8)
def _load_map(path: str, modified_ns: int, size: int) -> PropellerMap:
    sections = {}
    rpm = None
    for line in Path(path).read_text().splitlines():
        match = re.search(r"PROP RPM\s*=\s*(\d+)", line)
        if match:
            rpm = int(match[1])
            if rpm in sections:
                raise ValueError("Duplicate APC RPM section")
            sections[rpm] = []
        elif rpm is not None:
            try:
                row = [float(value) for value in line.split()]
            except ValueError:
                continue
            if len(row) == 15:
                sections[rpm].append([row[1], row[3], row[4]])
    if len(sections) < 2:
        raise ValueError("APC map needs at least two RPM sections")
    arrays = tuple(np.asarray(sections[key]) for key in sorted(sections))
    for section in arrays:
        if (section.ndim != 2 or section.shape[0] < 2 or section.shape[1] != 3
                or not np.all(np.isfinite(section)) or section[0, 0] != 0
                or np.any(np.diff(section[:, 0]) <= 0)):
            raise ValueError("Invalid APC advance-ratio grid")
    return PropellerMap(np.asarray(sorted(sections), dtype=float), arrays)


def load_propeller_map(path: Path) -> PropellerMap:
    # Inside frozen_data_files (the SITL loop) the file is resolved and checked once per flight.
    return frozen_lookup(("propeller map", os.fspath(path)), lambda: _load_propeller_map_checked(path))


def _load_propeller_map_checked(path):
    path = Path(path).resolve()
    info = path.stat()
    return _load_map(str(path), info.st_mtime_ns, info.st_size)


@kernel
def _motor_state(rpm, cp, data):
    """Shaft power, torque, winding current, motor voltage, duty and electrical power at an RPM."""
    _, diameter, diameter5, rho, kt, kv, idle_current, resistance, voltage_v, _, esc_efficiency = data[:11]
    n = rpm/60
    shaft_power = cp*rho*math.pow(n, 3.0)*diameter5
    torque = shaft_power/(2*math.pi*n)
    winding_current = idle_current+torque/kt
    motor_voltage = rpm/kv+winding_current*resistance
    duty = motor_voltage/voltage_v
    electrical_power = motor_voltage*winding_current/esc_efficiency
    return shaft_power, torque, winding_current, motor_voltage, duty, electrical_power


@kernel
def _residual(rpm, data):
    """Largest of duty, current and input power relative to their limits, minus one."""
    speed, diameter = data[0], data[1]
    voltage_v, requested, max_current_a, max_input_power_w = data[8], data[9], data[11], data[12]
    rpms, j, cp_grid, starts, counts = data[13], data[14], data[15], data[16], data[17]
    advance = speed/(rpm/60*diameter)
    cp = _power_coefficient(rpms, j, cp_grid, starts, counts, rpm, advance)
    _, _, _, _, duty, electrical_power = _motor_state(rpm, cp, data)
    return max2(max2(duty/requested, electrical_power/voltage_v/max_current_a),
                electrical_power/max_input_power_w)-1


@kernel
def _steady_rpm(data, maximum_rpm, xtol, rtol, maxiter):
    """The RPM where the binding limit is reached, or maximum_rpm if none binds.

    Returns (rpm, status) with brentq_result's statuses: ``_fastmath.brentq`` with
    ``scipy.optimize.brentq``'s defaults on ``_residual`` over [1e-6, maximum_rpm].
    """
    if _residual(maximum_rpm, data) <= 0:
        return maximum_rpm, BRENTQ_OK
    xa, xb = 1e-6, maximum_rpm
    fa = _residual(xa, data)
    if fa != fa:
        return xa, BRENTQ_NAN
    fb = _residual(xb, data)
    if fb != fb:
        return xb, BRENTQ_NAN
    x, status = brentq_start(xa, fa, xb, fb)
    if status != BRENTQ_CONTINUE:
        return x, status
    state = brentq_state(xa, fa, xb, fb)
    for _ in range(maxiter):
        done, state = brentq_iterate(state, xtol, rtol)
        if done:
            return state[1], BRENTQ_OK
        fx = _residual(state[1], data)
        if fx != fx:
            return state[1], BRENTQ_NAN
        state = brentq_update(state, fx)
    return state[1], BRENTQ_MAXITER


def estimate_pusher(system, voltage_v: float, throttle: float, axial_speed_m_s: float, rho: float):
    """Solve steady RPM at commanded duty, reporting battery-side current.

    Maximum current, input power and RPM are model limits, not an emulation of
    ESC protection or ArduPilot commands. The sustainable-current rating is a
    reported operating limit; no invented thermal time constant is applied.
    """
    if not all(math.isfinite(value) for value in (voltage_v, throttle, axial_speed_m_s, rho)) or rho <= 0:
        raise ValueError("Pusher inputs must be finite and density positive")
    if not system.voltage_min_v <= voltage_v <= system.voltage_max_v:
        raise ValueError("Pusher voltage is outside the configured 12S envelope")
    # Duty is the voltage fraction applied to the motor; some ESCs (KDE) map throttle to duty nonlinearly.
    requested = system.duty(throttle, voltage_v)
    empty = dict(thrust_n=0., current_a=0., power_w=0., shaft_power_w=0., rpm=0.,
                 torque_nm=0., effective_duty=0., limited=False,
                 above_sustainable_current=False, outside_propeller_data=False)
    if requested == 0:
        return empty
    propeller = load_propeller_map(system.performance_path)
    diameter = system.propeller["diameter_in"]*.0254
    kv = system.motor["kv_rpm_per_v"]
    kt = 60/(2*np.pi*kv)
    resistance = system.equivalent_resistance_ohm
    idle_current = system.motor["no_load_current_a"]
    speed = max(0., axial_speed_m_s)

    diameter5 = diameter**5
    rpms, j, ct_grid, cp_grid, starts, counts = propeller.tables()
    data = (float(speed), float(diameter), float(diameter5), float(rho), float(kt), float(kv),
            float(idle_current), float(resistance), float(voltage_v), float(requested),
            float(system.esc_efficiency), float(system.max_current_a), float(system.max_input_power_w),
            rpms, j, cp_grid, starts, counts)

    def operating_point(rpm):
        n = rpm/60
        advance = speed/(n*diameter)
        ct, cp, outside = propeller.coefficients(rpm, advance)
        shaft_power, torque, _, _, duty, electrical_power = _motor_state(rpm, cp, data)
        return dict(thrust_n=float(ct*rho*n**2*diameter**4),
                    current_a=float(electrical_power/voltage_v), power_w=float(electrical_power),
                    shaft_power_w=float(shaft_power), rpm=float(rpm), torque_nm=float(torque),
                    effective_duty=float(duty), outside_propeller_data=bool(outside or axial_speed_m_s < 0))

    # A monotone envelope prevents extrapolation past the supported RPM range.
    # Below startup voltage there is no steady rotating solution.
    if requested*voltage_v <= idle_current*resistance:
        return empty
    maximum_rpm = float(min(system.propeller["max_rpm"], propeller.rpms[-1], requested*voltage_v*kv))
    # The root finder only evaluates finite RPMs in [1e-6, maximum_rpm], so the residual's
    # advance ratio is finite or +inf; for both, the scalar Cp equals numpy's (the
    # non-finite branch of PropellerMap.power_coefficient is not needed there).
    rpm = brentq_result(*_steady_rpm(data, maximum_rpm, 1e-5, BRENTQ_RTOL, 100))
    result = operating_point(rpm)
    result.update(limited=result["effective_duty"] < requested-1e-5,
                  above_sustainable_current=result["current_a"] > system.sustainable_current_a*(1+1e-9))
    return result
