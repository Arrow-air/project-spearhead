"""Shared pusher and lift propulsion models with static manufacturer curves."""

from __future__ import annotations

from bisect import bisect_right
import csv
import os
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path
from types import MappingProxyType

import numpy as np

from ._fastmath import clip_scalar, cross3
from ._paths import frozen_lookup, resolved_path
from .controls import Control
from .params import AircraftParams

CURVE_FIELDS = ("thrust_n", "current_a", "power_w", "rpm", "torque_nm")


@dataclass(frozen=True)
class StaticPerformance:
    voltages: np.ndarray
    throttles: np.ndarray
    values: np.ndarray

    def lookup(self, voltage_v: float, throttle: float) -> dict[str, float]:
        """Interpolate voltage/throttle within the measured voltage envelope.

        Below the first measured throttle, use a provisional linear ramp from
        motor-off. This is not an ESC startup, idle, or transient model.
        """
        if not np.isfinite(voltage_v) or not self.voltages[0] <= voltage_v <= self.voltages[-1]:
            raise ValueError(f"Lift voltage {voltage_v} V is outside the curve range {self.voltages[0]}–{self.voltages[-1]} V")
        if not np.isfinite(throttle):
            raise ValueError("Lift throttle must be finite")
        throttle = clip_scalar(throttle, 0.0, 1.0)
        throttles, voltages, rows = self._fast()
        at_throttle = _interp_point(throttle, throttles)
        samples = [[_interp_apply(at_throttle, throttles, column) for column in row] for row in rows]
        at_voltage = _interp_point(float(voltage_v), voltages)
        return {
            field: _interp_apply(at_voltage, voltages, [sample[index] for sample in samples])
            for index, field in enumerate(CURVE_FIELDS)
        }

    def lookup_many(self, voltage_v: float, throttles) -> list[dict[str, float]]:
        """``[lookup(voltage_v, t) for t in throttles]`` with the voltage located once."""
        throttle_grid, voltages, rows = self._fast()
        voltage_ok = np.isfinite(voltage_v) and voltages[0] <= voltage_v <= voltages[-1]
        if not voltage_ok or any(not np.isfinite(throttle) for throttle in throttles):
            return [self.lookup(voltage_v, throttle) for throttle in throttles]  # Raises as lookup does.
        voltage_v = float(voltage_v)
        at_voltage = _interp_point(voltage_v, voltages)
        results = []
        for throttle in throttles:
            at_throttle = _interp_point(clip_scalar(throttle, 0.0, 1.0), throttle_grid)
            samples = [[_interp_apply(at_throttle, throttle_grid, column) for column in row] for row in rows]
            results.append({field: _interp_apply(at_voltage, voltages, [sample[index] for sample in samples])
                            for index, field in enumerate(CURVE_FIELDS)})
        return results

    def _fast(self):
        """Grid as Python lists, built once: lookups run every physics step."""
        cached = self.__dict__.get("_fast_grid")
        if cached is None:
            cached = (self.throttles.astype(float).tolist(), self.voltages.astype(float).tolist(),
                      [[values[:, column].astype(float).tolist() for column in range(len(CURVE_FIELDS))]
                       for values in self.values])
            object.__setattr__(self, "_fast_grid", cached)
        return cached


def _interp_point(x, xp):
    """Locate x on increasing xp the way numpy.interp does (scalar x)."""
    if x == xp[-1]:
        return x, -1
    if x < xp[0]:
        return x, -2
    if x > xp[-1]:
        return x, -3
    j = bisect_right(xp, x) - 1
    return x, j


def _interp_apply(located, xp, fp):
    """numpy.interp's arithmetic for one located point (bit-identical on x86-64)."""
    x, j = located
    if j == -1:
        return fp[-1]
    if j == -2:
        return fp[0]
    if j == -3:
        return fp[-1]
    if xp[j] == x:
        return fp[j]
    slope = (fp[j + 1] - fp[j]) / (xp[j + 1] - xp[j])
    result = slope*(x - xp[j]) + fp[j]
    if result != result:  # NaN in one direction: try the other, as numpy does.
        result = slope*(x - xp[j + 1]) + fp[j + 1]
        if result != result and fp[j] == fp[j + 1]:
            result = fp[j]
    return result


@lru_cache(maxsize=8)
def _load_performance(path: str, modified_ns: int, size: int) -> StaticPerformance:
    with Path(path).open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    voltages = np.array(sorted({float(row["voltage_v"]) for row in rows}))
    throttles = np.array([0.0] + sorted({float(row["throttle"]) for row in rows}))
    if voltages.size < 2 or len(throttles) < 3 or throttles[-1] != 1.0 or np.any(np.diff(throttles) <= 0):
        raise ValueError("Lift performance needs an increasing voltage/throttle grid ending at full throttle")
    values = np.full((len(voltages), len(throttles), len(CURVE_FIELDS)), np.nan)
    values[:, 0, :] = 0.0
    for row in rows:
        i = int(np.searchsorted(voltages, float(row["voltage_v"])))
        j = int(np.searchsorted(throttles, float(row["throttle"])))
        if np.all(np.isfinite(values[i, j])):
            raise ValueError("Duplicate lift performance sample")
        values[i, j] = [float(row[field]) for field in CURVE_FIELDS]
    if not np.all(np.isfinite(values)) or np.any(values < 0):
        raise ValueError("Lift performance grid must be complete, finite and nonnegative")
    if np.any(np.diff(values[:, :, 0], axis=1) <= 0):
        raise ValueError("Lift thrust must increase with throttle")
    return StaticPerformance(voltages, throttles, values)


def load_static_performance(path: str | Path) -> StaticPerformance:
    return frozen_lookup(("lift curve", os.fspath(path)), lambda: _load_static_performance_checked(path))


def _load_static_performance_checked(path):
    path = resolved_path(path)
    info = os.stat(path)
    return _load_performance(str(path), info.st_mtime_ns, info.st_size)


def has_lift_curve(lift) -> bool:
    return lift is not None and (lift.performance_path is not None or lift.performance_model_path is not None)


def lift_curve(params: AircraftParams, rho: float | None = None):
    """The lift units' static curve in air of density ``rho`` (default: the profile's density).

    A bench curve is valid at one density. Asking for it in an atmosphere is an error, not an
    approximation.
    """
    lift = params.lift_system
    if lift.performance_model_path is not None:
        from .lift_motor import load_density_performance
        return load_density_performance(lift.performance_model_path).at(params.rho if rho is None else rho)
    if params.atmosphere is not None:
        raise ValueError(f"The lift curve of {params.aircraft_label} is valid at one air density only; "
                         "it cannot fly in a selected atmosphere")
    return load_static_performance(lift.performance_path)


def propulsion_model_placeholder(control: Control, params: AircraftParams) -> tuple[np.ndarray, np.ndarray]:
    """Keep the reference model's preliminary forward-thrust mapping."""
    throttle = np.clip(control.throttle, 0.0, 1.0)
    thrust = params.Tmax * throttle if params.pusher_installed else 0.0
    return np.array([thrust, 0.0, 0.0]), np.zeros(3)


def pusher_performance(control: Control, params: AircraftParams, axial_speed_m_s: float = 0.0,
                       rho: float | None = None):
    if not params.pusher_installed:
        return {"thrust_n": 0.0}
    if params.pusher_system is None:
        return {"thrust_n": float(propulsion_model_placeholder(control, params)[0][0])}
    from .pusher import estimate_pusher
    voltage = params.battery.voltage_v if params.pusher_voltage_v is None else params.pusher_voltage_v
    return estimate_pusher(params.pusher_system, voltage, control.throttle,
                           axial_speed_m_s, params.rho if rho is None else rho)


def _pusher_loads(control: Control, params: AircraftParams, axial_speed_m_s: float = 0.0, rho: float | None = None):
    """Pusher force and moment about the CG as float lists (numpy's elementwise arithmetic)."""
    sample = pusher_performance(control, params, axial_speed_m_s, rho)
    force = [float(sample["thrust_n"]), 0., 0.]
    moment = [0., 0., 0.]
    if params.pusher_installed and params.pusher_system is not None:
        system = params.pusher_system
        if system.position_body_m is not None:
            position = np.asarray(system.position_body_m, dtype=float).tolist()
            cg = np.asarray(params.cg_body_xyz, dtype=float).tolist()
            r0, r1, r2 = (a - b for a, b in zip(position, cg))
            f0, f1, f2 = force
            moment = [0. + (r1*f2 - r2*f1), 0. + (r2*f0 - r0*f2), 0. + (r0*f1 - r1*f0)]
        moment[0] += system.reaction_torque_sign*sample["torque_nm"]
    return force, moment


def pusher_propulsion(control: Control, params: AircraftParams, axial_speed_m_s: float = 0.0, rho: float | None = None):
    force, moment = _pusher_loads(control, params, axial_speed_m_s, rho)
    return np.array(force), np.array(moment)


def _lift_commands(control: Control, params: AircraftParams) -> tuple[float, ...]:
    """The per-rotor lift commands ``lift_propulsion`` uses for this control."""
    lift = params.lift_system
    if lift is None:
        return ()
    commands = control.lift_motor_throttles
    if commands is None:
        commands = (control.lift_throttle,) * len(lift.positions_body_m)
    return tuple(commands)


def lift_propulsion(control: Control, params: AircraftParams,
                    rho: float | None = None) -> tuple[np.ndarray, np.ndarray, list[dict[str, float]]]:
    """Resolve rotor thrust and reaction torque about the aircraft CG, in air of density ``rho``."""
    lift = params.lift_system
    if lift is None:
        if control.lift_throttle != 0.0 or control.lift_motor_throttles is not None:
            raise ValueError("This aircraft has no configured lift system")
        return np.zeros(3), np.zeros(3), []
    commands = control.lift_motor_throttles
    if commands is None:
        commands = (control.lift_throttle,) * len(lift.positions_body_m)
    if len(commands) != len(lift.positions_body_m) or not np.all(np.isfinite(commands)):
        raise ValueError("Supply one finite lift throttle per configured rotor")
    if not has_lift_curve(lift):
        if any(command != 0.0 for command in commands):
            raise ValueError(f"No lift performance curve for {params.aircraft_label}; supply measured data before running lift motors")
        return np.zeros(3), np.zeros(3), []
    curve = lift_curve(params, rho)
    force = np.zeros(3)
    moment = np.zeros(3)
    samples = []
    if params.lift_voltages_v is None:
        rotor_samples = curve.lookup_many(params.battery.voltage_v, commands)
    else:
        if len(params.lift_voltages_v) != len(commands):
            raise ValueError("Supply one terminal voltage per lift rotor")
        rotor_samples = [curve.lookup(v, u) for v, u in zip(params.lift_voltages_v, commands)]
    for position, sign, sample in zip(lift.positions_body_m, lift.reaction_torque_signs, rotor_samples):
        rotor_force = np.array([0.0, 0.0, -sample["thrust_n"]])
        force += rotor_force
        moment += cross3(np.asarray(position) - params.cg_body_xyz, rotor_force)
        moment[2] += sign * sample["torque_nm"]
        samples.append(sample)
    return force, moment, samples


@dataclass(frozen=True)
class LiftLoads:
    """Lift rotor loads for one set of motor commands, computed once per physics frame.

    The lift model is a static bench curve: thrust, torque and current depend only on
    the motor commands, the frame's fixed supply voltages and fixed geometry (rotor
    positions, CG, torque signs). None of these change within a physics frame, because
    the firmware's commands are held for the whole frame and failures are applied to
    them before the frame starts. So one evaluation serves every RK4 stage, the sensor
    loads and the battery current of that frame, with bit-identical results.

    Air density is taken at the altitude where the frame starts. Within a 5 ms frame the
    aircraft climbs or sinks a few centimetres at most, which changes the density by less than
    1 part in 100 000 (tests/test_density_propulsion.py).

    This stops being valid if lift loads come to depend on anything that changes within
    a frame: the aircraft state (inflow or axial velocity, propwash, ground effect),
    rotor speed or motor temperature states, or a battery voltage that sags during the
    frame. Such a model must evaluate lift propulsion per derivative evaluation again,
    as pusher propulsion does (its thrust depends on the axial airspeed).

    ``force_b`` and ``moment_b`` are read-only and ``samples`` are read-only mappings,
    so callers cannot change the loads that later stages of the frame reuse.
    """

    params: AircraftParams
    commands: tuple[float, ...]
    force_b: np.ndarray
    moment_b: np.ndarray
    samples: tuple[MappingProxyType, ...]

    @classmethod
    def evaluate(cls, control: Control, params: AircraftParams, rho: float | None = None) -> "LiftLoads":
        force, moment, samples = lift_propulsion(control, params, rho)
        force.flags.writeable = False
        moment.flags.writeable = False
        return cls(params, _lift_commands(control, params), force, moment,
                   tuple(MappingProxyType(dict(sample)) for sample in samples))

    @property
    def force(self) -> tuple[float, ...]:
        return tuple(self.force_b.tolist())

    @property
    def moment(self) -> tuple[float, ...]:
        return tuple(self.moment_b.tolist())

    def check(self, control: Control, params: AircraftParams) -> None:
        """Refuse to reuse these loads for another aircraft or other motor commands."""
        if params is not self.params or _lift_commands(control, params) != self.commands:
            raise ValueError("Lift loads were computed for other lift commands or aircraft parameters")


def propulsion_model(control: Control, params: AircraftParams, axial_speed_m_s: float = 0.0,
                     lift_loads: LiftLoads | None = None, rho: float | None = None) -> tuple[np.ndarray, np.ndarray]:
    """Combine independently commanded forward and lift propulsion.

    ``lift_loads`` reuses the lift loads of the current physics frame (see
    ``LiftLoads``); without it, lift propulsion is evaluated here.
    """
    force, moment = propulsion_loads(control, params, axial_speed_m_s, lift_loads, rho)
    return np.array(force), np.array(moment)


def propulsion_loads(control: Control, params: AircraftParams, axial_speed_m_s: float = 0.0,
                     lift_loads: LiftLoads | None = None, rho: float | None = None) -> tuple[list[float], list[float]]:
    """propulsion_model as float lists, for the integrator."""
    pusher_force, pusher_moment = _pusher_loads(control, params, axial_speed_m_s, rho)
    if lift_loads is None:
        lift_force, lift_moment, _ = lift_propulsion(control, params, rho)
        lift_force, lift_moment = lift_force.tolist(), lift_moment.tolist()
    else:
        lift_loads.check(control, params)
        lift_force, lift_moment = lift_loads.force, lift_loads.moment
    return ([a + b for a, b in zip(pusher_force, lift_force)],
            [a + b for a, b in zip(pusher_moment, lift_moment)])


def hover_collective(params: AircraftParams, rho: float | None = None) -> float:
    """Estimate collective for static weight support, without an altitude controller."""
    lift = params.lift_system
    if not has_lift_curve(lift):
        raise ValueError("Hover collective requires a lift performance curve")
    curve = lift_curve(params, rho)
    if params.lift_voltages_v is not None:
        if len(params.lift_voltages_v) != len(lift.positions_body_m):
            raise ValueError("Supply one terminal voltage per lift rotor")
        thrust = [sum(curve.lookup(v, t)["thrust_n"] for v in params.lift_voltages_v)
                  for t in curve.throttles]
        if params.mass * params.g > thrust[-1]:
            raise ValueError("Aircraft weight exceeds the configured static lift capacity")
        return float(np.interp(params.mass * params.g, thrust, curve.throttles))
    thrust = np.array([curve.lookup(params.battery.voltage_v, t)["thrust_n"] for t in curve.throttles])
    per_rotor_weight = params.mass * params.g / len(lift.positions_body_m)
    if per_rotor_weight > thrust[-1]:
        raise ValueError("Aircraft weight exceeds the configured static lift capacity")
    return float(np.interp(per_rotor_weight, thrust, curve.throttles))


def hover_trim_control(params: AircraftParams, rho: float | None = None) -> Control:
    """Solve physical per-rotor static hover loads for an explicit CG trial.

    This is an initial-condition diagnostic, not a mixer or feedback tune.
    Firmware still owns all actual motor outputs during a SITL run.
    """
    from scipy.optimize import least_squares
    collective = hover_collective(params, rho)
    count = len(params.lift_system.positions_body_m)

    def control(commands):
        return Control(0, 0, 0, 0, lift_throttle=collective,
                       lift_motor_throttles=tuple(float(v) for v in commands))

    def residual(commands):
        force, moment, _ = lift_propulsion(control(commands), params, rho)
        return np.r_[force[2]+params.mass*params.g, moment]

    fit = least_squares(residual, np.full(count, collective), bounds=(0, 1),
                        xtol=1e-12, ftol=1e-12, gtol=1e-12)
    if not fit.success or np.linalg.norm(residual(fit.x)) > 1e-6:
        raise ValueError("Configured CG has no balanced per-rotor hover trim")
    return control(fit.x)


def propulsion_telemetry(control: Control, params: AircraftParams, axial_speed_m_s: float = 0.0,
                         rho: float | None = None) -> dict[str, float]:
    """Report static bench estimates, without a battery or voltage-sag model."""
    _, _, samples = lift_propulsion(control, params, rho)
    pusher = pusher_performance(control, params, axial_speed_m_s, rho)
    return {
        "lift_thrust_n": sum(sample["thrust_n"] for sample in samples),
        "lift_current_a": sum(sample["current_a"] for sample in samples),
        "lift_power_w": sum(sample["power_w"] for sample in samples),
        **{f"pusher_{key}": value for key, value in pusher.items()},
    }
