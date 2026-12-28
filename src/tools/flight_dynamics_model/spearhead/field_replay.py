"""Recorded-input validation of the shared FDM: force/moment residuals and short open-loop replays.

There is no second physics model here. Every load comes from ``compute_force_moment_breakdown`` and
every trajectory from ``dynamics``, with the recorded PWM, ESC voltages and reconstructed states as
inputs. Predictions pass through the same zero-phase low-pass filter as the measurements they are
compared with, so filtering cannot create or hide a lag between them.

Wind, mass, CG and inertia are inputs, never fitted here. Residuals therefore contain their errors.
"""

from dataclasses import dataclass, replace

import numpy as np

from .controls import Control
from .dynamics import dynamics
from .field_log import SurfaceCalibration, lowpass
from .force_moment import compute_force_moment_breakdown
from .inonu import replay_frame
from .rotations import euler_body_to_ned


def _frame(params, pwm, volts, surfaces=None):
    # A disarmed or shut-down lift output reads slightly above 1000 us; it maps to its own duty.
    local, control = replay_frame(params, float(pwm[2]), [float(v) for v in pwm[4:8]], [float(v) for v in volts])
    if surfaces is not None:
        de, da, dr = (float(v) for v in surfaces)
        control = replace(control, de=de, da=da, dr=dr)
    return local, control


def frame(params, flight, i, surfaces=None):
    """AircraftParams (with this frame's ESC voltages) and Control for sample ``i``."""
    return _frame(params, flight.pwm[i], flight.esc_voltage[i], None if surfaces is None else surfaces[i])


def _state(euler, velocity_ned, rates, height):
    return np.r_[0., 0., -height, euler_body_to_ned(*euler).T @ velocity_ned, euler, rates]


def state(flight, i):
    """The FDM's 12-state vector for sample ``i`` (body velocity from the NED estimate)."""
    return _state(flight.euler[i], flight.velocity_ned[i], flight.rates[i], flight.height[i])


def state_at(flight, time):
    """The FDM's 12-state vector at any time inside the span."""
    return _state(flight.euler_at(time), *(flight.interpolate(name, time) for name in ("velocity_ned", "rates", "height")))


@dataclass(frozen=True)
class LoadResiduals:
    """Body-axis accelerations (m/s^2, rad/s^2) and loads per sample.

    ``*_imu`` is measured; ``specific_force_velocity`` is the independent estimate from the
    differentiated NED velocity; ``*_model`` is predicted from the recorded inputs.
    ``moment_required`` is I*omega_dot + omega x I*omega with the profile's (unmeasured) inertia.
    """

    t: np.ndarray
    specific_force_imu: np.ndarray
    specific_force_velocity: np.ndarray
    specific_force_model: np.ndarray
    angular_acceleration_measured: np.ndarray
    angular_acceleration_model: np.ndarray
    moment_required: np.ndarray
    moment_model: np.ndarray
    aero_force: np.ndarray
    aero_moment: np.ndarray
    propulsion_force: np.ndarray
    propulsion_moment: np.ndarray
    tail_coverage: tuple            # per sample (kind, reasons), None without a tail increment


def load_residuals(params, flight, *, calibration=None, parameters=None, wind_ned=(0., 0., 0.)):
    """Predicted against measured specific force and angular acceleration for every sample.

    ``calibration`` with the log's ``parameters`` adds the recorded surface outputs; without it the
    surfaces are neutral. ``wind_ned`` is one constant scenario vector in m/s.
    """
    surfaces = None if calibration is None else calibration.angles(flight.pwm, parameters)
    count = len(flight.t)
    aero_f, aero_m, prop_f, prop_m = (np.zeros((count, 3)) for _ in range(4))
    velocity_specific = np.zeros((count, 3))
    rate_hz = 1/np.median(np.diff(flight.t))
    # Below the grid's Nyquist rate the same filter applies to both sides of the comparison.
    acceleration = np.gradient(lowpass(flight.velocity_ned, rate_hz, flight.cutoff_hz), flight.t, axis=0)
    wind = np.asarray(wind_ned, dtype=float)
    coverage = []
    for i in range(count):
        local, control = frame(params, flight, i, surfaces)
        loads = compute_force_moment_breakdown(0., state(flight, i), local, control, wind_ned=wind)
        for name in ("wing", "tail", "fuselage"):
            aero_f[i] += loads[name]["force_b"]
            aero_m[i] += loads[name]["moment_b"]
        prop_f[i], prop_m[i] = loads["propulsion"]["force_b"], loads["propulsion"]["moment_b"]
        rotation = euler_body_to_ned(*flight.euler[i])
        velocity_specific[i] = rotation.T @ (acceleration[i]-[0., 0., params.g])
        air = rotation.T @ (flight.velocity_ned[i]-wind)
        coverage.append(None if params.tail_increment is None else params.tail_increment.coverage(
            float(np.linalg.norm(air)), float(np.degrees(np.arctan2(air[2], air[0])))))
    aero_f, aero_m, prop_f, prop_m = (lowpass(v, rate_hz, flight.cutoff_hz) for v in (aero_f, aero_m, prop_f, prop_m))
    inertia, rates = np.asarray(params.inertia, dtype=float), flight.rates
    gyroscopic = np.cross(rates, rates @ inertia.T)
    moment = aero_m+prop_m
    return LoadResiduals(
        flight.t, flight.specific_force, velocity_specific, (aero_f+prop_f)/params.mass,
        flight.rate_derivative, np.linalg.solve(inertia, (moment-gyroscopic).T).T,
        flight.rate_derivative @ inertia.T+gyroscopic, moment, aero_f, aero_m, prop_f, prop_m, tuple(coverage))


def coverage_summary(coverage):
    """Fractions of samples per kind, and of held samples per reason."""
    if not coverage or coverage[0] is None:
        return {}
    kinds = {kind: sum(c[0] == kind for c in coverage)/len(coverage) for kind in ("matched", "interpolated", "held")}
    reasons = sorted({reason for c in coverage for reason in c[1]})
    return {**kinds, "held_reasons": {reason: sum(reason in c[1] for c in coverage)/len(coverage) for reason in reasons}}


def open_loop(params, flight, start, horizon, *, calibration=None, parameters=None, wind_ned=(0., 0., 0.), step=.01):
    """Integrate the shared dynamics from the state at sample ``start`` for exactly ``horizon`` seconds.

    RK4 with equal steps no longer than ``step``; each step holds the recorded inputs of its midpoint.
    The measured state is interpolated at the same end time, so a horizon that is not a multiple of the
    reconstruction grid is compared at the requested time. Returns (end time, model state, measured
    state); height is relative to the start.
    """
    first = float(flight.t[start])
    last = first+horizon
    if not horizon > 0 or last > flight.t[-1]+1e-9:
        raise ValueError("The horizon leaves the reconstructed span")
    steps = max(1, int(np.ceil(horizon/step-1e-9)))
    dt = horizon/steps
    middle = first+(np.arange(steps)+.5)*dt
    pwm, volts = flight.interpolate("pwm", middle), flight.interpolate("esc_voltage", middle)
    surfaces = None if calibration is None else calibration.angles(pwm, parameters)
    x = state(flight, start)
    altitude = x[2]
    wind = np.asarray(wind_ned, dtype=float)
    for k in range(steps):
        local, control = _frame(params, pwm[k], volts[k], None if surfaces is None else surfaces[k])
        k1 = dynamics(0., x, local, control, wind)
        k2 = dynamics(0., x+.5*dt*k1, local, control, wind)
        k3 = dynamics(0., x+.5*dt*k2, local, control, wind)
        k4 = dynamics(0., x+dt*k3, local, control, wind)
        x = x+dt/6*(k1+2*k2+2*k3+k4)
    measured = state_at(flight, min(last, float(flight.t[-1])))
    x[2] -= altitude
    measured[2] -= altitude
    return last, x, measured


__all__ = ["LoadResiduals", "SurfaceCalibration", "coverage_summary", "frame", "load_residuals", "open_loop",
           "state", "state_at"]
