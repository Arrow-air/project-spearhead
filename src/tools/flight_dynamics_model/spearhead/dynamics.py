"""Nonlinear 6-DOF rigid-body dynamics."""

import numpy as np

from ._fastmath import cross3
from .controls import ControlInput
from .force_moment import force_moment_totals
from .params import AircraftParams
from .propulsion import LiftLoads
from .rotations import euler_frame, euler_rates


def dynamics(
    t: float,
    x: np.ndarray,
    params: AircraftParams,
    control_override: ControlInput | None = None,
    wind_ned: np.ndarray | None = None,
    lift_loads: LiftLoads | None = None,
) -> np.ndarray:
    """Return the state derivative for the 12-state nonlinear aircraft model.

    ``lift_loads`` reuses the lift rotor loads of the current physics frame.
    """
    v_b = x[3:6]
    phi, theta, psi = x[6:9]
    omega_b = x[9:12]

    R_body_to_ned, trig = euler_frame(phi, theta, psi)
    F_total_b, M_total_b, _ = force_moment_totals(t, x, params, control_override=control_override,
                                                  wind_ned=wind_ned, lift_loads=lift_loads, rotation=R_body_to_ned)

    u, v, w = v_b.tolist()
    p, q, r = omega_b.tolist()
    mass = params.mass
    # F/m - omega x v, elementwise as numpy evaluated it.
    v_dot_b = [F_total_b[0] / mass - (q*w - r*v), F_total_b[1] / mass - (r*u - p*w),
               F_total_b[2] / mass - (p*v - q*u)]
    omega_dot_b = np.linalg.solve(
        params.inertia,
        np.array(M_total_b) - cross3(omega_b, params.inertia @ omega_b),
    )
    pos_dot_ned = R_body_to_ned @ v_b
    euler_dot = euler_rates(p, q, r, theta, trig)

    return np.array([*pos_dot_ned.tolist(), *v_dot_b, *euler_dot, *omega_dot_b.tolist()])
