"""Centralized body-frame force and moment computation."""

import numpy as np

from .aero import aero_loads
from .controls import ControlInput, control_at
from .params import AircraftParams
from .propulsion import LiftLoads, propulsion_loads
from .rotations import euler_body_to_ned

COMPONENTS = ("wing", "tail", "fuselage", "propulsion", "gravity", "total")


def _entry(force_b: np.ndarray, moment_b: np.ndarray) -> dict[str, np.ndarray]:
    return {
        "force_b": np.asarray(force_b, dtype=float),
        "moment_b": np.asarray(moment_b, dtype=float),
    }


# Fixed shares of the total aerodynamic load: wing 65 %, tail 25 %, fuselage the remaining 10 %.
# They are bookkeeping, NOT calculated component loads. The same shares apply to every force and
# moment component at every speed, angle and surface deflection, so the "tail" entry does not follow
# the elevator or the tail incidence, and its moment is not the tail force times its arm. Only the sum
# of the three entries has physical meaning.
WING_FRACTION = 0.65
TAIL_FRACTION = 0.25


def _split(aero):
    wing = [WING_FRACTION * value for value in aero]
    tail = [TAIL_FRACTION * value for value in aero]
    # Residual assignment keeps wing + tail + fuselage exactly equal to the
    # current total placeholder aerodynamic force and moment.
    fuselage = [value - w - s for value, w, s in zip(aero, wing, tail)]
    return wing, tail, fuselage


def _placeholder_aero_component_split(
    F_aero_b: np.ndarray,
    M_aero_b: np.ndarray,
) -> dict[str, dict[str, np.ndarray]]:
    """Split total placeholder aero loads into bookkeeping components.

    Not component physics: see WING_FRACTION. Never read one entry as the load on that part.
    The interface stays until the database provides real wing, tail and fuselage loads.
    """
    forces = _split(np.asarray(F_aero_b, dtype=float).tolist())
    moments = _split(np.asarray(M_aero_b, dtype=float).tolist())
    return {name: _entry(force, moment) for name, force, moment in zip(("wing", "tail", "fuselage"), forces, moments)}


def _component_loads(t, x, params, control_override=None, wind_ned=None, lift_loads=None, rotation=None):
    """Aerodynamic, propulsion and gravity loads (body axes, about the CG) as float lists.

    The single implementation behind compute_force_moment_breakdown and
    force_moment_totals. ``rotation`` is the body-to-NED DCM of ``x`` if the caller
    already has it.
    """
    v_b = x[3:6]
    omega_b = x[9:12]
    if rotation is None:
        rotation = euler_body_to_ned(*x[6:9])
    v_air_b = v_b if wind_ned is None else v_b - rotation.T @ np.asarray(wind_ned, dtype=float)
    control = control_at(t, control_override)
    rho = params.rho if params.atmosphere is None else params.atmosphere.density(-float(x[2]))
    aero_force, aero_moment = aero_loads(v_air_b, omega_b, control, params, rho)
    prop_force, prop_moment = propulsion_loads(control, params, axial_speed_m_s=float(v_air_b[0]),
                                               lift_loads=lift_loads, rho=rho)
    gravity = (rotation.T @ np.array([0.0, 0.0, params.mass * params.g])).tolist()
    return aero_force, aero_moment, prop_force, prop_moment, gravity


def _totals(aero_force, aero_moment, prop_force, prop_moment, gravity):
    """Component sum in COMPONENTS order, starting from zero, as numpy summed it."""
    force = [0., 0., 0.]
    for component in (*_split(aero_force), prop_force, gravity):
        force = [a + b for a, b in zip(force, component)]
    moment = [0., 0., 0.]
    for component in (*_split(aero_moment), prop_moment, (0., 0., 0.)):
        moment = [a + b for a, b in zip(moment, component)]
    return force, moment


def force_moment_totals(t, x, params, control_override=None, wind_ned=None, lift_loads=None, rotation=None):
    """Total body-frame force and moment and the gravity force, as float lists.

    Equal to compute_force_moment_breakdown's "total" and "gravity" entries, without
    building the per-component report; the integrator calls this in every RK4 stage.
    """
    loads = _component_loads(t, x, params, control_override, wind_ned, lift_loads, rotation)
    force, moment = _totals(*loads)
    return force, moment, loads[4]


def compute_force_moment_breakdown(
    t: float,
    x: np.ndarray,
    params: AircraftParams,
    control_override: ControlInput | None = None,
    wind_ned: np.ndarray | None = None,
    lift_loads: LiftLoads | None = None,
) -> dict[str, dict[str, np.ndarray]]:
    """Return body-frame force and moment contributions about the CG.

    Forces are in N, moments are in N*m, and all vectors are expressed in the
    aircraft body frame. ``wind_ned`` (m/s, NED) makes aerodynamic and pusher
    loads use the air-relative velocity; the state keeps the inertial velocity.
    ``lift_loads`` reuses the lift rotor loads of the current physics frame.
    """
    loads = _component_loads(t, x, params, control_override, wind_ned, lift_loads)
    aero_force, aero_moment, prop_force, prop_moment, gravity = loads
    breakdown = {name: _entry(force, moment)
                 for name, force, moment in zip(("wing", "tail", "fuselage"), _split(aero_force), _split(aero_moment))}
    breakdown["propulsion"] = _entry(prop_force, prop_moment)
    breakdown["gravity"] = _entry(gravity, np.zeros(3))
    breakdown["total"] = _entry(*_totals(*loads))
    return breakdown


def compute_force_moment_history(
    t: np.ndarray,
    y: np.ndarray,
    params: AircraftParams,
    control_override: ControlInput | None = None,
) -> dict[str, np.ndarray | dict[str, np.ndarray]]:
    """Compute force and moment histories for each saved simulation point."""
    t = np.asarray(t)
    y = np.asarray(y)
    if y.shape[0] != 12:
        raise ValueError("Expected y with shape (12, N)")
    if y.shape[1] != t.size:
        raise ValueError("Expected t length to match y.shape[1]")

    history: dict[str, np.ndarray | dict[str, np.ndarray]] = {"time": t.copy()}
    for component in COMPONENTS:
        history[component] = {
            "force_b": np.zeros((t.size, 3)),
            "moment_b": np.zeros((t.size, 3)),
        }

    for i, ti in enumerate(t):
        breakdown = compute_force_moment_breakdown(
            float(ti),
            y[:, i],
            params,
            control_override=control_override,
        )
        for component in COMPONENTS:
            component_history = history[component]
            component_history["force_b"][i, :] = breakdown[component]["force_b"]
            component_history["moment_b"][i, :] = breakdown[component]["moment_b"]

    return history
