"""Signed moment budget of the shared FDM for one frame, by physical source.

The terms come from the production model's own inputs (rotor samples, pusher sample, database and
control coefficients) but the lever arms are written out here, term by term, and ``check`` compares the
sum with ``compute_force_moment_breakdown``. No load is added or left out.

The FDM's "wing", "tail" and "fuselage" entries are fixed shares (65/25/10 %) of the total
aerodynamic load, not component loads. They are not used here: the database holds whole-aircraft
loads, so the aerodynamic part is split into the base table (neutral surfaces, October tail), the tail
incidence increment, each control surface and rate damping.
"""

import numpy as np

from .aero import aero_model
from .controls import Control
from .deflections import load_deflection_database_cached
from .force_moment import compute_force_moment_breakdown
from .propulsion import lift_propulsion, pusher_performance
from .rotations import euler_body_to_ned

ROTORS = ("rotor front right C5", "rotor rear right C8", "rotor rear left C6", "rotor front left C7")
COEFFICIENTS = ("cfx", "cfy", "cfz", "cmx", "cmy", "cmz")


def about(point, cg, force, free=(0., 0., 0.)):
    """Moment about ``cg`` (body axes) of a force at ``point`` plus a free moment, written out."""
    x, y, z = (float(p-c) for p, c in zip(point, cg))
    fx, fy, fz = (float(f) for f in force)
    return np.array([y*fz-z*fy+free[0], z*fx-x*fz+free[1], x*fy-y*fx+free[2]])


def moment_budget(params, state, control, wind_ned=(0., 0., 0.)):
    """{source: (force_b N, moment_b N m about the CG)} for one state and control."""
    cg = params.cg_body_xyz
    rho = params.density_at(-float(state[2]))
    budget = {}
    _, _, samples = lift_propulsion(control, params, rho)
    lift = params.lift_system
    for name, position, sign, sample in zip(ROTORS, lift.positions_body_m, lift.reaction_torque_signs, samples):
        force = np.array([0., 0., -sample["thrust_n"]])
        budget[name] = force, about(position, cg, force, (0., 0., sign*sample["torque_nm"]))
    rotation = euler_body_to_ned(*state[6:9])
    air = np.asarray(state[3:6])-rotation.T @ np.asarray(wind_ned, dtype=float)
    pusher = pusher_performance(control, params, float(air[0]), rho)
    force = np.array([pusher["thrust_n"], 0., 0.])
    system = params.pusher_system
    budget["pusher"] = force, about(system.position_body_m, cg, force,
                                    (system.reaction_torque_sign*pusher["torque_nm"], 0., 0.))

    _, _, info = aero_model(air, np.asarray(state[9:12]), control, params, rho=rho)
    ref = params.aerodb_reference
    scale = float(info["qbar"])*ref.S

    def loads(c):
        force = scale*np.array([c["cfx"], c["cfy"], c["cfz"]])
        free = scale*np.array([ref.b*c["cmx"], ref.c*c["cmy"], ref.b*c["cmz"]])
        return force, about(ref.moment_center_body_xyz, cg, force, free)
    budget["airframe, October tail"] = loads(info["coefficients"])
    speed, alpha, beta = float(info["V"]), np.degrees(float(info["alpha"])), np.degrees(float(info["beta"]))
    if params.tail_increment is not None:
        cx, cz, cm = params.tail_increment.at(speed, alpha)[0]
        budget["tail incidence increment"] = loads({**dict.fromkeys(COEFFICIENTS, 0.), "cfx": cx, "cfz": cz, "cmy": cm})
    database = load_deflection_database_cached(params.deflection_database_path, ref)
    singles = {}
    for name in ("de", "da", "dr"):
        single = Control(**{"de": 0., "da": 0., "dr": 0., "throttle": 0., name: getattr(control, name)})
        increments, _ = database.increments_at(alpha, beta, single, deflection_policy=params.control_deflection_policy,
                                               limits_deg=params.control_surface_limits_deg, velocity_m_s=speed,
                                               include_coverage=False)
        budget[{"de": "elevator", "da": "aileron", "dr": "rudder"}[name]] = loads(increments)
        singles = {key: singles.get(key, 0.)+increments[key] for key in COEFFICIENTS}
    # The control tables contain a measured elevator-rudder interaction; keep it visible.
    combined = info["measured_control_increment_coefficients"]
    budget["surface interaction"] = loads({key: combined.get(key, 0.)-singles[key] for key in COEFFICIENTS})
    rate = info["provisional_increment_coefficients"]
    budget["rate damping"] = (scale*np.array([rate["CX"], rate["CY"], rate["CZ"]]),
                              scale*np.array([ref.b*rate["Cl"], ref.c*rate["Cm"], ref.b*rate["Cn"]]))
    return budget


def check(params, state, control, wind_ned=(0., 0., 0.)):
    """Largest difference (N or N m) between the budget's sum and the production model."""
    budget = moment_budget(params, state, control, wind_ned)
    total = compute_force_moment_breakdown(0., np.asarray(state, dtype=float), params, control,
                                           wind_ned=np.asarray(wind_ned, dtype=float))
    force = total["total"]["force_b"]-total["gravity"]["force_b"]
    return float(max(np.abs(sum(f for f, _ in budget.values())-force).max(),
                     np.abs(sum(m for _, m in budget.values())-total["total"]["moment_b"]).max()))
