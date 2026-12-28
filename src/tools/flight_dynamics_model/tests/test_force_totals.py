"""The integrator's float-list loads must equal the public array functions bit for bit."""

from dataclasses import replace

import numpy as np
import pytest

from spearhead.aero import aero_loads, aero_model
from spearhead.aircraft import load_aircraft_config
from spearhead.controls import Control
from spearhead.dynamics import dynamics
from spearhead.force_moment import compute_force_moment_breakdown, force_moment_totals
from spearhead.propulsion import LiftLoads, hover_trim_control, propulsion_loads, propulsion_model
from spearhead.rotations import body_rates_to_euler_rates, euler_body_to_ned, euler_frame


def same(a, b):
    return np.asarray(a, dtype=float).tobytes() == np.asarray(b, dtype=float).tobytes()


def cases(params, count, seed):
    rng = np.random.default_rng(seed)
    lift = params.lift_system is not None and params.lift_system.performance_path is not None
    trim = hover_trim_control(params) if lift else Control(0, 0, 0, .5)
    for _ in range(count):
        control = replace(trim, de=float(rng.uniform(-.5, .5)), da=float(rng.uniform(-.5, .5)),
                          dr=float(rng.uniform(-.5, .5)), throttle=float(rng.uniform(0, 1)))
        if lift:
            control = replace(control, lift_motor_throttles=tuple(rng.uniform(0, 1, 4).tolist()))
        x = np.r_[0., 0., -50., rng.uniform(-2, 28), rng.uniform(-4, 4), rng.uniform(-4, 6),
                  rng.uniform(-.6, .6, 2), rng.uniform(-3, 3), rng.uniform(-1, 1, 3)]
        wind = None if rng.uniform() < .5 else rng.uniform(-8, 8, 3)
        yield control, x, wind


@pytest.mark.parametrize("profile", ["pt15", "pt1_as_built", "reference_design"])
def test_totals_and_components_match_the_breakdown(profile):
    params = load_aircraft_config(profile)
    for control, x, wind in cases(params, 150, seed=1):
        breakdown = compute_force_moment_breakdown(0., x, params, control, wind_ned=wind)
        force, moment, gravity = force_moment_totals(0., x, params, control, wind_ned=wind)
        assert same(force, breakdown["total"]["force_b"]) and same(moment, breakdown["total"]["moment_b"])
        assert same(gravity, breakdown["gravity"]["force_b"])
        rotation = euler_body_to_ned(*x[6:9])
        assert force_moment_totals(0., x, params, control, wind_ned=wind, rotation=rotation)[0] == force
        v_air = x[3:6] if wind is None else x[3:6] - rotation.T @ wind
        f, m, _ = aero_model(v_air, x[9:12], control, params, include_info=True)
        fl, ml = aero_loads(v_air, x[9:12], control, params)
        assert same(f, fl) and same(m, ml)
        fq, mq, _ = aero_model(v_air, x[9:12], control, params, include_info=False)
        assert same(fq, fl) and same(mq, ml)
        pf, pm = propulsion_model(control, params, float(v_air[0]))
        lf, lm = propulsion_loads(control, params, float(v_air[0]))
        assert same(pf, lf) and same(pm, lm)
        if control.lift_motor_throttles is not None:
            loads = LiftLoads.evaluate(control, params)
            assert propulsion_loads(control, params, float(v_air[0]), loads) == (lf, lm)


def test_dcm_and_euler_rates_match_their_wrappers():
    rng = np.random.default_rng(2)
    for _ in range(2000):
        phi, theta, psi = rng.uniform(-1.4, 1.4, 3)
        omega = rng.uniform(-2, 2, 3)
        rotation, trig = euler_frame(phi, theta, psi)
        assert same(rotation, euler_body_to_ned(phi, theta, psi))
        assert same(body_rates_to_euler_rates(phi, theta, omega), body_rates_to_euler_rates(phi, theta, omega.tolist()))


def test_dynamics_is_finite_and_uses_the_totals():
    params = load_aircraft_config("pt15")
    for control, x, wind in cases(params, 50, seed=3):
        x_dot = dynamics(0., x, params, control, wind_ned=wind)
        force, moment, _ = force_moment_totals(0., x, params, control, wind_ned=wind)
        assert x_dot.shape == (12,) and np.isfinite(x_dot).all()
        omega, v = x[9:12], x[3:6]
        assert same(x_dot[3:6], np.array(force) / params.mass - np.cross(omega, v))
        assert same(x_dot[9:12], np.linalg.solve(params.inertia, np.array(moment) - np.cross(omega, params.inertia @ omega)))
