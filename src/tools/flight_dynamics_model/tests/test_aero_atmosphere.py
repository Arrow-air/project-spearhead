"""Aerodynamic loads in different air: one dynamic pressure, fixed CFD references, true airspeed."""

from dataclasses import replace

import numpy as np
import pytest

from spearhead.aero import aero_loads, aero_model
from spearhead.aircraft import load_aircraft_config
from spearhead.atmosphere import SEA_LEVEL_DENSITY, Atmosphere, equivalent_airspeed
from spearhead.controls import Control
from spearhead.force_moment import compute_force_moment_breakdown
from spearhead.params import with_atmosphere

NEUTRAL = Control(0, 0, 0, 0)
CONTROLS = {"neutral": NEUTRAL, "elevator": Control(np.deg2rad(-8), 0, 0, 0), "aileron": Control(0, np.deg2rad(6), 0, 0),
            "rudder": Control(0, 0, np.deg2rad(7), 0), "all": Control(np.deg2rad(-8), np.deg2rad(6), np.deg2rad(7), 0)}
DENSITIES = (.77, 1.0008, 1.021, 1.0981, 1.14, 1.225, 1.39)


def _params(**changes):
    """The default aircraft at one fixed density (1.021 kg/m^3) unless a test selects the air."""
    return replace(load_aircraft_config("pt15_190kv"), **{"atmosphere": None, "rho": 1.021, "control_deflection_policy": "linear",
                                                          "control_surface_limits_deg": (30., 30., 30.), **changes})


def _air(speed, alpha=2., beta=0.):
    a, b = np.deg2rad([alpha, beta])
    return speed*np.array([np.cos(a)*np.cos(b), np.sin(b), np.sin(a)*np.cos(b)])


def _loads(params, rho, speed=22., alpha=2., beta=0., rates=(0, 0, 0), control=NEUTRAL):
    force, moment, info = aero_model(_air(speed, alpha, beta), np.array(rates, dtype=float), control, params, rho=rho)
    return np.r_[force, moment], info


@pytest.mark.parametrize("rho,qbar,fx,fz,my", [(1.021, 247.082, -13.4242, -211.3063, -2.72966),
                                               (1.140, 275.880, -14.9888, -235.9346, -3.04781)])
def test_independently_reviewed_values(rho, qbar, fx, fz, my):
    loads, info = _loads(_params(), rho)
    assert info["qbar"] == pytest.approx(qbar, abs=5e-4)
    assert (loads[0], loads[2], loads[4]) == pytest.approx((fx, fz, my), abs=6e-5)


@pytest.mark.parametrize("name", CONTROLS)
def test_all_six_components_scale_with_density_at_fixed_true_airspeed(name):
    params, control = _params(), CONTROLS[name]
    reference, _ = _loads(params, 1.021, beta=4., rates=(.3, -.2, .15), control=control)
    assert np.all(abs(reference) > 1e-3)   # every component is exercised
    for rho in DENSITIES:
        loads, info = _loads(params, rho, beta=4., rates=(.3, -.2, .15), control=control)
        np.testing.assert_allclose(loads, reference*rho/1.021, rtol=1e-12)
        assert info["qbar"] == pytest.approx(.5*rho*22**2)


@pytest.mark.parametrize("name", ("elevator", "aileron", "rudder"))
def test_control_increments_scale_once_and_transfer_to_the_cg(name):
    cg = np.array([-.04, 0, .065])
    at_cg, at_origin = _params(cg_body_xyz=cg), _params(cg_body_xyz=np.zeros(3))
    increments = []
    for rho in DENSITIES:
        delta, origin = (_loads(p, rho, beta=2., control=CONTROLS[name])[0]-_loads(p, rho, beta=2.)[0] for p in (at_cg, at_origin))
        np.testing.assert_allclose(delta[:3], origin[:3], atol=1e-12)
        np.testing.assert_allclose(delta[3:], origin[3:]-np.cross(cg, origin[:3]), atol=1e-10)
        increments.append(delta/rho)
    np.testing.assert_allclose(increments, np.broadcast_to(increments[0], (len(DENSITIES), 6)), rtol=1e-9, atol=1e-11)


def test_cfd_reference_never_follows_the_flight_density():
    params = _params()
    ref = params.aerodb_reference
    assert (ref.rho, ref.V_ref, ref.S, ref.b, ref.c) == (1.092, 25., 1.805, 3.95, .457)
    for air in (Atmosphere(0.), Atmosphere(3000., 45.)):
        flown = with_atmosphere(params, air)
        assert flown.aerodb_reference is ref and flown.tail_increment is params.tail_increment
        # The coefficients are the same objects' values in any air.
        for key, value in _loads(flown, None)[1]["body_coefficients_with_controls"].items():
            assert value == _loads(params, None)[1]["body_coefficients_with_controls"][key]


def test_equal_equivalent_airspeed_gives_equal_static_loads():
    """At one EAS the dynamic pressure is equal; only the speed-dependent lookups may differ."""
    eas = 21.
    base = _params(tail_increment=None)
    results = {}
    for rho in DENSITIES:
        tas = eas*np.sqrt(SEA_LEVEL_DENSITY/rho)
        assert equivalent_airspeed(tas, rho) == pytest.approx(eas)
        results[rho], _ = _loads(base, rho, speed=tas, beta=3.)
    for loads in results.values():
        np.testing.assert_allclose(loads, results[1.225], rtol=1e-9)
    # Tail increment and control tables are looked up at true airspeed. Separate that effect:
    # with the coefficients of one speed, the loads follow dynamic pressure alone.
    params = _params()
    for rho in (1.0008, 1.14):
        tas = eas*np.sqrt(SEA_LEVEL_DENSITY/rho)
        loads, info = _loads(params, rho, speed=tas, control=CONTROLS["elevator"])
        c, ref = info["body_coefficients_with_controls"], params.aerodb_reference
        q = .5*SEA_LEVEL_DENSITY*eas**2
        np.testing.assert_allclose(loads[:3], q*ref.S*np.array([c["cfx"], c["cfy"], c["cfz"]]), rtol=1e-9, atol=1e-9)


@pytest.mark.parametrize("rho", DENSITIES)
def test_no_air_velocity_no_aerodynamic_load(rho):
    loads, _ = _loads(_params(), rho, speed=0., rates=(.5, .5, .5), control=CONTROLS["all"])
    np.testing.assert_array_equal(loads, 0)


def test_aerodynamics_use_air_velocity_not_ground_speed():
    params = with_atmosphere(_params(), Atmosphere(1125., 35.))
    state = np.zeros(12)
    state[2], state[3], state[7] = -100., 25., 0.
    still = compute_force_moment_breakdown(0, state, params, NEUTRAL)["wing"]["force_b"]
    state[3] = 33.   # same air velocity with an 8 m/s tailwind
    tailwind = compute_force_moment_breakdown(0, state, params, NEUTRAL, wind_ned=np.array([8., 0, 0]))["wing"]["force_b"]
    np.testing.assert_allclose(tailwind, still, rtol=1e-12)


def test_state_altitude_sets_the_density_once():
    air = Atmosphere(1125., 35.)
    params = with_atmosphere(_params(), air)
    state = np.zeros(12)
    state[3:6] = _air(22.)
    for height in (0., 80., 1000.):
        state[2] = -height
        breakdown = compute_force_moment_breakdown(0, state, params, NEUTRAL)
        total = sum(breakdown[k]["force_b"] for k in ("wing", "tail", "fuselage"))
        np.testing.assert_allclose(total, _loads(params, air.density(height))[0][:3], rtol=1e-12)
    # Without an atmosphere the profile density applies at every height, as before.
    fixed = _params()
    assert fixed.atmosphere is None and fixed.density_at(0.) == fixed.density_at(5000.) == fixed.rho


def test_interpreted_and_report_paths_agree():
    params = _params()
    for rho in DENSITIES:
        full, _ = _loads(params, rho, beta=3., rates=(.1, .2, .3), control=CONTROLS["all"])
        force, moment = aero_loads(_air(22., 2., 3.), np.array([.1, .2, .3]), CONTROLS["all"], params, rho)
        np.testing.assert_array_equal(np.r_[force, moment], full)


def test_simultaneous_atmospheres_do_not_interfere():
    base = _params()
    low, high = with_atmosphere(base, Atmosphere(0.)), with_atmosphere(base, Atmosphere(2000.))
    alone = [_loads(p, p.rho)[0] for p in (low, high)]
    for _ in range(3):
        for params, expected in zip((low, high), alone):
            np.testing.assert_array_equal(_loads(params, params.rho)[0], expected)
    assert base.atmosphere is None and base.rho == 1.021
