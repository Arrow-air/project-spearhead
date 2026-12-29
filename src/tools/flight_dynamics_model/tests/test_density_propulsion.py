"""Lift and pusher propulsion in different air: equilibrium, not multipliers, and applied once."""

from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest

from spearhead import lift_motor
from spearhead.aircraft import load_aircraft_config
from spearhead.atmosphere import ELEVATION_RANGE_M, TEMPERATURE_RANGE_C, Atmosphere
from spearhead.controls import Control
from spearhead.lift_motor import DENSITIES, THROTTLES, VOLTAGES, load_density_performance, model_from_fit, operating_point
from spearhead.params import with_atmosphere
from spearhead.propulsion import (LiftLoads, hover_collective, hover_trim_control, lift_curve, lift_propulsion,
                                  load_static_performance, propulsion_loads, pusher_performance)

DATA = Path(__file__).resolve().parents[1]/"data/propulsion"
FIT = DATA/"mad_v8013_150_fluxer26_fit.json"
FIELDS = ("thrust_n", "current_a", "power_w", "rpm", "torque_nm")


def _params(elevation=1125., temperature=None):
    return with_atmosphere(load_aircraft_config("pt15_190kv"), Atmosphere(elevation, temperature))


@pytest.mark.parametrize("rho,name", [(1.021, "rho1021"), (1.140, "rho1140")])
def test_density_model_reproduces_both_reference_tables(rho, name):
    table = load_static_performance(DATA/f"mad_v8013_150_fluxer26_{name}.csv")
    curve = load_density_performance(FIT).at(rho)
    for voltage in VOLTAGES:
        for throttle in (*THROTTLES, .07, .333, .612, .877):
            a, b = curve.lookup(voltage, throttle), table.lookup(voltage, throttle)
            for key in FIELDS:   # the tables are rounded to 3-4 decimals: 5e-4 of a small torque
                assert a[key] == pytest.approx(b[key], rel=6e-4), (voltage, throttle, key)


def test_density_interpolation_error_is_bounded():
    model, table = model_from_fit(FIT), load_density_performance(FIT)
    worst = 0.
    for rho in np.arange(DENSITIES[0]+.025, DENSITIES[-1], .05):
        for voltage in (36., 44.4, 50.4):
            for throttle in THROTTLES:
                exact, value = operating_point(model, voltage, throttle, rho), table.at(rho).lookup(voltage, throttle)
                worst = max(worst, *(abs(value[key]/exact[key]-1) for key in FIELDS))
    assert worst < 6e-4


def test_supported_airfields_stay_inside_the_density_grid():
    thin = Atmosphere(ELEVATION_RANGE_M[1], TEMPERATURE_RANGE_C[1])
    dense = Atmosphere(ELEVATION_RANGE_M[0], TEMPERATURE_RANGE_C[0])
    assert DENSITIES[0] < thin.density(3000.) and dense.density(0.) < DENSITIES[-1]
    table = load_density_performance(FIT)
    for rho in (DENSITIES[0], DENSITIES[-1]):
        table.at(rho).lookup(44.4, .6)
    for rho in (DENSITIES[0]-1e-6, DENSITIES[-1]+1e-6, float("nan")):
        with pytest.raises(ValueError, match="outside the lift model range"):
            table.at(rho)


def test_lookup_refuses_what_the_bench_curve_refuses():
    curve = load_density_performance(FIT).at(1.1)
    for voltage in (35.9, 50.5, float("nan")):
        with pytest.raises(ValueError, match="outside the curve range"):
            curve.lookup(voltage, .5)
    with pytest.raises(ValueError, match="finite"):
        curve.lookup(44.4, float("nan"))
    assert curve.lookup(44.4, 0.) == dict.fromkeys(FIELDS, 0.) and curve.lookup(44.4, 1.2) == curve.lookup(44.4, 1.)


def test_thinner_air_moves_the_equilibrium_not_just_the_thrust():
    model = model_from_fit(FIT)
    dense, thin = operating_point(model, 44.4, .7, 1.225), operating_point(model, 44.4, .7, .9)
    assert thin["rpm"] > dense["rpm"] and thin["torque_nm"] < dense["torque_nm"] and thin["current_a"] < dense["current_a"]
    ratio = thin["thrust_n"]/dense["thrust_n"]
    assert .9/1.225 < ratio < 1        # less thrust, but not in proportion to the density
    assert ratio == pytest.approx(.9/1.225*(thin["rpm"]/dense["rpm"])**2, rel=.02)


def test_density_enters_the_lift_loads_once():
    params, control = _params(), Control(0, 0, 0, 0, lift_motor_throttles=(.6, .65, .7, .62))
    for rho in (.8, 1.0981, 1.3):
        force, moment, samples = lift_propulsion(control, params, rho)
        model = model_from_fit(FIT)
        expected = [operating_point(model, 44.4, u, rho) for u in control.lift_motor_throttles]
        assert -force[2] == pytest.approx(sum(p["thrust_n"] for p in expected), rel=1e-2)   # .05 throttle grid
        loads = LiftLoads.evaluate(control, params, rho)
        np.testing.assert_array_equal(loads.force_b, force)
        np.testing.assert_array_equal(loads.moment_b, moment)
        assert [dict(s) for s in loads.samples] == samples


def test_hover_equilibrium_follows_the_air():
    throttles, rpms = [], []
    for air in ((0., None), (1125., None), (1125., 35.), (3000., 45.)):
        params = _params(*air)
        control = hover_trim_control(params)
        force, moment, samples = lift_propulsion(control, params)
        assert -force[2] == pytest.approx(params.mass*params.g, abs=1e-5)
        np.testing.assert_allclose(moment, 0, atol=1e-5)
        throttles.append(hover_collective(params)); rpms.append(np.mean([s["rpm"] for s in samples]))
        # Same thrust in thinner air: RPM rises as 1/sqrt(rho), apart from the small Ct slope.
        assert rpms[-1]/rpms[0] == pytest.approx(np.sqrt(1.225/params.rho), rel=.02)
    assert throttles == sorted(throttles) and rpms == sorted(rpms)
    # Higher above the same field needs more throttle.
    params = _params()
    assert hover_collective(params, params.density_at(1000.)) > hover_collective(params)


def test_a_fixed_density_curve_cannot_fly_in_an_atmosphere():
    november = replace(load_aircraft_config("pt15"), atmosphere=Atmosphere(1125.))
    with pytest.raises(ValueError, match="one air density only"):
        lift_curve(november)
    with pytest.raises(ValueError, match="not both"):
        replace(november.lift_system, performance_model_path=FIT)


def test_pusher_uses_the_given_density_once():
    params, full = _params(), Control(0, 0, 0, 1.)
    static = [pusher_performance(full, params, 0., rho) for rho in (.8, 1., 1.2)]
    assert static == sorted(static, key=lambda s: s["thrust_n"]) and static[0]["rpm"] > static[-1]["rpm"]
    for sample, rho in zip(static, (.8, 1., 1.2)):
        assert sample["thrust_n"]/sample["rpm"]**2/rho == pytest.approx(static[1]["thrust_n"]/static[1]["rpm"]**2, rel=.02)
    force, _ = propulsion_loads(full, params, 0., rho=.8)
    assert force[0] == static[0]["thrust_n"]


def test_density_change_within_one_frame_is_negligible():
    for air in (Atmosphere(0., -20.), Atmosphere(3000., 45.)):
        assert abs(air.density(80.+.005*20)/air.density(80.)-1) < 2e-5   # 5 ms at 20 m/s vertical speed


def test_tables_do_not_grow_with_visitors_atmospheres():
    load_density_performance(FIT)
    before = lift_motor._load.cache_info().currsize
    for elevation in np.linspace(0, 3000, 40):
        for temperature in (-20., 3.7, 45.):
            params = _params(float(elevation), temperature)
            hover_collective(params, params.density_at(50.))
    assert lift_motor._load.cache_info().currsize == before and lift_motor._load.cache_info().maxsize == 4
