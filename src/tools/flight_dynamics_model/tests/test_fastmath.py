"""The physics-step fast paths must give results identical to numpy/scipy."""

import random

import numpy as np
import pytest

from spearhead._fastmath import clip_scalar, cross3
from spearhead.aircraft import load_aircraft_config
from spearhead.aerodb import load_aerodynamic_database
from spearhead.propulsion import CURVE_FIELDS, load_static_performance

rng = random.Random(7)


def test_cross3_matches_numpy_bit_for_bit():
    for _ in range(20000):
        a = np.array([rng.uniform(-50, 50) for _ in range(3)])
        b = [rng.uniform(-500, 500) for _ in range(3)]
        assert np.array_equal(cross3(a, b), np.cross(a, b))
    assert np.array_equal(cross3([1, 2, 3], np.array([0.5, -1.0, 2.0])), np.cross([1, 2, 3], [0.5, -1.0, 2.0]))
    with pytest.raises(ValueError):
        cross3([1.0, 2.0], [1.0, 2.0, 3.0])


def test_clip_scalar_matches_numpy():
    for value in [-2.0, -1.0, -0.0, 0.0, 0.3, 1.0, 7.5, np.float64(0.25), float("inf"), float("-inf")]:
        assert clip_scalar(value, -1.0, 1.0) == float(np.clip(value, -1.0, 1.0))
        assert clip_scalar(value, 0, 1) == float(np.clip(value, 0, 1))
    assert np.isnan(clip_scalar(float("nan"), 0.0, 1.0))


def _profile_database(name="pt15"):
    params = load_aircraft_config(name, aerodynamics="tail_update_2026_10_07")
    return load_aerodynamic_database(params.aero_database_path, params.aerodb_reference)


def test_aerodb_fast_path_matches_regular_grid_interpolator():
    database = _profile_database()
    alphas, betas = database.alpha_grid_deg, database.beta_grid_deg
    points = [(a, b) for a in alphas[::3] for b in betas[::3]]
    points += [(rng.uniform(alphas[0], alphas[-1]), rng.uniform(betas[0], betas[-1])) for _ in range(2000)]
    points += [(alphas[0], betas[0]), (alphas[-1], betas[-1])]
    for alpha, beta in points:
        expected = {column: float(interpolator(np.array([[alpha, beta]]))[0])
                    for column, interpolator in database._interpolators.items()}
        assert database.coefficients_at(alpha, beta) == expected
    with pytest.raises(ValueError, match="outside alpha/beta bounds"):
        database.coefficients_at(alphas[-1] + 1.0, 0.0)
    with pytest.raises(ValueError, match="outside alpha/beta bounds"):
        database.coefficients_at(float("nan"), 0.0)


def test_lift_curve_lookup_matches_numpy_interp():
    params = load_aircraft_config("pt15", aerodynamics="tail_update_2026_10_07")
    curve = load_static_performance(params.lift_system.performance_path)

    def reference(voltage_v, throttle):
        throttle = float(np.clip(throttle, 0.0, 1.0))
        samples = np.array([[np.interp(throttle, curve.throttles, values[:, column])
                             for column in range(len(CURVE_FIELDS))] for values in curve.values])
        return {field: float(np.interp(voltage_v, curve.voltages, samples[:, column]))
                for column, field in enumerate(CURVE_FIELDS)}

    voltages, throttles = curve.voltages, curve.throttles
    cases = [(float(v), float(t)) for v in voltages for t in throttles]
    cases += [(rng.uniform(voltages[0], voltages[-1]), rng.uniform(-0.1, 1.1)) for _ in range(3000)]
    for voltage_v, throttle in cases:
        assert curve.lookup(voltage_v, throttle) == reference(voltage_v, throttle)
