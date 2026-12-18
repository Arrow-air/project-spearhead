"""The physics-step fast paths must give the same results as numpy/scipy.

On x86-64 (the hosted server, CI and Docker) the results are bit-for-bit
identical. Other platforms' numpy/scipy builds (e.g. Apple Silicon) round
differently; there the lookups must agree to 1e-12 relative or 1e-14 absolute.
Measured on Apple Silicon: at most 4.4e-16 absolute difference over 68,676
aerodynamic coefficients (near-zero values differ by up to 51 ulp, so an ulp
tolerance does not fit).
"""

import platform
import random

import numpy as np
import pytest

from spearhead._fastmath import clip_scalar, cross3
from spearhead.aircraft import load_aircraft_config
from spearhead.aerodb import load_aerodynamic_database
from spearhead.propulsion import CURVE_FIELDS, load_static_performance

rng = random.Random(7)
BIT_EXACT = platform.machine().lower() in ("x86_64", "amd64")


def assert_same(actual, expected):
    assert actual.keys() == expected.keys()
    if BIT_EXACT:
        assert actual == expected
    else:
        np.testing.assert_allclose(list(actual.values()), list(expected.values()), rtol=1e-12, atol=1e-14)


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
        assert_same(database.coefficients_at(alpha, beta), expected)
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
        assert_same(curve.lookup(voltage_v, throttle), reference(voltage_v, throttle))


def test_lift_lookup_many_matches_single_lookups():
    params = load_aircraft_config("pt15", aerodynamics="tail_update_2026_10_07")
    curve = load_static_performance(params.lift_system.performance_path)
    for _ in range(2000):
        voltage_v = rng.uniform(curve.voltages[0], curve.voltages[-1])
        throttles = [rng.uniform(-0.1, 1.1) for _ in range(4)]
        assert curve.lookup_many(voltage_v, throttles) == [curve.lookup(voltage_v, t) for t in throttles]
    with pytest.raises(ValueError, match="outside the curve range"):
        curve.lookup_many(curve.voltages[-1] + 1.0, [0.5])
    with pytest.raises(ValueError, match="must be finite"):
        curve.lookup_many(curve.voltages[0], [0.5, float("nan")])


def test_frozen_data_files_load_once_only_inside_the_block(tmp_path):
    from spearhead._paths import frozen_data_files

    source = load_aircraft_config("pt15", aerodynamics="tail_update_2026_10_07").lift_system.performance_path
    path = tmp_path / "curve.csv"
    text = open(source).read()
    path.write_text(text)
    first = load_static_performance(path)
    with frozen_data_files():
        inside = load_static_performance(path)
        path.write_text(text + "\n")  # Size changes: a normal call would reload.
        assert load_static_performance(path) is inside
    assert load_static_performance(path) is not first  # Outside the block the file is checked again.


def test_servo_packet_decode_unchanged():
    import struct
    from spearhead.sitl.protocol import ServoFrame

    packet = struct.pack("<HHI16H", 18458, 400, 7, *([1500]*8 + [0]*8))
    assert ServoFrame.decode(packet) == ServoFrame(400, 7, tuple([1500]*8 + [0]*8))
    long_packet = struct.pack("<HHI32H", 29569, 200, 1, *([1000]*32))
    assert ServoFrame.decode(long_packet).count == 1
    for bad in (struct.pack("<HHI16H", 1, 400, 7, *([1500]*16)), struct.pack("<HHI16H", 18458, 400, 7, *([700]*16)), b"x"*10):
        with pytest.raises(ValueError):
            ServoFrame.decode(bad)
