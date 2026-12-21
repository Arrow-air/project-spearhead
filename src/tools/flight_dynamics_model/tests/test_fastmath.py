"""The physics-step fast paths must give the same results as numpy/scipy.

Where the installed numpy is compiled without floating-point contraction (the Linux
wheels, x86-64 and aarch64: the hosted server, CI and Docker) the results are bit-for-bit
identical. A contracting build (the macOS arm64 wheels fuse ``a*b + c``, see
tests/_arithmetic.py) rounds differently; there the lookups must agree to 1e-12 relative
or 1e-14 absolute. Measured on Apple Silicon: at most 4.4e-16 absolute difference over
68,676 aerodynamic coefficients (near-zero values differ by up to 51 ulp, so an ulp
tolerance does not fit). The build is recognized from probe results, not the platform name.
"""

import math
import random

import numpy as np
import pytest

from _arithmetic import BRENTQ_REGRESSION, EPS, MACOS_ARM64, brentq_c, numpy_interp_contracted, scipy_brentq_fused
from spearhead._fastmath import clip_scalar, cross3
from spearhead.aircraft import load_aircraft_config
from spearhead.aerodb import load_aerodynamic_database
from spearhead.propulsion import CURVE_FIELDS, load_static_performance

rng = random.Random(7)
BIT_EXACT = not numpy_interp_contracted()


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


def test_interp_scalar_matches_numpy_interp():
    from spearhead._fastmath import interp_scalar

    xp = sorted({rng.uniform(-1, 2) for _ in range(12)} | {0.0, 1.0})
    fp = [rng.uniform(-5, 5) for _ in xp]
    cases = xp + [x + 1e-12 for x in xp] + [rng.uniform(-1.5, 2.5) for _ in range(5000)]
    for x in cases:
        for right in (None, 0):
            expected = float(np.interp(x, xp, fp)) if right is None else float(np.interp(x, xp, fp, right=right))
            actual = interp_scalar(x, xp, fp, right=right)
            assert actual == expected if BIT_EXACT else actual == pytest.approx(expected, rel=1e-12, abs=1e-14)
    assert np.isnan(interp_scalar(float("nan"), xp, fp))
    assert interp_scalar(float("inf"), xp, fp, right=0) == 0.0
    assert interp_scalar(float("-inf"), xp, fp) == fp[0]


def _propeller_map():
    from spearhead.pusher import load_propeller_map
    params = load_aircraft_config("pt15", aerodynamics="tail_update_2026_10_07")
    return load_propeller_map(params.pusher_system.performance_path)


def test_propeller_coefficients_match_the_numpy_calculation():
    propeller = _propeller_map()
    rpms = propeller.rpms
    cases = [(float(r), float(j)) for r in rpms for j in propeller.sections[0][:, 0]]
    cases += [(rng.uniform(rpms[0] - 500, rpms[-1] + 500), rng.uniform(-0.1, 1.2)) for _ in range(5000)]
    cases += [(float(rpms[0]), 0.0), (float(rpms[-1]), 5.0), (1e-6, 0.3)]
    for rpm, advance_ratio in cases:
        actual = propeller.coefficients(rpm, advance_ratio)
        assert propeller.power_coefficient(rpm, advance_ratio) == actual[1]
        expected = propeller._coefficients_numpy(rpm, advance_ratio)
        if BIT_EXACT:
            assert actual == expected
        else:
            assert actual[2] == expected[2]
            np.testing.assert_allclose(actual[:2], expected[:2], rtol=1e-12, atol=1e-14)
    for rpm, advance_ratio in ((float("nan"), .3), (3000., float("inf"))):
        # Non-finite inputs take the numpy calculation itself.
        assert propeller.coefficients(rpm, advance_ratio) == pytest.approx(
            propeller._coefficients_numpy(rpm, advance_ratio), nan_ok=True)


def test_propeller_map_is_resolved_once_inside_frozen_block(monkeypatch):
    from spearhead import pusher
    from spearhead._paths import frozen_data_files

    path = load_aircraft_config("pt15", aerodynamics="tail_update_2026_10_07").pusher_system.performance_path
    calls = []
    original = pusher._load_propeller_map_checked
    monkeypatch.setattr(pusher, "_load_propeller_map_checked", lambda p: calls.append(p) or original(p))
    pusher.load_propeller_map(path)
    pusher.load_propeller_map(path)
    assert len(calls) == 2  # Outside the block every call checks the file, as before.
    with frozen_data_files():
        first = pusher.load_propeller_map(path)
        assert pusher.load_propeller_map(path) is first
    assert len(calls) == 3


def test_sparse_hull_bounds_match_the_numpy_calculation():
    from spearhead.deflections import load_deflection_database_cached

    params = load_aircraft_config("pt15", aerodynamics="tail_update_2026_10_07")
    database = load_deflection_database_cached(params.deflection_database_path, params.aerodb_reference)

    def reference(surface, alpha):
        cuts = []
        for first, second in zip(surface.hull, np.roll(surface.hull, -1, axis=0)):
            if first[0] == second[0]:
                if abs(alpha-first[0]) < 1e-9:
                    cuts.extend([first[1], second[1]])
            elif min(first[0], second[0])-1e-9 <= alpha <= max(first[0], second[0])+1e-9:
                cuts.append(first[1]+(alpha-first[0])/(second[0]-first[0])*(second[1]-first[1]))
        return min(cuts), max(cuts)

    for planes in database.planes.values():
        for surface in planes.values():
            lo, hi = float(surface.alpha_deg[0]), float(surface.alpha_deg[-1])
            alphas = [float(a) for a in surface.alpha_deg] + [float(v) for v in surface.hull[:, 0]]
            alphas += [rng.uniform(lo, hi) for _ in range(500)]
            for alpha in alphas:
                assert surface.bounds_at(alpha) == reference(surface, alpha)


def brentq_cases(rng):
    cases = []
    for k in range(300):
        a, b, c = rng.uniform(.1, 3), rng.uniform(-2, 2), rng.uniform(.5, 4)
        cases.append((lambda x, a=a, b=b, c=c: a*(x - b)**3 + c*(x - b) + .01*math.sin(7*x), -10., 10.))
        cases.append((lambda x, a=a, b=b: math.exp(a*x) - 2 - b, -5., 5.))
    cases.append((lambda x: x - 1., 1., 3.))  # root at the bracket end
    cases += [(f, lo, hi) for f, lo, hi, *_ in BRENTQ_REGRESSION]
    return cases


def assert_brackets_a_root(f, root, xtol, rtol=4*EPS):
    """brentq's contract: a sign change (or zero) within its tolerance of the returned root."""
    tolerance = xtol + rtol*abs(root)
    value = f(root)
    assert value == 0 or math.copysign(1., f(root - tolerance)) != math.copysign(1., f(root + tolerance))


def test_brentq_regression_cases_are_brentq_c_without_contraction():
    from spearhead._fastmath import brentq
    for f, lo, hi, xtol, plain, contracted in BRENTQ_REGRESSION:
        assert brentq(f, lo, hi, xtol=xtol) == plain
        assert brentq_c(f, lo, hi, xtol) == plain
        assert brentq_c(f, lo, hi, xtol, fused=MACOS_ARM64) == contracted
        assert plain != contracted
    # The case reported from macOS arm64 (scipy 1.15.3): 0.04620675338464917 here,
    # 0.04620675338464916 from the contracted scipy build (libm exp may differ elsewhere).
    def reported(x):
        return math.exp(2.4630820293018454*x) - 2 + 0.8794595585899052
    assert brentq(reported, -5., 5., xtol=1e-5) == brentq_c(reported, -5., 5., 1e-5)


def compare_with_scipy_brentq(scipy_brentq, fused, cases):
    """Compare our brentq with ``scipy_brentq`` (exactly, or as a build that fuses ``fused``)."""
    from spearhead._fastmath import brentq
    bracketed = 0
    for f, lo, hi in cases:
        for xtol in (1e-5, 2e-12):
            try:
                expected = scipy_brentq(f, lo, hi, xtol=xtol)
            except ValueError:
                with pytest.raises(ValueError, match="different signs"):
                    brentq(f, lo, hi, xtol=xtol)
                continue
            bracketed += 1
            actual = brentq(f, lo, hi, xtol=xtol)
            assert actual == brentq_c(f, lo, hi, xtol)
            if not fused:
                assert actual == expected
            else:
                assert expected == brentq_c(f, lo, hi, xtol, fused=fused)
                assert_brackets_a_root(f, actual, xtol)
                assert abs(actual - expected) <= xtol + 4*EPS*abs(expected)
    return bracketed


def test_contracted_scipy_criterion_accepts_only_the_fused_arithmetic():
    """The macOS check itself: a scipy that is brentq.c with the three fused operations
    passes; one whose roots differ otherwise (here: by one ulp) fails."""
    cases = brentq_cases(random.Random(11))
    def contracted(f, lo, hi, xtol):
        return brentq_c(f, lo, hi, xtol, fused=MACOS_ARM64)
    assert compare_with_scipy_brentq(contracted, MACOS_ARM64, cases) > 800
    def perturbed(f, lo, hi, xtol):
        return math.nextafter(brentq_c(f, lo, hi, xtol), math.inf)
    with pytest.raises(AssertionError):
        compare_with_scipy_brentq(perturbed, MACOS_ARM64, cases)
    with pytest.raises(AssertionError):
        compare_with_scipy_brentq(contracted, frozenset(), cases)


def test_brentq_matches_scipy_root_for_root():
    """Exact where scipy's brentq.c is compiled without contraction (Linux wheels); where it
    is contracted (macOS arm64), scipy's root must be brentq.c with exactly those fused
    operations, and our root must satisfy brentq's tolerance and select the same root."""
    from scipy.optimize import brentq as scipy_brentq
    from spearhead._fastmath import brentq

    assert compare_with_scipy_brentq(scipy_brentq, scipy_brentq_fused(), brentq_cases(rng)) > 800
    with pytest.raises(ValueError, match="different signs"):
        brentq(lambda x: x*x + 1, -1., 1., xtol=1e-5)
    with pytest.raises(ValueError, match="NaN"):
        brentq(lambda x: float("nan"), -1., 1., xtol=1e-5)
    def slow(x):
        return math.atan(x - .1234567)**3
    with pytest.raises(RuntimeError, match="Failed to converge after 3 iterations") as expected:
        scipy_brentq(slow, -1., 1., xtol=1e-15, maxiter=3)
    with pytest.raises(RuntimeError, match=str(expected.value)):
        brentq(slow, -1., 1., xtol=1e-15, maxiter=3)


def test_pusher_operating_points_match_scipy_brentq(monkeypatch):
    import scipy.optimize
    from spearhead import pusher
    params = load_aircraft_config("pt15", aerodynamics="tail_update_2026_10_07")
    samples = [(float(throttle), float(speed)) for throttle in np.linspace(0, 1, 23) for speed in np.linspace(-2, 40, 23)]
    ours = [pusher.estimate_pusher(params.pusher_system, params.battery.voltage_v, t, v, params.rho) for t, v in samples]
    from spearhead._jit import python
    residual = python(pusher._residual)

    def scipy_rpm(data, maximum_rpm, xtol, rtol, maxiter):
        def f(rpm):
            return residual(rpm, data)
        if f(maximum_rpm) <= 0:
            return maximum_rpm, 0
        return scipy.optimize.brentq(f, 1e-6, maximum_rpm, xtol=xtol), 0

    fused = scipy_brentq_fused()
    if fused:
        # Contracted scipy build: compare with brentq.c on the same residual, fused the same way.
        def scipy_rpm(data, maximum_rpm, xtol, rtol, maxiter):  # noqa: F811
            def f(rpm):
                return residual(rpm, data)
            if f(maximum_rpm) <= 0:
                return maximum_rpm, 0
            assert scipy.optimize.brentq(f, 1e-6, maximum_rpm, xtol=xtol) == brentq_c(
                f, 1e-6, maximum_rpm, xtol, fused=fused)
            return brentq_c(f, 1e-6, maximum_rpm, xtol), 0

    monkeypatch.setattr(pusher, "_steady_rpm", scipy_rpm)
    theirs = [pusher.estimate_pusher(params.pusher_system, params.battery.voltage_v, t, v, params.rho) for t, v in samples]
    assert ours == theirs
