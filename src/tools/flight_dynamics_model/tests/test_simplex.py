"""The point interpolator must reproduce scipy exactly, compiled or interpreted (see spearhead/_simplex.py)."""

import math
import random
import zlib

import numpy as np
import pytest

from _arithmetic import EPS, scipy_contracted
from spearhead._simplex import INTERPOLATION_EPS, PlanarInterpolator
from spearhead.aircraft import load_aircraft_config
from spearhead.deflections import load_deflection_database_cached

# Exact where scipy's compiled code does not contract a*b + c (the Linux wheels); on a
# contracting build (macOS arm64) values may differ within contraction_bound.
BIT_EXACT = not scipy_contracted()


def contraction_bound(interpolator, x0, x1):
    """Largest difference contraction can make in one interpolated value at (x0, x1).

    The value is c0*f0 + c1*f1 + c2*f2 with c = T*(x - r), c2 = 1 - c0 - c1. Fusing any
    multiply-add in these sums changes each rounding by at most one ulp of the partial
    sum, so 8 eps times the sum of the magnitudes of all terms bounds the difference.
    """
    tri = interpolator.tri
    isimplex = int(tri.find_simplex([x0, x1]))
    if isimplex < 0:
        return np.zeros(interpolator.values.shape[1])
    transform = tri.transform[isimplex]
    terms = np.abs(transform[:2, :2] * (np.array([x0, x1]) - transform[2])).sum(axis=1)
    coordinates = transform[:2, :2] @ (np.array([x0, x1]) - transform[2])
    coordinates = np.r_[coordinates, 1 - coordinates.sum()]
    magnitude = np.r_[terms, terms.sum() + 1]
    values = np.abs(interpolator.values[tri.simplices[isimplex]])
    return 8*EPS*((np.abs(coordinates) + magnitude)[:, None] * values).sum(axis=0)


def surfaces():
    params = load_aircraft_config("pt15")
    database = load_deflection_database_cached(params.deflection_database_path, params.aerodb_reference)
    return [(f"{name}@{speed}", surface) for name, planes in database.planes.items()
            for speed, surface in planes.items()]


def query_points(surface, count, seed):
    rng = random.Random(seed)
    points = surface.points
    low, high = points.min(axis=0), points.max(axis=0)
    cases = [tuple(p) for p in points.tolist()]
    cases += [((p[0]+q[0])/2, (p[1]+q[1])/2) for p, q in zip(points.tolist(), points[1:].tolist())]
    cases += [(float(a), rng.uniform(low[1]-5, high[1]+5)) for a in np.unique(points[:, 0]) for _ in range(20)]
    cases += [(rng.uniform(low[0], high[0]), float(d)) for d in np.unique(points[:, 1]) for _ in range(20)]
    cases += [(rng.uniform(low[0]-3, high[0]+3), rng.uniform(low[1]-5, high[1]+5)) for _ in range(count)]
    return [(float(a), float(b)) for a, b in cases]


@pytest.mark.parametrize("label,surface", surfaces())
def test_values_and_hull_membership_match_scipy(label, surface):
    point = PlanarInterpolator(surface._interpolator)
    for x0, x1 in query_points(surface, 3000, seed=zlib.crc32(label.encode()) % 1000):
        expected = surface._interpolator([[x0, x1]])[0].tolist()
        actual = point(x0, x1)
        bound = None if BIT_EXACT else contraction_bound(surface._interpolator, x0, x1)
        for k, (a, e) in enumerate(zip(actual, expected)):
            if math.isnan(e):
                assert math.isnan(a)
            elif BIT_EXACT:
                assert a == e and math.copysign(1, a) == math.copysign(1, e)
            else:
                assert abs(a - e) <= bound[k]
        assert point.contains(x0, x1) == (surface._interpolator.tri.find_simplex([x0, x1]) >= 0)


@pytest.mark.parametrize("label,surface", surfaces())
def test_shortcuts_agree_with_scipys_walk(label, surface):
    point = PlanarInterpolator(surface._interpolator)
    assert point.shortcuts, "the geometric bound should allow the shortcuts for this data"
    assert point.interior_bound > 1e3*INTERPOLATION_EPS
    rng = random.Random(7)
    low, high = surface.points.min(axis=0), surface.points.max(axis=0)
    cases = [(rng.uniform(low[0], high[0]), rng.uniform(low[1], high[1])) for _ in range(3000)]
    # Points clamped onto the hull, where the edge shortcut applies.
    for _ in range(500):
        alpha = rng.uniform(low[0], high[0])
        cases += list(zip((alpha, alpha), point.bounds_at(alpha)))
    hits = outside = 0
    for x0, x1 in cases:
        found = point.shortcut(x0, x1)
        if found is not None:
            hits += 1
            assert found == point.find_walk(x0, x1)
    for _ in range(3000):
        x0, x1 = rng.uniform(low[0]-3, high[0]+3), rng.uniform(low[1]-5, high[1]+5)
        if point.clearly_outside(x0, x1):
            outside += 1
            assert point.find_walk(x0, x1)[0] == -1
    assert hits > 1000 and outside > 100


def test_degenerate_or_rescaled_inputs_are_refused_or_walked():
    from scipy.interpolate import LinearNDInterpolator
    points = np.array([[0., 0.], [1., 0.], [0., 1.], [1., 1.]])
    values = np.arange(24.).reshape(4, 6)
    with pytest.raises(ValueError, match="Rescaled"):
        PlanarInterpolator(LinearNDInterpolator(points, values, rescale=True))
    with pytest.raises(ValueError, match="Six"):
        PlanarInterpolator(LinearNDInterpolator(points, np.arange(4.)))
    point = PlanarInterpolator(LinearNDInterpolator(points, values))
    for x in ((0.5, 0.5), (1.0, 1.0), (2.0, 2.0), (float("nan"), 0.5)):
        expected = LinearNDInterpolator(points, values)([x])[0].tolist()
        actual = point(*x)
        for a, e in zip(actual, expected):
            assert (math.isnan(e) and math.isnan(a)) or a == e
