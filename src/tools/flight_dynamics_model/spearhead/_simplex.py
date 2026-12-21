"""Single-point linear interpolation on 2-D Delaunay triangulations, as scipy does it.

``scipy.interpolate.LinearNDInterpolator`` and ``Delaunay.find_simplex`` cost several
microseconds per call for one point, almost all of it argument handling. The physics
evaluates them for one point at a time in every RK4 stage, so this module repeats their
algorithm on the triangulation scipy built: the same bounding-box check, the same walk
over the lifted paraboloid, the same directed search and brute-force fallback with the
same tolerances, and the same barycentric arithmetic in the same order (scipy 1.18,
``scipy/spatial/_qhull.pyx`` and ``scipy/interpolate/_interpnd.pyx``). The simplex found
and every interpolated value equal scipy's on x86-64, where scipy's C code is compiled
without fused multiply-add; ``tests/test_simplex.py`` compares both. Other platforms may
differ in the last bit, like the other fast paths.

Two shortcuts skip scipy's walk where its outcome is certain: a point whose barycentric
coordinates in one simplex all exceed ``INTERIOR_MARGIN`` (or two do and it lies on a
convex-hull edge of that simplex) can pass scipy's 1e-14 test in no other simplex, and a
point beyond a hull edge by more than ``OUTSIDE_MARGIN`` of the data span passes it in
none. ``pack`` checks the geometric bound that makes this true for each triangulation and
leaves the shortcuts off if it does not hold.

The triangulations are packed into two flat tables (floats and integers) so that the
functions below are kernels (see ``_jit``): compiled by Numba when it is available,
interpreted otherwise, from this one source.

Ported from SciPy 1.18.1, ``scipy/spatial/_qhull.pyx`` and ``scipy/interpolate/_interpnd.pyx``
(Copyright (C) Pauli Virtanen, 2010; SciPy Developers; 3-clause BSD license). See
THIRD_PARTY_NOTICES.md for the license text and which functions were ported.
"""

import math

import numpy as np

from ._fastmath import clip2, max2, min2
from ._jit import kernel, table

_DBL_EPSILON = float(np.finfo(np.double).eps)
# LinearNDInterpolator (simplex_tolerance=1) and Delaunay.find_simplex (tol=None).
INTERPOLATION_EPS = 100*_DBL_EPSILON*1.0
INTERPOLATION_EPS_BROAD = math.sqrt(_DBL_EPSILON)
FIND_SIMPLEX_EPS = 100*_DBL_EPSILON
FIND_SIMPLEX_EPS_BROAD = math.sqrt(100*_DBL_EPSILON)
INTERIOR_MARGIN = 1e-6
OUTSIDE_MARGIN = 1e-6
GRID = 48

# Per-plane header in the integer table.
_H = 16
(_NS, _TR, _EQ, _VAL, _HP, _NH, _ED, _NE, _SC, _NB, _SX, _CS, _CI, _CELLS, _GRID, _NV) = range(_H)
# Per-plane scalars in the float table.
(_MIN0, _MIN1, _MAX0, _MAX1, _PSCALE, _PSHIFT, _CSCALE0, _CSCALE1, _OUTSIDE, _ALPHA_LO, _ALPHA_HI,
 _FILL) = range(12)


def pack(interpolators):
    """Flat (floats, ints) tables for 2-D ``LinearNDInterpolator`` objects with six values.

    Returns the tables and, per interpolator, the geometric bound of the shortcuts (or
    None where they are disabled).
    """
    floats, ints, bounds = [], [0]*(_H*len(interpolators)), []

    def place(values_list, target):
        offset = len(target)
        target.extend(values_list)
        return offset

    for index, interpolator in enumerate(interpolators):
        tri = interpolator.tri
        if tri.ndim != 2:
            raise ValueError("Only 2-D triangulations are supported")
        if getattr(interpolator, "scale", None) is not None or getattr(interpolator, "offset", None) is not None:
            raise ValueError("Rescaled interpolators are not supported")
        values = np.asarray(interpolator.values, dtype=float)
        values = values.reshape(len(values), -1)
        if values.shape[1] != 6:
            raise ValueError("Six interpolated values are required")
        points = np.asarray(tri.points, dtype=float)
        ns = len(tri.simplices)
        header = [0]*_H
        header[_NS], header[_NV] = ns, 6
        header[_TR] = place(tri.transform.reshape(ns, 6).ravel().tolist(), floats)
        header[_EQ] = place(tri.equations.ravel().tolist(), floats)
        header[_VAL] = place(values.ravel().tolist(), floats)
        header[_NB] = place(tri.neighbors.ravel().tolist(), ints)
        header[_SX] = place(tri.simplices.ravel().tolist(), ints)
        (min0, min1), (max0, max1) = tri.min_bound.tolist(), tri.max_bound.tolist()
        span0, span1 = max0 - min0, max1 - min1
        alpha = np.unique(points[:, 0])

        # Shortcut bound: a point with all coordinates above the margin is margin*h_min from
        # every edge of its simplex (h: triangle heights), so one of its coordinates in any
        # other simplex is below -margin*h_min*sin(smallest angle)/h_max. Require 1000x eps.
        bound = None
        if bool(np.isfinite(tri.transform).all()) and span0 > 0 and span1 > 0:
            heights, sines = [], []
            for simplex in tri.simplices:
                a, b, c = points[simplex]
                area2 = abs((b[0]-a[0])*(c[1]-a[1]) - (b[1]-a[1])*(c[0]-a[0]))
                sides = [math.hypot(*(q-p)) for p, q in ((a, b), (b, c), (c, a))]
                heights += [area2/side for side in sides]
                sines += [area2/(sides[k]*sides[k-1]) for k in range(3)]
            bound = INTERIOR_MARGIN*min(heights)*min(sines)/max(heights)
            if not bound > 1e3*max(INTERPOLATION_EPS, FIND_SIMPLEX_EPS):
                bound = None
        bounds.append(bound)

        from scipy.spatial import ConvexHull
        hull = ConvexHull(points)
        cell_start, cell_items, planes = [0], [], []
        if bound is not None:
            cells = [[] for _ in range(GRID*GRID)]
            for isimplex, simplex in enumerate(tri.simplices):
                corners = points[simplex]
                lo = ((corners.min(axis=0) - (min0, min1))/(span0, span1)*GRID).astype(int)
                hi = ((corners.max(axis=0) - (min0, min1))/(span0, span1)*GRID).astype(int)
                for i in range(max(lo[0], 0), min(hi[0], GRID-1) + 1):
                    for j in range(max(lo[1], 0), min(hi[1], GRID-1) + 1):
                        cells[i*GRID + j].append(isimplex)
            for cell in cells:
                cell_items.extend(cell)
                cell_start.append(len(cell_items))
            # Convex hull edges as outward half-planes n.x <= c.
            centroid = points.mean(axis=0)
            for i, j in hull.simplices.tolist():
                p, q = points[i], points[j]
                normal = np.array([q[1]-p[1], p[0]-q[0]])
                normal /= np.hypot(*normal)
                if normal @ (centroid - p) > 0:
                    normal = -normal
                planes += [float(normal[0]), float(normal[1]), float(normal @ p)]
        header[_CELLS], header[_GRID] = int(bound is not None), GRID
        header[_CS] = place(cell_start, ints)
        header[_CI] = place(cell_items, ints)
        header[_HP], header[_NH] = place(planes, floats), len(planes)//3
        # Hull edges for the deflection bounds at an alpha: (alpha, angle) of each end.
        corners = points[hull.vertices]
        edges = []
        for first, second in zip(corners, np.roll(corners, -1, axis=0)):
            edges += [*first.tolist(), *second.tolist()]
        header[_ED], header[_NE] = place(edges, floats), len(edges)//4
        header[_SC] = place([min0, min1, max0, max1, float(tri.paraboloid_scale), float(tri.paraboloid_shift),
                             GRID/span0 if span0 > 0 else 0., GRID/span1 if span1 > 0 else 0.,
                             OUTSIDE_MARGIN*max(span0, span1), float(alpha[0]), float(alpha[-1]),
                             float(interpolator.fill_value)], floats)
        ints[_H*index:_H*index + _H] = header
    return table(floats, np.float64), table(ints, np.int64), bounds


# ----------------------------------------------------------------------------------- kernels

@kernel
def _coordinates(fl, tr, x0, x1):
    c0 = 0.
    c0 += fl[tr]*(x0 - fl[tr + 4])
    c0 += fl[tr + 1]*(x1 - fl[tr + 5])
    c1 = 0.
    c1 += fl[tr + 2]*(x0 - fl[tr + 4])
    c1 += fl[tr + 3]*(x1 - fl[tr + 5])
    c2 = 1.
    c2 -= c0
    c2 -= c1
    return c0, c1, c2


@kernel
def _distplane(fl, eq, z0, z1, z2):
    dist = fl[eq + 3]
    dist += fl[eq]*z0
    dist += fl[eq + 1]*z1
    dist += fl[eq + 2]*z2
    return dist


@kernel
def _outside_box(fl, sc, x0, x1, eps):
    return (x0 < fl[sc + _MIN0] - eps or x0 > fl[sc + _MAX0] + eps
            or x1 < fl[sc + _MIN1] - eps or x1 > fl[sc + _MAX1] + eps)


@kernel
def _shortcut(fl, ix, h, x0, x1):
    """(simplex, c0, c1, c2) when scipy's answer is certain without its walk, else simplex -1.

    Either all three coordinates exceed the margin, or two do and the third is within
    scipy's acceptance range for a convex-hull edge (a point clamped onto the boundary).
    """
    sc = ix[h + _SC]
    if ix[h + _CELLS] == 0 or not (fl[sc + _MIN0] <= x0 <= fl[sc + _MAX0]
                                   and fl[sc + _MIN1] <= x1 <= fl[sc + _MAX1]):
        return -1, 0., 0., 0.
    grid = ix[h + _GRID]
    i = min(int((x0 - fl[sc + _MIN0])*fl[sc + _CSCALE0]), grid - 1)
    j = min(int((x1 - fl[sc + _MIN1])*fl[sc + _CSCALE1]), grid - 1)
    cell = ix[h + _CS] + i*grid + j
    for item in range(ix[cell], ix[cell + 1]):
        isimplex = ix[ix[h + _CI] + item]
        c0, c1, c2 = _coordinates(fl, ix[h + _TR] + 6*isimplex, x0, x1)
        low0, low1, low2 = c0 <= INTERIOR_MARGIN, c1 <= INTERIOR_MARGIN, c2 <= INTERIOR_MARGIN
        count = int(low0) + int(low1) + int(low2)
        if count == 0:
            return isimplex, c0, c1, c2
        if count == 1:
            k = 0 if low0 else 1 if low1 else 2
            ck = c0 if low0 else c1 if low1 else c2
            if ck >= -INTERPOLATION_EPS and ix[ix[h + _NB] + 3*isimplex + k] == -1:
                return isimplex, c0, c1, c2
    return -1, 0., 0., 0.


@kernel
def _clearly_outside(fl, ix, h, x0, x1):
    if ix[h + _CELLS] == 0:
        return False
    margin = fl[ix[h + _SC] + _OUTSIDE]
    hp = ix[h + _HP]
    for k in range(ix[h + _NH]):
        if fl[hp + 3*k]*x0 + fl[hp + 3*k + 1]*x1 - fl[hp + 3*k + 2] > margin:
            return True
    return False


@kernel
def _bruteforce(fl, ix, h, x0, x1, eps, eps_broad):
    if _outside_box(fl, ix[h + _SC], x0, x1, eps):
        return -1, 0., 0., 0.
    tr, nb = ix[h + _TR], ix[h + _NB]
    for isimplex in range(ix[h + _NS]):
        if fl[tr + 6*isimplex] == fl[tr + 6*isimplex]:
            c0, c1, c2 = _coordinates(fl, tr + 6*isimplex, x0, x1)
            if -eps <= c0 <= 1 + eps and -eps <= c1 <= 1 + eps and -eps <= c2 <= 1 + eps:
                return isimplex, c0, c1, c2
        else:
            for k in range(3):
                neighbor = ix[nb + 3*isimplex + k]
                if neighbor == -1 or fl[tr + 6*neighbor] != fl[tr + 6*neighbor]:
                    continue
                c0, c1, c2 = _coordinates(fl, tr + 6*neighbor, x0, x1)
                inside = True
                for m in range(3):
                    cm = c0 if m == 0 else c1 if m == 1 else c2
                    lower = -eps_broad if ix[nb + 3*neighbor + m] == isimplex else -eps
                    if not (lower <= cm <= 1 + eps):
                        inside = False
                        break
                if inside:
                    return neighbor, c0, c1, c2
    return -1, 0., 0., 0.


@kernel
def _walk(fl, ix, h, x0, x1, eps, eps_broad):
    """scipy's search itself: bounding box, paraboloid walk from simplex 0, directed search."""
    sc, ns = ix[h + _SC], ix[h + _NS]
    if _outside_box(fl, sc, x0, x1, eps) or ns <= 0:
        return -1, 0., 0., 0.
    tr, eq, nb = ix[h + _TR], ix[h + _EQ], ix[h + _NB]
    isimplex = 0
    z2 = 0.
    z2 += x0*x0
    z2 += x1*x1
    z2 *= fl[sc + _PSCALE]
    z2 += fl[sc + _PSHIFT]
    # Walk towards a facet with positive plane distance; like scipy, a hop continues with
    # the next neighbour index of the new simplex.
    best = _distplane(fl, eq + 4*isimplex, x0, x1, z2)
    changed = True
    while changed:
        if best > 0:
            break
        changed = False
        for k in range(3):
            neighbor = ix[nb + 3*isimplex + k]
            if neighbor == -1:
                continue
            dist = _distplane(fl, eq + 4*neighbor, x0, x1, z2)
            if dist > best + eps*(1 + abs(best)):
                isimplex = neighbor
                best = dist
                changed = True
    # Directed search.
    for _ in range(1 + ns//4):
        if isimplex == -1:
            break
        t = tr + 6*isimplex
        inside = 1
        c0 = 0.
        c1 = 0.
        c2 = 0.
        for k in range(3):
            if k == 0:
                c0 = 0.
                c0 += fl[t]*(x0 - fl[t + 4])
                c0 += fl[t + 1]*(x1 - fl[t + 5])
                value = c0
            elif k == 1:
                c1 = 0.
                c1 += fl[t + 2]*(x0 - fl[t + 4])
                c1 += fl[t + 3]*(x1 - fl[t + 5])
                value = c1
            else:
                c2 = 1.
                c2 -= c0
                c2 -= c1
                value = c2
            if value < -eps:
                neighbor = ix[nb + 3*isimplex + k]
                if neighbor == -1:
                    return -1, 0., 0., 0.
                isimplex = neighbor
                inside = -1
                break
            elif value <= 1 + eps:
                pass
            else:
                inside = 0
        if inside == -1:
            continue
        if inside == 1:
            return isimplex, c0, c1, c2
        return _bruteforce(fl, ix, h, x0, x1, eps, eps_broad)
    return _bruteforce(fl, ix, h, x0, x1, eps, eps_broad)


@kernel
def find(fl, ix, plane, x0, x1, eps, eps_broad):
    """(simplex index or -1, barycentric coordinates) for one point, as scipy finds them."""
    h = _H*plane
    isimplex, c0, c1, c2 = _shortcut(fl, ix, h, x0, x1)
    if isimplex >= 0:
        return isimplex, c0, c1, c2
    if _clearly_outside(fl, ix, h, x0, x1):
        return -1, 0., 0., 0.
    return _walk(fl, ix, h, x0, x1, eps, eps_broad)


@kernel
def interpolate(fl, ix, plane, x0, x1):
    """The six values at one point, as LinearNDInterpolator computes them (NaN outside)."""
    isimplex, c0, c1, c2 = find(fl, ix, plane, x0, x1, INTERPOLATION_EPS, INTERPOLATION_EPS_BROAD)
    h = _H*plane
    if isimplex == -1:
        fill = fl[ix[h + _SC] + _FILL]
        return fill, fill, fill, fill, fill, fill
    sx, val = ix[h + _SX] + 3*isimplex, ix[h + _VAL]
    a, b, d = val + 6*ix[sx], val + 6*ix[sx + 1], val + 6*ix[sx + 2]
    return (((0. + c0*fl[a]) + c1*fl[b]) + c2*fl[d],
            ((0. + c0*fl[a + 1]) + c1*fl[b + 1]) + c2*fl[d + 1],
            ((0. + c0*fl[a + 2]) + c1*fl[b + 2]) + c2*fl[d + 2],
            ((0. + c0*fl[a + 3]) + c1*fl[b + 3]) + c2*fl[d + 3],
            ((0. + c0*fl[a + 4]) + c1*fl[b + 4]) + c2*fl[d + 4],
            ((0. + c0*fl[a + 5]) + c1*fl[b + 5]) + c2*fl[d + 5])


@kernel
def contains(fl, ix, plane, x0, x1):
    """``Delaunay.find_simplex(point) >= 0``."""
    return find(fl, ix, plane, x0, x1, FIND_SIMPLEX_EPS, FIND_SIMPLEX_EPS_BROAD)[0] >= 0


@kernel
def bounds_at(fl, ix, plane, alpha):
    """Lowest and highest deflection of the measured hull at this alpha (min/max of the cuts)."""
    h = _H*plane
    ed = ix[h + _ED]
    found = False
    lo = 0.
    hi = 0.
    for k in range(ix[h + _NE]):
        first_alpha, first_angle = fl[ed + 4*k], fl[ed + 4*k + 1]
        second_alpha, second_angle = fl[ed + 4*k + 2], fl[ed + 4*k + 3]
        if first_alpha == second_alpha:
            if abs(alpha-first_alpha) < 1e-9:
                for cut in (first_angle, second_angle):
                    if not found or cut < lo:
                        lo = cut
                    if not found or cut > hi:
                        hi = cut
                    found = True
        elif min2(first_alpha, second_alpha)-1e-9 <= alpha <= max2(first_alpha, second_alpha)+1e-9:
            cut = first_angle+(alpha-first_alpha)/(second_alpha-first_alpha)*(second_angle-first_angle)
            if not found or cut < lo:
                lo = cut
            if not found or cut > hi:
                hi = cut
            found = True
    if not found:
        raise ValueError("min() iterable argument is empty")
    return lo, hi




@kernel
def _finite6(v0, v1, v2, v3, v4, v5):
    return (math.isfinite(v0) and math.isfinite(v1) and math.isfinite(v2) and math.isfinite(v3)
            and math.isfinite(v4) and math.isfinite(v5))


@kernel
def values_at(fl, ix, plane, alpha_deg, deflection_deg, extrapolate):
    """Six coefficients at (alpha, deflection) with hold or linear extrapolation outside the hull.

    Returns (six values, the alpha used, whether the direct lookup was inside the hull).
    """
    h = _H*plane
    sc = ix[h + _SC]
    alpha = clip2(alpha_deg, fl[sc + _ALPHA_LO], fl[sc + _ALPHA_HI])
    v0, v1, v2, v3, v4, v5 = interpolate(fl, ix, plane, alpha, deflection_deg)
    if _finite6(v0, v1, v2, v3, v4, v5):
        return v0, v1, v2, v3, v4, v5, alpha, True
    lo, hi = bounds_at(fl, ix, plane, alpha)
    angle = clip2(deflection_deg, lo, hi)
    v0, v1, v2, v3, v4, v5 = interpolate(fl, ix, plane, alpha, angle)
    if not _finite6(v0, v1, v2, v3, v4, v5):
        raise ValueError("Sparse control lookup left the measured convex hull")
    if extrapolate and angle != deflection_deg:
        # Continue the boundary triangle's deflection slope at fixed alpha.
        inside = angle + min2(.001, (hi-lo)/100) * (1 if angle == lo else -1)
        i0, i1, i2, i3, i4, i5 = interpolate(fl, ix, plane, alpha, inside)
        step, span = deflection_deg-angle, angle-inside
        v0 = v0 + step*(v0-i0)/span
        v1 = v1 + step*(v1-i1)/span
        v2 = v2 + step*(v2-i2)/span
        v3 = v3 + step*(v3-i3)/span
        v4 = v4 + step*(v4-i4)/span
        v5 = v5 + step*(v5-i5)/span
    return v0, v1, v2, v3, v4, v5, alpha, False


class PlanarInterpolator:
    """Exact single-point counterpart of one 2-D ``LinearNDInterpolator`` (six values)."""

    def __init__(self, interpolator):
        self.floats, self.ints, (self.interior_bound,) = pack([interpolator])

    @property
    def shortcuts(self):
        return self.interior_bound is not None

    def __call__(self, x0, x1):
        return list(interpolate(self.floats, self.ints, 0, float(x0), float(x1)))

    def contains(self, x0, x1):
        return bool(contains(self.floats, self.ints, 0, float(x0), float(x1)))

    def find(self, x0, x1, eps=INTERPOLATION_EPS, eps_broad=INTERPOLATION_EPS_BROAD):
        isimplex, c0, c1, c2 = find(self.floats, self.ints, 0, float(x0), float(x1), eps, eps_broad)
        return isimplex, (c0, c1, c2)

    def find_walk(self, x0, x1, eps=INTERPOLATION_EPS, eps_broad=INTERPOLATION_EPS_BROAD):
        """scipy's walk without the shortcuts (for tests)."""
        isimplex, c0, c1, c2 = _walk(self.floats, self.ints, 0, float(x0), float(x1), eps, eps_broad)
        return isimplex, (c0, c1, c2)

    def shortcut(self, x0, x1):
        """The shortcut's answer, or None where it defers to the walk (for tests)."""
        isimplex, c0, c1, c2 = _shortcut(self.floats, self.ints, 0, float(x0), float(x1))
        return None if isimplex < 0 else (isimplex, (c0, c1, c2))

    def clearly_outside(self, x0, x1):
        return bool(_clearly_outside(self.floats, self.ints, 0, float(x0), float(x1)))

    def bounds_at(self, alpha):
        return bounds_at(self.floats, self.ints, 0, float(alpha))

    def values_at(self, alpha_deg, deflection_deg, extrapolate):
        return values_at(self.floats, self.ints, 0, float(alpha_deg), float(deflection_deg), bool(extrapolate))
