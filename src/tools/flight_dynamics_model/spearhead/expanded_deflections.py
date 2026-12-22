"""Sparse alpha/deflection planes, speed dependence and measured interactions.

The sidecar explicitly opts into this model. Historical rectangular CSVs keep
their original loader. Neutral sideslip samples are audit data, not a second
base database. All increments use matching alpha/beta/speed zero baselines.
"""

import csv
from dataclasses import dataclass
import hashlib
import math
import json
from pathlib import Path

import numpy as np
from scipy.interpolate import LinearNDInterpolator
from scipy.spatial import ConvexHull

from ._fastmath import bisect_left_span, clip2, interp_span, max2, min2
from ._jit import kernel, table
from ._simplex import _ALPHA_HI, _ALPHA_LO, _H, _SC, PlanarInterpolator, bounds_at, contains, pack, values_at

# numpy's rad2deg multiplies by this same double constant.
_RAD2DEG = 180.0 / math.pi
from .aerodb import BODY_COEFFICIENT_COLUMNS
from .deflections import LOADS, SURFACES


@dataclass(frozen=True)
class SparseSurface:
    points: np.ndarray
    coefficients: np.ndarray

    def __post_init__(self):
        object.__setattr__(self, "alpha_deg", np.unique(self.points[:, 0]))
        object.__setattr__(self, "deflection_deg", np.unique(self.points[:, 1]))
        object.__setattr__(self, "_interpolator", LinearNDInterpolator(self.points, self.coefficients))
        # Same triangulation and arithmetic as _interpolator, for one point per call (see _simplex).
        object.__setattr__(self, "_point", PlanarInterpolator(self._interpolator))
        object.__setattr__(self, "hull", self.points[ConvexHull(self.points).vertices])

    def bounds_at(self, alpha):
        return self._point.bounds_at(alpha)

    def contains(self, alpha, angle):
        return self._point.contains(float(alpha), float(angle))

    def at(self, alpha_deg, deflection_deg, *, extrapolate=False, check_outside=True):
        value, outside = self.values_at(alpha_deg, deflection_deg, extrapolate=extrapolate,
                                        check_outside=check_outside)
        return np.array(value), outside

    def values_at(self, alpha_deg, deflection_deg, *, extrapolate=False, check_outside=True):
        """``at`` with the six coefficients as a list of floats (see _simplex.values_at)."""
        *value, alpha, direct = self._point.values_at(alpha_deg, deflection_deg, extrapolate)
        if direct:
            return value, alpha != alpha_deg
        return value, check_outside and not self.contains(alpha_deg, deflection_deg)


@kernel
def interaction_terms(alpha_deg, alpha, elevators, residuals):
    """The six residual coefficients and the measured elevator at ``alpha_deg`` (np.interp)."""
    count = len(alpha)
    return (interp_span(alpha_deg, alpha, residuals[0], 0, count, False, 0.),
            interp_span(alpha_deg, alpha, residuals[1], 0, count, False, 0.),
            interp_span(alpha_deg, alpha, residuals[2], 0, count, False, 0.),
            interp_span(alpha_deg, alpha, residuals[3], 0, count, False, 0.),
            interp_span(alpha_deg, alpha, residuals[4], 0, count, False, 0.),
            interp_span(alpha_deg, alpha, residuals[5], 0, count, False, 0.),
            interp_span(alpha_deg, alpha, elevators, 0, count, False, 0.))


# limits_deg is ordered (elevator, aileron, rudder); _LIMIT maps SURFACES order into it.
_LIMIT = tuple(("elevator", "aileron", "rudder").index(name) for name in SURFACES)

# Coverage flags returned per surface by surface_increments.
ACTIVE, LIMITED, VELOCITY_HELD, HELD, EXTRAPOLATED = 1, 2, 4, 8, 16


@kernel
def plane_values(fl, ix, plane, alpha_deg, deflection_deg, extrapolate, check):
    """SparseSurface.values_at for a packed plane: six values and whether outside coverage."""
    v0, v1, v2, v3, v4, v5, alpha, direct = values_at(fl, ix, plane, alpha_deg, deflection_deg, extrapolate)
    if direct:
        outside = alpha != alpha_deg
    else:
        outside = check and not contains(fl, ix, plane, alpha_deg, deflection_deg)
    return v0, v1, v2, v3, v4, v5, outside


@kernel
def _plane_flags(fl, ix, plane, alpha_deg, used, linear, outside):
    """Coverage flags of one evaluated plane (held, and extrapolated beyond the hull)."""
    if not outside:
        return 0
    flags = HELD
    sc = ix[_H*plane + _SC]
    lo, hi = bounds_at(fl, ix, plane, clip2(alpha_deg, fl[sc + _ALPHA_LO], fl[sc + _ALPHA_HI]))
    if linear and not lo-1e-9 <= used <= hi+1e-9:
        flags |= EXTRAPOLATED
    return flags


@kernel
def surface_increments(fl, ix, speeds, first, counts, alpha_deg, angles, limits, speed, linear, check):
    """Summed single-surface increments (six coefficients), used deflections and flags.

    For each surface in SURFACES order with a nonzero angle: hold, or clip to the limit
    under the linear policy, evaluate the measured speed planes around ``speed`` (surface
    ``s`` has ``counts[s]`` planes from ``first[s]``, with speeds in that slice of
    ``speeds``), interpolate linearly in speed and accumulate, operation for operation as
    the former per-surface Python loop did.
    """
    t0 = t1 = t2 = t3 = t4 = t5 = 0.
    used0 = used1 = used2 = 0.
    flags0 = flags1 = flags2 = 0
    for s in range(3):
        angle = angles[s]
        used = clip2(angle, -limits[s], limits[s]) if linear else angle
        flags = 0
        if angle != 0:
            flags |= ACTIVE
            if used != angle:
                flags |= LIMITED
            start, count = first[s], counts[s]
            clipped = clip2(speed, speeds[start], speeds[start+count-1])
            upper = min2(bisect_left_span(speeds, start, count, clipped), count-1)
            lower = upper if speeds[start+upper] == clipped else max2(0, upper-1)
            # Evaluate every participating plane with the same explicit hold /
            # bounded extrapolation policy before interpolating coefficients.
            # Switching abruptly to 25 m/s outside a sparse hull would create
            # an artificial force jump at alpha=0 or deflection=5 degrees.
            if clipped != speed:
                flags |= VELOCITY_HELD
            c0, c1, c2, c3, c4, c5, outside = plane_values(fl, ix, start+lower, alpha_deg, used, linear, check)
            if check:
                flags |= _plane_flags(fl, ix, start+lower, alpha_deg, used, linear,
                                      outside)
            if lower != upper:
                v0, v1, v2, v3, v4, v5, outside = plane_values(fl, ix, start+upper, alpha_deg, used, linear, check)
                if check:
                    flags |= _plane_flags(fl, ix, start+upper, alpha_deg, used, linear, outside)
                weight = (clipped-speeds[start+lower])/(speeds[start+upper]-speeds[start+lower])
                c0 = c0 + weight*(v0-c0)
                c1 = c1 + weight*(v1-c1)
                c2 = c2 + weight*(v2-c2)
                c3 = c3 + weight*(v3-c3)
                c4 = c4 + weight*(v4-c4)
                c5 = c5 + weight*(v5-c5)
            t0 = t0 + c0
            t1 = t1 + c1
            t2 = t2 + c2
            t3 = t3 + c3
            t4 = t4 + c4
            t5 = t5 + c5
        if s == 0:
            used0, flags0 = used, flags
        elif s == 1:
            used1, flags1 = used, flags
        else:
            used2, flags2 = used, flags
    return t0, t1, t2, t3, t4, t5, used0, used1, used2, flags0, flags1, flags2


@dataclass(frozen=True)
class ExpandedDeflections:
    planes: dict
    interactions: list
    reference: object
    case_count: int
    audit_cases: list
    beta_deg: float = 0.

    def __post_init__(self):
        # Only the query alpha changes. Keep the two rudder signs independent.
        tables = {}
        for sign in (-1, 1):
            cases = sorted((r for r in self.interactions if np.sign(r["rudder"]) == sign),
                           key=lambda r: r["alpha"])
            if cases:
                residuals = np.array([r["residual"] for r in cases], dtype=float).T
                tables[sign] = (cases, table([r["alpha"] for r in cases], np.float64),
                                table([r["elevator"] for r in cases], np.float64),
                                tuple(table(column, np.float64) for column in residuals))
        object.__setattr__(self, "_interaction_tables", tables)
        object.__setattr__(self, "_speeds", {name: sorted(planes) for name, planes in self.planes.items()})
        # Every speed plane in SURFACES order, packed for surface_increments.
        speeds = [self._speeds[name] for name in SURFACES]
        floats, ints, _ = pack([self.planes[name][speed]._interpolator
                                for name, planes in zip(SURFACES, speeds) for speed in planes])
        counts = [len(planes) for planes in speeds]
        object.__setattr__(self, "_packed", (floats, ints, table(sum(speeds, []), np.float64),
                                             table(np.cumsum([0, *counts[:-1]]), np.int64),
                                             table(counts, np.int64)))
        # interaction_terms reproduces np.interp for strictly increasing grids only.
        object.__setattr__(self, "_interaction_exact", all(
            all(a < b for a, b in zip(grid[:-1], grid[1:])) for _, grid, _, _ in tables.values()))

    @property
    def surfaces(self):
        return {name: planes[25.] for name, planes in self.planes.items()}

    def increments_at(self, alpha_deg, beta_deg, control, *, deflection_policy="hold",
                      limits_deg=(5., 5., 5.), velocity_m_s=None, include_coverage=True):
        """Keep the same force calculation when the caller discards the diagnostic report."""
        if deflection_policy not in ("hold", "linear"):
            raise ValueError("Deflection policy must be hold or linear")
        if len(limits_deg) != 3 or not all(map(math.isfinite, limits_deg)) or not all(0 < v <= 45 for v in limits_deg):
            raise ValueError("Surface limits must contain three positive angles up to 45 degrees")
        speed = 25. if velocity_m_s is None else float(velocity_m_s)
        if not all(map(math.isfinite, (alpha_deg, beta_deg, speed))) or speed < 0:
            raise ValueError("Control lookup coordinates must be finite with nonnegative speed")
        for measured_speed in (10., 15., 25.):
            if abs(speed-measured_speed) < 1e-9:
                speed = measured_speed
        angles = []
        for field in SURFACES.values():
            angle = float(getattr(control, field)) * _RAD2DEG
            if not math.isfinite(angle):
                raise ValueError("Control deflections must be finite")
            angles.append(angle)
        linear = deflection_policy == "linear"
        result = surface_increments(
            *self._packed, float(alpha_deg), (angles[0], angles[1], angles[2]),
            (float(limits_deg[_LIMIT[0]]), float(limits_deg[_LIMIT[1]]), float(limits_deg[_LIMIT[2]])),
            speed, linear, bool(include_coverage))
        total, flags = list(result[:6]), result[9:]
        used_angles = dict(zip(SURFACES, result[6:9]))
        limits = dict(zip(("elevator", "aileron", "rudder"), limits_deg))
        names = list(SURFACES)
        active = [n for n, f in zip(names, flags) if f & ACTIVE]
        limited = [n for n, f in zip(names, flags) if f & LIMITED]
        velocity_held = [n for n, f in zip(names, flags) if f & VELOCITY_HELD]
        held = [n for n, f in zip(names, flags) if f & HELD]
        extrapolated = [n for n, f in zip(names, flags) if f & EXTRAPOLATED]
        interaction_applied = False
        interaction_exact = False
        de, dr = used_angles["elevator"], used_angles["rudder"]
        if de < 0 and dr != 0:
            cases, alpha, elevators, residuals = self._interaction_tables[1 if dr > 0 else -1]
            if self._interaction_exact:
                *value, measured_de = interaction_terms(float(alpha_deg), alpha, elevators, residuals)
            else:
                value = [_numpy_interp(alpha_deg, alpha, column) for column in residuals]
                measured_de = _numpy_interp(alpha_deg, alpha, elevators)
            elevator_fraction, rudder_fraction = min(1., de/measured_de), min(1., abs(dr)/15.)
            total = [s + v*elevator_fraction*rudder_fraction for s, v in zip(total, value)]
            interaction_applied = True
            interaction_exact = include_coverage and any(
                abs(alpha_deg-r["alpha"]) < 1e-9 and abs(de-r["elevator"]) < 1e-9
                and abs(dr-r["rudder"]) < 1e-9 and speed == 25. and beta_deg == 0.
                for r in cases)
        if not include_coverage:
            return dict(zip(BODY_COEFFICIENT_COLUMNS, total)), None
        beta_held = bool(active) and abs(beta_deg) > 1e-9
        coverage = {name: {"alpha_deg": [float(s.alpha_deg[0]), float(s.alpha_deg[-1])],
                           "deflection_deg": [float(s.deflection_deg[0]), float(s.deflection_deg[-1])],
                           "convex_hull_alpha_deflection_deg": s.hull.tolist(),
                           "measured_velocities_m_s": sorted(self.planes[name])}
                    for name, s in self.surfaces.items()}
        return dict(zip(BODY_COEFFICIENT_COLUMNS, total)), {
            "held_surfaces": held, "extrapolated_surfaces": extrapolated,
            "travel_limited_surfaces": limited, "velocity_held_surfaces": velocity_held,
            "deflection_policy": deflection_policy, "assumed_limits_deg": limits if deflection_policy == "linear" else None,
            "beta_held": beta_held, "beta_reference_deg": 0., "velocity_m_s": speed,
            "combined_surfaces_assumed_additive": len(active) > 1 and not interaction_exact,
            "interaction_residual_applied": interaction_applied, "interaction_at_measured_case": interaction_exact,
            "interaction_model": "alpha interpolation; bounded product of negative elevator and signed rudder fractions",
            "within_measured_coverage": not held and not beta_held and not extrapolated and not limited
                                        and not velocity_held and (not interaction_applied or interaction_exact),
            "coverage": coverage}


def _numpy_interp(x, xp, fp):
    return np.interp(x, xp, fp)


def load_expanded_deflections(path, reference):
    path = Path(path)
    metadata = json.loads(path.read_text())
    if metadata["model"] != "sparse_controls_v1":
        raise ValueError("Unknown expanded deflection model")
    source = path.parent/metadata["source"]
    if hashlib.sha256(source.read_bytes()).hexdigest() != metadata["source_sha256"]:
        raise ValueError("Expanded control source hash mismatch")
    with source.open(newline="") as stream:
        raw = list(csv.DictReader(stream))
    fields = ("alpha", "beta", "velocity", *SURFACES, *LOADS)
    rows, seen = [], set()
    for row in raw:
        if None in row or any(row.get(k) is None for k in fields):
            raise ValueError(f"Malformed expanded control case {row.get('case_id')}")
        r = {k: float(row[k]) for k in fields}
        if not np.isfinite(list(r.values())).all() or r["velocity"] <= 0:
            raise ValueError("Expanded control cases must be finite with positive speed")
        r["case_id"] = row["case_id"]
        key = tuple(r[k] for k in fields[:6])
        if key in seen:
            raise ValueError("Duplicate expanded control case")
        seen.add(key)
        rows.append(r)
    baselines = {(r["alpha"], r["beta"], r["velocity"]): r for r in rows
                 if all(r[k] == 0 for k in SURFACES)}
    samples = {name: {} for name in SURFACES}
    combinations, audit = [], []
    for r in rows:
        moved = [k for k in SURFACES if r[k] != 0]
        if r["beta"] != 0:
            if moved:
                raise ValueError("Nonzero-beta controls require a measured beta-dependent model")
            audit.append(r["case_id"])
            continue
        if not moved:
            continue
        condition = (r["alpha"], r["beta"], r["velocity"])
        if condition not in baselines:
            raise ValueError("Expanded case has no matching zero-deflection baseline")
        base = baselines[condition]
        scale = .5*reference.rho*r["velocity"]**2*reference.S*np.array([1, 1, 1, reference.b, reference.c, reference.b])
        delta = np.array([r[k]-base[k] for k in LOADS])/scale
        if len(moved) == 1:
            plane = samples[moved[0]].setdefault(r["velocity"], {})
            plane[(r["alpha"], r[moved[0]])] = delta
            plane[(r["alpha"], 0.)] = np.zeros(6)
        elif set(moved) == {"elevator", "rudder"} and r["velocity"] == 25. and r["elevator"] < 0 and abs(r["rudder"]) == 15:
            combinations.append((r, delta))
        else:
            raise ValueError("Unsupported measured surface interaction")
    planes = {name: {speed: SparseSurface(np.array(list(points)), np.array(list(points.values())))
                     for speed, points in speeds.items()} for name, speeds in samples.items()}
    if any(25. not in speeds for speeds in planes.values()):
        raise ValueError("Each surface requires a 25 m/s reference plane")
    interactions = []
    for r, measured in combinations:
        independent = sum((planes[name][25.].at(r["alpha"], r[name])[0] for name in ("elevator", "rudder")), np.zeros(6))
        interactions.append({**r, "residual": measured-independent})
    if len(interactions) != 4 or {r["alpha"] for r in interactions} != {0., 18.}:
        raise ValueError("Interaction model requires both rudder signs at alpha 0 and 18")
    return ExpandedDeflections(planes, interactions, reference, len(rows), audit)
