"""Aerodynamic database loading, interpolation, and dimensionalization."""

from __future__ import annotations

from bisect import bisect_right
import csv
import os
from dataclasses import dataclass
import re
from pathlib import Path

import numpy as np
from scipy.interpolate import RegularGridInterpolator

from ._fastmath import cross3, clip_scalar
from ._paths import frozen_lookup, resolved_path
from .params import AeroDBReference

BODY_COEFFICIENT_COLUMNS = ("cfx", "cfy", "cfz", "cmx", "cmy", "cmz")
WIND_COEFFICIENT_COLUMNS = ("cd", "cs", "cl", "cr", "cm", "cn")
COEFFICIENT_COLUMNS = BODY_COEFFICIENT_COLUMNS + WIND_COEFFICIENT_COLUMNS
_CACHE: dict[tuple, "AeroDatabase"] = {}


def _normalize_column_name(name: str) -> str:
    return name.strip().lower().lstrip("#").strip()


def _is_number(text: str) -> bool:
    try:
        float(text)
    except ValueError:
        return False
    return True


def _find_header_row(rows: list[list[str]]) -> int:
    for i, row in enumerate(rows):
        normalized = [_normalize_column_name(value) for value in row]
        has_alpha = any(name in normalized for name in ("alpha_deg", "alpha", "alpha(deg)"))
        has_beta = any(name in normalized for name in ("beta_deg", "beta", "beta(deg)"))
        has_body_coefficients = all(column in normalized for column in BODY_COEFFICIENT_COLUMNS)
        if has_alpha and has_beta and has_body_coefficients:
            return i
    raise ValueError("Could not find ADB header row with alpha, beta, and body coefficients")


def _find_column(column_index: dict[str, int], candidates: tuple[str, ...]) -> str:
    for candidate in candidates:
        if candidate in column_index:
            return candidate
    raise ValueError(f"Could not find any of these ADB columns: {candidates}")


def _metadata_from_rows(rows: list[list[str]]) -> dict[str, str]:
    metadata: dict[str, str] = {}
    for row in rows:
        clean = [value.strip() for value in row if value.strip()]
        if len(clean) < 2:
            continue
        key = clean[0].lstrip("#").strip()
        if not key or _is_number(key):
            continue
        metadata[key] = ",".join(clean[1:])
    return metadata


def _split_metadata_values(text: str) -> list[str]:
    values = []
    current = []
    depth = 0
    for char in text:
        if char == "(":
            depth += 1
        elif char == ")":
            depth = max(depth - 1, 0)
        if char == "," and depth == 0:
            value = "".join(current).strip()
            if value:
                values.append(value)
            current = []
            continue
        current.append(char)
    value = "".join(current).strip()
    if value:
        values.append(value)
    return values


def _metadata_key_values(metadata: dict[str, str]) -> dict[str, str]:
    parsed: dict[str, str] = {}
    direct_keys = {
        "rho",
        "density",
        "v",
        "velocity",
        "s",
        "area",
        "surface_area",
        "span",
        "b",
        "chord",
        "c",
        "moment_center_body_xyz",
        "new_moment_center_body_xyz",
        "old_moment_center_body_xyz",
    }
    for metadata_key, text in metadata.items():
        normalized_key = metadata_key.strip().lower()
        if normalized_key in direct_keys:
            parsed[normalized_key] = text.strip().strip('"')
        for item in _split_metadata_values(text):
            if "=" not in item:
                continue
            key, value = item.split("=", 1)
            parsed[key.strip().lower()] = value.strip().strip('"')
    return parsed


def _metadata_float(parsed: dict[str, str], keys: tuple[str, ...], name: str) -> float:
    for key in keys:
        value = parsed.get(key)
        if value is None:
            continue
        try:
            return float(value)
        except ValueError as exc:
            raise ValueError(f"Could not parse ADB metadata {name}: {value!r}") from exc
    raise ValueError(f"ADB metadata is missing required {name}")


def _metadata_vector(parsed: dict[str, str], keys: tuple[str, ...], name: str) -> np.ndarray:
    for key in keys:
        value = parsed.get(key)
        if value is None:
            continue
        numbers = re.findall(r"[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][-+]?\d+)?", value)
        if len(numbers) != 3:
            raise ValueError(f"Could not parse ADB metadata {name}: {value!r}")
        return np.array([float(number) for number in numbers])
    raise ValueError(f"ADB metadata is missing required {name}")


def reference_from_metadata(
    metadata: dict[str, str],
    fallback: AeroDBReference | None = None,
) -> AeroDBReference:
    """Build the ADB reference from Nondimit metadata.

    The delivered ADB CSV metadata is the source of truth. A fallback reference
    is used only when metadata is absent, not to override metadata values.
    """
    if not metadata:
        if fallback is not None:
            return fallback
        return AeroDBReference()

    parsed = _metadata_key_values(metadata)
    has_reference_metadata = any(
        key in parsed
        for key in (
            "rho",
            "density",
            "v",
            "velocity",
            "s",
            "area",
            "surface_area",
            "span",
            "b",
            "chord",
            "c",
            "moment_center_body_xyz",
            "new_moment_center_body_xyz",
            "old_moment_center_body_xyz",
        )
    )
    if not has_reference_metadata:
        if fallback is not None:
            return fallback
        return AeroDBReference()

    return AeroDBReference(
        rho=_metadata_float(parsed, ("rho", "density"), "density"),
        V_ref=_metadata_float(parsed, ("v", "velocity"), "reference velocity"),
        S=_metadata_float(parsed, ("s", "area", "surface_area"), "reference area"),
        b=_metadata_float(parsed, ("span", "b"), "reference span"),
        c=_metadata_float(parsed, ("chord", "c"), "reference chord"),
        moment_center_body_xyz=_metadata_vector(
            parsed,
            ("moment_center_body_xyz", "new_moment_center_body_xyz", "old_moment_center_body_xyz"),
            "moment center",
        ),
    )


@dataclass(frozen=True)
class AeroDatabase:
    alpha_grid_deg: np.ndarray
    beta_grid_deg: np.ndarray
    coefficient_tables: dict[str, np.ndarray]
    metadata: dict[str, str]
    reference: AeroDBReference

    def __post_init__(self):
        interpolators = {
            column: RegularGridInterpolator(
                (self.alpha_grid_deg, self.beta_grid_deg),
                table,
                bounds_error=True,
            )
            for column, table in self.coefficient_tables.items()
        }
        object.__setattr__(self, "_interpolators", interpolators)
        # Scalar fast path used every physics step. RegularGridInterpolator spends
        # most of a single-point call validating input, so the same bilinear formula
        # is evaluated here directly on Python floats, in the order scipy's
        # evaluate_linear_2d uses (bit-identical on x86-64; see test_fastmath).
        fast = self.alpha_grid_deg.size >= 2 and self.beta_grid_deg.size >= 2
        object.__setattr__(self, "_fast", None if not fast else (
            self.alpha_grid_deg.astype(float).tolist(),
            self.beta_grid_deg.astype(float).tolist(),
            [(column, np.asarray(table, dtype=float).tolist())
             for column, table in self.coefficient_tables.items()],
        ))

    @property
    def alpha_bounds_deg(self) -> tuple[float, float]:
        return float(self.alpha_grid_deg[0]), float(self.alpha_grid_deg[-1])

    @property
    def beta_bounds_deg(self) -> tuple[float, float]:
        return float(self.beta_grid_deg[0]), float(self.beta_grid_deg[-1])

    def coefficients_at(
        self,
        alpha_deg: float,
        beta_deg: float,
        *,
        clamp: bool = False,
    ) -> dict[str, float]:
        alpha_query = float(alpha_deg)
        beta_query = float(beta_deg)
        if clamp:
            alpha_query = clip_scalar(alpha_query, *self.alpha_bounds_deg)
            beta_query = clip_scalar(beta_query, *self.beta_bounds_deg)
        if self._fast is not None:
            return self._coefficients_fast(float(alpha_query), float(beta_query), alpha_deg, beta_deg)
        point = np.array([[alpha_query, beta_query]])
        try:
            return {
                column: float(interpolator(point)[0])
                for column, interpolator in self._interpolators.items()
            }
        except ValueError as exc:
            raise ValueError(
                "ADB interpolation requested outside alpha/beta bounds: "
                f"alpha={alpha_deg} deg in {self.alpha_bounds_deg}, "
                f"beta={beta_deg} deg in {self.beta_bounds_deg}"
            ) from exc

    def _coefficients_fast(self, alpha, beta, alpha_deg, beta_deg):
        alphas, betas, tables = self._fast
        if not (alphas[0] <= alpha <= alphas[-1] and betas[0] <= beta <= betas[-1]):
            raise ValueError(
                "ADB interpolation requested outside alpha/beta bounds: "
                f"alpha={alpha_deg} deg in {self.alpha_bounds_deg}, "
                f"beta={beta_deg} deg in {self.beta_bounds_deg}"
            )
        # Interval i with grid[i] <= x < grid[i+1]; the upper bound uses the last interval.
        i0 = min(bisect_right(alphas, alpha) - 1, len(alphas) - 2)
        i1 = min(bisect_right(betas, beta) - 1, len(betas) - 2)
        y0 = (alpha - alphas[i0]) / (alphas[i0 + 1] - alphas[i0])
        y1 = (beta - betas[i1]) / (betas[i1 + 1] - betas[i1])
        a, b = 1 - y0, 1 - y1
        result = {}
        for column, table in tables:
            row0, row1 = table[i0], table[i0 + 1]
            result[column] = (row0[i1] * a * b + row0[i1 + 1] * a * y1
                              + row1[i1] * y0 * b + row1[i1 + 1] * y0 * y1)
        return result


def load_aerodynamic_database(
    path: str | Path,
    reference: AeroDBReference | None = None,
) -> AeroDatabase:
    """Load a Nondimit-style coefficient CSV with optional metadata rows."""
    db_path = Path(path)
    with db_path.open(newline="") as csv_file:
        rows = list(csv.reader(csv_file))

    header_index = _find_header_row(rows)
    metadata = _metadata_from_rows(rows[:header_index])
    reference = reference_from_metadata(metadata, fallback=reference)
    header = [_normalize_column_name(value) for value in rows[header_index]]
    column_index = {name: i for i, name in enumerate(header)}
    alpha_name = _find_column(column_index, ("alpha_deg", "alpha", "alpha(deg)"))
    beta_name = _find_column(column_index, ("beta_deg", "beta", "beta(deg)"))
    available_coefficients = [column for column in COEFFICIENT_COLUMNS if column in column_index]

    numeric_rows = []
    for row in rows[header_index + 1 :]:
        if not row or not any(value.strip() for value in row):
            continue
        first = row[0].strip()
        if first.startswith("#"):
            continue
        if not _is_number(row[column_index[alpha_name]].strip()):
            continue
        numeric_rows.append(row)

    alpha_values = np.array([float(row[column_index[alpha_name]]) for row in numeric_rows])
    beta_values = np.array([float(row[column_index[beta_name]]) for row in numeric_rows])
    alpha_grid = np.unique(alpha_values)
    beta_grid = np.unique(beta_values)

    tables = {
        column: np.full((alpha_grid.size, beta_grid.size), np.nan)
        for column in available_coefficients
    }
    alpha_lookup = {value: i for i, value in enumerate(alpha_grid)}
    beta_lookup = {value: i for i, value in enumerate(beta_grid)}

    for row in numeric_rows:
        alpha = float(row[column_index[alpha_name]])
        beta = float(row[column_index[beta_name]])
        alpha_i = alpha_lookup[alpha]
        beta_i = beta_lookup[beta]
        for column in available_coefficients:
            tables[column][alpha_i, beta_i] = float(row[column_index[column]])

    missing = [
        column
        for column, table in tables.items()
        if np.any(~np.isfinite(table))
    ]
    if missing:
        raise ValueError(f"ADB grid is incomplete for columns: {missing}")

    return AeroDatabase(alpha_grid, beta_grid, tables, metadata, reference)


def _reference_cache_key(reference: AeroDBReference) -> tuple:
    return (
        reference.rho,
        reference.V_ref,
        reference.q,
        reference.S,
        reference.b,
        reference.c,
        tuple(reference.moment_center_body_xyz.tolist()),
    )


def load_aerodynamic_database_cached(
    path: str | Path,
    reference: AeroDBReference | None = None,
) -> AeroDatabase:
    return frozen_lookup(("aerodb", os.fspath(path), id(reference)),
                         lambda: _load_aerodynamic_database_checked(path, reference), keep=reference)


def _load_aerodynamic_database_checked(path, reference):
    db_path = resolved_path(path)
    stat = os.stat(db_path)
    key = (str(db_path), stat.st_mtime_ns, stat.st_size,
           _reference_cache_key(reference) if reference is not None else None)
    if key not in _CACHE:
        _CACHE[key] = load_aerodynamic_database(db_path, reference)
    return _CACHE[key]


def _dimensional_loads(coefficients, qbar, reference, shift_to_cg=True, cg_body_xyz=None):
    """dimensional_body_force_moment as float lists, with numpy's elementwise arithmetic."""
    scale = qbar * reference.S
    force = [scale * coefficients["cfx"], scale * coefficients["cfy"], scale * coefficients["cfz"]]
    moment = [scale * (reference.b * coefficients["cmx"]), scale * (reference.c * coefficients["cmy"]),
              scale * (reference.b * coefficients["cmz"])]
    if shift_to_cg:
        center = np.asarray(reference.moment_center_body_xyz, dtype=float).tolist()
        cg = [0.0, 0.0, 0.0] if cg_body_xyz is None else np.asarray(cg_body_xyz, dtype=float).tolist()
        r0, r1, r2 = (a - b for a, b in zip(center, cg))
        f0, f1, f2 = force
        moment = [moment[0] + (r1*f2 - r2*f1), moment[1] + (r2*f0 - r0*f2), moment[2] + (r0*f1 - r1*f0)]
    return force, moment


def dimensional_body_force_moment(
    coefficients: dict[str, float],
    qbar: float,
    reference: AeroDBReference,
    *,
    shift_to_cg: bool = True,
    cg_body_xyz: np.ndarray | None = None,
) -> tuple[np.ndarray, np.ndarray]:
    """Convert body-axis coefficients into dimensional loads.

    If requested, moments are shifted from the ADB moment center to the CG with
    M_CG = M_ref + cross(r_ref_to_cg, F_body), where r_ref_to_cg is
    reference.moment_center_body_xyz - cg_body_xyz in body axes.
    """
    force, moment = _dimensional_loads(coefficients, qbar, reference, shift_to_cg, cg_body_xyz)
    return np.array(force), np.array(moment)
