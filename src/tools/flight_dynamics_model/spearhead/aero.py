"""Aerodynamic models.

The selected alpha/beta database supplies base loads. Partial measured control
increments replace provisional controls when supplied. Rate derivatives remain
provisional, and the original derivative model is available as a fallback.

``rho`` is the density of the air around the aircraft (default: ``params.rho``). It enters once, in the
dynamic pressure; every table is a coefficient normalized with its own CFD density. Speeds are true
airspeeds relative to the air, never ground speed.
"""

import math
from pathlib import Path

import os

import numpy as np

from ._fastmath import clip_scalar
from ._paths import frozen_lookup
from .aerodb import _dimensional_loads, dimensional_body_force_moment, load_aerodynamic_database_cached
from .controls import Control
from .deflections import load_deflection_database_cached
from .params import AircraftParams


def aero_model_placeholder(
    v_b: np.ndarray,
    omega_b: np.ndarray,
    control: Control,
    params: AircraftParams,
    rho: float | None = None,
) -> tuple[np.ndarray, np.ndarray, dict[str, float | dict[str, float]]]:
    """Compute placeholder aerodynamic forces and moments in body axes."""
    u, v, w = v_b
    p, q, r = omega_b

    V_raw = np.linalg.norm(v_b)
    V = max(V_raw, params.Vmin)
    alpha = np.arctan2(w, u)
    beta = np.arcsin(np.clip(v / V, -1.0, 1.0))
    alpha_eff = np.clip(alpha, -params.alpha_limit, params.alpha_limit)
    beta_eff = np.clip(beta, -params.beta_limit, params.beta_limit)
    # Vmin regularizes rate normalization, not dynamic pressure at rest.
    qbar = 0.5 * (params.rho if rho is None else rho) * V_raw**2

    p_hat = p * params.bref / (2.0 * V)
    q_hat = q * params.cref / (2.0 * V)
    r_hat = r * params.bref / (2.0 * V)

    d = params.aero
    CL = d.CL0 + d.CLalpha * alpha_eff + d.CLde * control.de
    CD = d.CD0 + d.k * CL**2
    CY = d.CYbeta * beta_eff + d.CYdr * control.dr
    Cl = d.Clbeta * beta_eff + d.Clda * control.da + d.Clp * p_hat + d.Clr * r_hat
    Cm = d.Cm0 + d.Cmalpha * alpha_eff + d.Cmde * control.de + d.Cmq * q_hat
    Cn = d.Cnbeta * beta_eff + d.Cndr * control.dr + d.Cnp * p_hat + d.Cnr * r_hat

    CX = -CD * np.cos(alpha_eff) + CL * np.sin(alpha_eff)
    CZ = -CD * np.sin(alpha_eff) - CL * np.cos(alpha_eff)

    F_aero_b = qbar * params.Sref * np.array([CX, CY, CZ])
    M_aero_b = qbar * params.Sref * np.array(
        [params.bref * Cl, params.cref * Cm, params.bref * Cn]
    )

    info = {
        "alpha": alpha,
        "beta": beta,
        "V": V_raw,
        "qbar": qbar,
        "coefficients": {
            "CL": CL,
            "CD": CD,
            "CY": CY,
            "Cl": Cl,
            "Cm": Cm,
            "Cn": Cn,
            "CX": CX,
            "CZ": CZ,
        },
    }
    return F_aero_b, M_aero_b, info


# numpy's rad2deg multiplies by this same double constant.
_RAD2DEG = 180.0 / math.pi


def _rate_increment_loads(alpha, V, qbar, p, q, r, de, da, dr, params):
    """Provisional control and rate increments as float lists (see the wrapper below)."""
    p_hat = p * params.bref / (2.0 * V)
    q_hat = q * params.cref / (2.0 * V)
    r_hat = r * params.bref / (2.0 * V)

    d = params.aero
    CL = d.CLde * de
    CY = d.CYdr * dr
    Cl = d.Clda * da + d.Clp * p_hat + d.Clr * r_hat
    Cm = d.Cmde * de + d.Cmq * q_hat
    Cn = d.Cndr * dr + d.Cnp * p_hat + d.Cnr * r_hat

    if CL == 0:
        # With measured controls CL is a signed zero, so CX and CZ are signed zeros whose
        # signs only need the signs of sin and cos, which math and numpy agree on.
        CX = CL * math.sin(alpha)
        CZ = -CL * math.cos(alpha)
    else:
        CX = CL * float(np.sin(alpha))
        CZ = -CL * float(np.cos(alpha))

    scale = qbar * params.Sref
    force = [scale * CX, scale * CY, scale * CZ]
    moment = [scale * (params.bref * Cl), scale * (params.cref * Cm), scale * (params.bref * Cn)]
    return force, moment, {"CX": CX, "CY": CY, "CZ": CZ, "Cl": Cl, "Cm": Cm, "Cn": Cn}


def _placeholder_control_rate_increment(
    alpha: float,
    V: float,
    qbar: float,
    omega_b: np.ndarray,
    control: Control,
    params: AircraftParams,
) -> tuple[np.ndarray, np.ndarray, dict[str, float]]:
    """Return provisional increments not present in ADB v1.1.

    These are not validated control-surface or damping data. They preserve the
    old model's ability to respond to controls/rates without baking those terms
    into the alpha-beta ADB interpolation.
    """
    p, q, r = (float(value) for value in omega_b)
    force, moment, coefficients = _rate_increment_loads(float(alpha), V, qbar, p, q, r,
                                                        control.de, control.da, control.dr, params)
    return np.array(force), np.array(moment), coefficients


def _adb_state(v_b, omega_b, control, params, include_coverage, rho=None):
    """Air data, base and measured control coefficients shared by both ADB entry points.

    Floats throughout; the operations are numpy's (norm as sqrt of the BLAS dot
    product, arctan2/arcsin through numpy, pow as in numpy scalars), so the values
    equal the former numpy-scalar calculation.
    """
    vector = np.asarray(v_b, dtype=float).ravel(order="K")
    u, v, w = vector.tolist()
    V_raw = math.sqrt(vector.dot(vector))
    V = max(V_raw, params.Vmin)
    alpha = float(np.arctan2(w, u))
    beta = float(np.arcsin(clip_scalar(v / V, -1.0, 1.0)))
    qbar = 0.5 * (params.rho if rho is None else rho) * V_raw**2

    database = load_aerodynamic_database_cached(params.aero_database_path, params.aerodb_reference)
    alpha_deg, beta_deg = alpha * _RAD2DEG, beta * _RAD2DEG
    # np.float64 keeps the wording of out-of-range errors unchanged.
    coefficients = database.coefficients_at(np.float64(alpha_deg), np.float64(beta_deg),
                                            clamp=params.aero_database_clamp)
    total_coefficients = dict(coefficients)
    if params.tail_increment is not None:
        for key, delta in zip(("cfx", "cfz", "cmy"), params.tail_increment.at(V_raw, alpha_deg)[0]):
            total_coefficients[key] += delta
    control_coefficients = {}
    coverage = None
    measured = params.deflection_database_path is not None
    if measured:
        deflections = load_deflection_database_cached(params.deflection_database_path, database.reference)
        control_coefficients, coverage = deflections.increments_at(
            alpha_deg, beta_deg, control,
            deflection_policy=params.control_deflection_policy,
            limits_deg=params.control_surface_limits_deg,
            velocity_m_s=V_raw, include_coverage=include_coverage,
        )
        for key, value in control_coefficients.items():
            total_coefficients[key] += value
    return (alpha, beta, V_raw, V, qbar, database, coefficients, total_coefficients, control_coefficients,
            coverage, measured)


def _adb_loads(v_b, omega_b, control, params, rho=None):
    """aero_model_adb's force and moment as float lists, without the diagnostic report."""
    alpha, _, _, V, qbar, database, _, total_coefficients, _, _, measured = _adb_state(
        v_b, omega_b, control, params, include_coverage=False, rho=rho)
    force, moment = _dimensional_loads(total_coefficients, qbar, database.reference,
                                       params.shift_adb_moments_to_cg, params.cg_body_xyz)
    p, q, r = (float(value) for value in omega_b)
    # Measured controls replace all provisional control terms. Rate terms remain.
    de, da, dr = (0.0, 0.0, 0.0) if measured else (control.de, control.da, control.dr)
    increment_force, increment_moment, _ = _rate_increment_loads(alpha, V, qbar, p, q, r, de, da, dr, params)
    return ([a + b for a, b in zip(force, increment_force)],
            [a + b for a, b in zip(moment, increment_moment)])


def aero_model_adb(
    v_b: np.ndarray,
    omega_b: np.ndarray,
    control: Control,
    params: AircraftParams,
    *, include_info: bool = True, rho: float | None = None,
) -> tuple[np.ndarray, np.ndarray, dict[str, float | str | dict[str, float]]]:
    """Compute selected base loads, measured/provisional controls and rate terms."""
    if not include_info:
        force, moment = _adb_loads(v_b, omega_b, control, params, rho)
        return np.array(force), np.array(moment), {}
    (alpha, beta, V_raw, V, qbar, database, coefficients, total_coefficients, control_coefficients,
     coverage, measured) = _adb_state(v_b, omega_b, control, params, include_coverage=True, rho=rho)
    provisional_control = Control(de=0.0, da=0.0, dr=0.0, throttle=control.throttle) if measured else control
    F_adb_b, M_adb_b = dimensional_body_force_moment(
        total_coefficients,
        qbar,
        database.reference,
        shift_to_cg=params.shift_adb_moments_to_cg,
        cg_body_xyz=params.cg_body_xyz,
    )
    F_increment_b, M_increment_b, increment_coefficients = _placeholder_control_rate_increment(
        alpha,
        V,
        qbar,
        omega_b,
        provisional_control,
        params,
    )
    info = {
        "source": params.aero_database_version,
        "alpha": np.float64(alpha),
        "beta": np.float64(beta),
        "V": np.float64(V_raw),
        "qbar": np.float64(qbar),
        "database_path": str(Path(params.aero_database_path)),
        "coefficients": coefficients,
        "body_coefficients_with_controls": total_coefficients,
        "measured_control_increment_coefficients": control_coefficients,
        "control_data_coverage": coverage,
        "tail_increment_coverage": (None if params.tail_increment is None
                                    else params.tail_increment.coverage(V_raw, alpha * _RAD2DEG)),
        "control_source": "measured_increment_csv" if coverage is not None else "provisional_derivatives",
        "rate_source": "provisional_derivatives",
        "provisional_increment_coefficients": increment_coefficients,
    }
    return F_adb_b + F_increment_b, M_adb_b + M_increment_b, info


def _uses_database(params):
    return params.use_aero_database and frozen_lookup(("exists", os.fspath(params.aero_database_path)),
                                                      lambda: os.path.exists(params.aero_database_path))


def aero_loads(v_b, omega_b, control, params, rho=None):
    """Aerodynamic force and moment (body axes) as float lists, for the integrator.

    The same calculation as aero_model without its diagnostic report.
    """
    if _uses_database(params):
        return _adb_loads(v_b, omega_b, control, params, rho)
    force, moment, _ = aero_model_placeholder(v_b, omega_b, control, params, rho)
    return force.tolist(), moment.tolist()


def aero_model(
    v_b: np.ndarray,
    omega_b: np.ndarray,
    control: Control,
    params: AircraftParams,
    *, include_info: bool = True, rho: float | None = None,
) -> tuple[np.ndarray, np.ndarray, dict[str, float | str | dict[str, float]]]:
    """Compute aerodynamic loads from the selected database when available."""
    if _uses_database(params):
        return aero_model_adb(v_b, omega_b, control, params, include_info=include_info, rho=rho)

    F_aero_b, M_aero_b, info = aero_model_placeholder(v_b, omega_b, control, params, rho)
    info["source"] = "placeholder_derivative_fallback"
    return F_aero_b, M_aero_b, info
