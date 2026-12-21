"""Rotation utilities for 3-2-1 Euler angles."""

import numpy as np


def euler_trig(phi: float, theta: float) -> tuple[float, float, float, float]:
    """cos and sin of roll and pitch (numpy's), shared by the DCM and the rate conversion."""
    return float(np.cos(phi)), float(np.sin(phi)), float(np.cos(theta)), float(np.sin(theta))


def _dcm(cphi, sphi, ctheta, stheta, cpsi, spsi):
    return [
        [ctheta * cpsi, sphi * stheta * cpsi - cphi * spsi, cphi * stheta * cpsi + sphi * spsi],
        [ctheta * spsi, sphi * stheta * spsi + cphi * cpsi, cphi * stheta * spsi - sphi * cpsi],
        [-stheta, sphi * ctheta, cphi * ctheta],
    ]


def euler_body_to_ned(phi: float, theta: float, psi: float) -> np.ndarray:
    """Return the DCM that rotates body-frame vectors into NED."""
    return np.array(_dcm(*euler_trig(phi, theta), float(np.cos(psi)), float(np.sin(psi))))


def euler_frame(phi: float, theta: float, psi: float):
    """The DCM and the roll/pitch trigonometry it was built from (for euler_rates)."""
    trig = euler_trig(phi, theta)
    return np.array(_dcm(*trig, float(np.cos(psi)), float(np.sin(psi)))), trig


def euler_rates(p: float, q: float, r: float, theta: float, trig) -> list[float]:
    """3-2-1 Euler angle rates from body rates, given euler_trig(phi, theta)."""
    cphi, sphi, ctheta, _ = trig
    if abs(ctheta) < 1e-6:
        raise ValueError("Euler angle rate conversion is singular near theta = +/- 90 deg")
    ttheta = float(np.tan(theta))
    return [
        p + sphi * ttheta * q + cphi * ttheta * r,
        cphi * q - sphi * r,
        (sphi * q + cphi * r) / ctheta,
    ]


def body_rates_to_euler_rates(phi: float, theta: float, omega_b: np.ndarray) -> np.ndarray:
    """Convert body rates [p, q, r] to 3-2-1 Euler angle rates."""
    p, q, r = (float(value) for value in omega_b)
    return np.array(euler_rates(p, q, r, theta, euler_trig(phi, theta)))
