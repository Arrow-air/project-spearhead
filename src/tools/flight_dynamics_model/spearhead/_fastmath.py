"""Small-vector helpers for code that runs every physics step.

numpy's general routines cost far more per call than the arithmetic on a
3-vector or a scalar. These helpers perform the same floating-point
operations in the same order, so results are identical to the numpy calls
they replace (checked in tests/test_fastmath.py).
"""

import numpy as np


def _three(vector):
    values = vector.tolist() if type(vector) is np.ndarray else [float(value) for value in vector]
    if len(values) != 3:
        raise ValueError("cross3 needs 3-vectors")
    return values


def cross3(a, b) -> np.ndarray:
    """``np.cross(a, b)`` for two 3-vectors (float64), same arithmetic."""
    a0, a1, a2 = _three(a)
    b0, b1, b2 = _three(b)
    return np.array([a1*b2 - a2*b1, a2*b0 - a0*b2, a0*b1 - a1*b0])


def clip_scalar(value, lower, upper) -> float:
    """``float(np.clip(value, lower, upper))`` for a scalar with non-NaN bounds."""
    return float(min(max(value, lower), upper))
