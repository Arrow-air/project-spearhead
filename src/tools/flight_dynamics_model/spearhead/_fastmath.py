"""Small-vector helpers for code that runs every physics step.

numpy's general routines cost far more per call than the arithmetic on a
3-vector or a scalar. These helpers perform the same floating-point
operations in the same order, so results are identical to the numpy calls
they replace (checked in tests/test_fastmath.py).

``interp_span`` is ported from NumPy's ``arr_interp`` (NumPy Developers) and the
``brentq_*`` functions from SciPy's ``scipy/optimize/Zeros/brentq.c`` (written by Charles
Harris; SciPy Developers), both under the 3-clause BSD license; see THIRD_PARTY_NOTICES.md.
"""

import math

import numpy as np

from ._jit import kernel, python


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


@kernel
def max2(a, b):
    """Python's ``max(a, b)``: ``a`` unless ``b > a`` (NaN and signed zeros included)."""
    return b if b > a else a


@kernel
def min2(a, b):
    """Python's ``min(a, b)``: ``a`` unless ``b < a``."""
    return b if b < a else a


@kernel
def clip2(value, lower, upper):
    """``clip_scalar`` for floats, as a kernel."""
    return min2(max2(value, lower), upper)


@kernel
def bisect_left_span(values, start, count, x):
    """``bisect.bisect_left(values[start:start+count], x)``."""
    lo, hi = 0, count
    while lo < hi:
        mid = (lo + hi)//2
        if values[start + mid] < x:
            lo = mid + 1
        else:
            hi = mid
    return lo


@kernel
def bisect_right_span(values, start, count, x):
    """``bisect.bisect_right(values[start:start+count], x)``."""
    lo, hi = 0, count
    while lo < hi:
        mid = (lo + hi)//2
        if x < values[start + mid]:
            hi = mid
        else:
            lo = mid + 1
    return lo


@kernel
def interp_span(x, xp, fp, start, count, has_right, right):
    """``interp_scalar`` on ``xp[start:start+count]`` and ``fp[start:start+count]``."""
    if x != x:
        return x
    last = start + count - 1
    if x > xp[last]:
        return right if has_right else fp[last]
    if x < xp[start]:
        return fp[start]
    j = start + bisect_right_span(xp, start, count, x) - 1
    if j == last or xp[j] == x:
        return fp[j]
    slope = (fp[j + 1] - fp[j]) / (xp[j + 1] - xp[j])
    result = slope*(x - xp[j]) + fp[j]
    if result != result:  # NaN in one direction: try the other, as numpy does.
        result = slope*(x - xp[j + 1]) + fp[j + 1]
        if result != result and fp[j] == fp[j + 1]:
            result = fp[j]
    return result


def interp_scalar(x, xp, fp, right=None) -> float:
    """``float(np.interp(x, xp, fp, right=right))`` for a scalar ``x``, same arithmetic.

    ``xp`` and ``fp`` are lists of floats with ``xp`` strictly increasing (as numpy
    requires). Below ``xp[0]`` the result is ``fp[0]``; above ``xp[-1]`` it is
    ``right``, or ``fp[-1]`` when ``right`` is None.
    """
    if x != x:
        return x
    return _interpreted["interp_span"](x, xp, fp, 0, len(xp), right is not None,
                                       0. if right is None else float(right))


class _Interpreted(dict):
    """Interpreted kernel forms, resolved on first use (after this module has loaded)."""

    def __missing__(self, name):
        self[name] = python(globals()[name])
        return self[name]


_interpreted = _Interpreted()

BRENTQ_RTOL = 4 * float(np.finfo(float).eps)  # scipy.optimize.brentq's default rtol
BRENTQ_OK, BRENTQ_NAN, BRENTQ_SIGN, BRENTQ_MAXITER, BRENTQ_CONTINUE = 0, 1, 2, 3, 4

# scipy's brentq.c, split so that the caller evaluates the function (reverse communication):
# a compiled caller can then call its function directly, which Numba compiles and caches,
# instead of receiving it as an argument. ``brentq`` below is the driver for Python
# functions; pusher._steady_rpm is the same driver for the pusher residual. The state is
# (xpre, xcur, xblk, fpre, fcur, fblk, spre, scur) with brentq.c's names.


@kernel
def brentq_start(xa, fa, xb, fb):
    """After f(a) and f(b): (x, BRENTQ_OK) for a zero at an end, (b, BRENTQ_SIGN), or
    (b, BRENTQ_CONTINUE) with the initial state ``brentq_state(xa, fa, xb, fb)``."""
    if fa == 0:
        return xa, BRENTQ_OK
    if fb == 0:
        return xb, BRENTQ_OK
    if math.copysign(1., fa) == math.copysign(1., fb):
        return xb, BRENTQ_SIGN
    return xb, BRENTQ_CONTINUE


@kernel
def brentq_state(xa, fa, xb, fb):
    return xa, xb, 0., fa, fb, 0., 0., 0.


@kernel
def brentq_iterate(state, xtol, rtol):
    """One pass of brentq.c's loop: (True, state) when state[1] is the root, else (False,
    state) with the next abscissa in state[1], whose function value goes to brentq_update."""
    xpre, xcur, xblk, fpre, fcur, fblk, spre, scur = state
    if fpre != 0 and fcur != 0 and math.copysign(1., fpre) != math.copysign(1., fcur):
        xblk = xpre
        fblk = fpre
        spre = scur = xcur - xpre
    if abs(fblk) < abs(fcur):
        xpre = xcur
        xcur = xblk
        xblk = xpre
        fpre = fcur
        fcur = fblk
        fblk = fpre
    delta = (xtol + rtol*abs(xcur))/2
    sbis = (xblk - xcur)/2
    if fcur == 0 or abs(sbis) < delta:
        return True, (xpre, xcur, xblk, fpre, fcur, fblk, spre, scur)
    if abs(spre) > delta and abs(fcur) < abs(fpre):
        if xpre == xblk:
            stry = -fcur*(xcur - xpre)/(fcur - fpre)  # interpolate
        else:
            dpre = (fpre - fcur)/(xpre - xcur)  # extrapolate
            dblk = (fblk - fcur)/(xblk - xcur)
            stry = -fcur*(fblk*dblk - fpre*dpre)/(dblk*dpre*(fblk - fpre))
        limit_a, limit_b = abs(spre), 3*abs(sbis) - delta
        if 2*abs(stry) < (limit_a if limit_a < limit_b else limit_b):
            spre = scur  # good short step
            scur = stry
        else:
            spre = sbis
            scur = sbis
    else:
        spre = sbis
        scur = sbis
    xpre = xcur
    fpre = fcur
    if abs(scur) > delta:
        xcur += scur
    else:
        xcur += (delta if sbis > 0 else -delta)
    return False, (xpre, xcur, xblk, fpre, fcur, fblk, spre, scur)


@kernel
def brentq_update(state, fcur):
    xpre, xcur, xblk, fpre, _, fblk, spre, scur = state
    return xpre, xcur, xblk, fpre, fcur, fblk, spre, scur


def brentq_result(x, status, maxiter=100):
    """The root, or scipy's exception for a failed solver status (BRENTQ_*)."""
    if status == BRENTQ_OK:
        return x
    if status == BRENTQ_NAN:
        raise ValueError(f"The function value at x={x} is NaN; solver cannot continue.")
    if status == BRENTQ_SIGN:
        raise ValueError("f(a) and f(b) must have different signs")
    raise RuntimeError(f"Failed to converge after {maxiter} iterations.")


def brentq(f, xa, xb, xtol, rtol=BRENTQ_RTOL, maxiter=100):
    """``scipy.optimize.brentq(f, xa, xb, xtol=xtol)``, step for step.

    Follows scipy/optimize/Zeros/brentq.c (Charles Harris) operation by operation,
    including its signed-zero tests, the NaN check of the Python wrapper and the same
    exceptions, so the root is the same double as scipy's.
    """
    def call(x):
        fx = float(f(x))
        if fx != fx:
            raise ValueError(f"The function value at x={x} is NaN; solver cannot continue.")
        return fx

    start, iterate, update = (_interpreted[name] for name in ("brentq_start", "brentq_iterate", "brentq_update"))
    xa, xb = float(xa), float(xb)
    fa = call(xa)
    fb = call(xb)
    x, status = start(xa, fa, xb, fb)
    if status != BRENTQ_CONTINUE:
        return brentq_result(x, status, maxiter)
    state = _interpreted["brentq_state"](xa, fa, xb, fb)
    for _ in range(maxiter):
        done, state = iterate(state, xtol, rtol)
        if done:
            return state[1]
        state = update(state, call(state[1]))
    return brentq_result(state[1], BRENTQ_MAXITER, maxiter)
