"""How the installed numpy and scipy builds round, for tests that compare with them.

The model's ports of scipy's brentq.c, its Delaunay point location and its linear
interpolation, and of numpy's ``interp``, evaluate every ``a*b + c`` as two rounded
operations, as C does without floating-point contraction. The numpy and scipy wheels
for Linux (x86-64 and aarch64) are compiled that way. The macOS arm64 wheels are not:
clang contracts ``a*b + c`` into one fused multiply-add (FMA, one rounding). In the
scipy 1.15.3 macOS arm64 wheel the C ``brentq`` contains three fused instructions
(``fmadd``, ``fmadd``, ``fnmsub``) where the Linux wheels contain none; ``_qhull``
and ``_interpnd`` contain 191 and 155 fused instructions against none on Linux, and
numpy 2.2.6's ``arr_interp`` contains two (llvm-objdump of the wheels).

So exact agreement is required where the installed build does not contract, which is
detected from its results on probe inputs (not from the platform name), and a
contracted build is checked against the same algorithm with its fused operations
emulated exactly, or within a rounding bound where emulation is impractical.

``brentq_c`` is ported from SciPy's ``scipy/optimize/Zeros/brentq.c`` (written by Charles
Harris; SciPy Developers; 3-clause BSD license, see THIRD_PARTY_NOTICES.md).
"""

from fractions import Fraction
import math

EPS = 2.0**-52


def fma(a, b, c):
    """a*b + c with one rounding (math.fma on Python >= 3.13, exact rationals before)."""
    if hasattr(math, "fma"):
        return math.fma(a, b, c)
    return float(Fraction(a)*Fraction(b) + Fraction(c))


# The three expressions of brentq.c that a contracting compiler fuses, as found in the
# macOS arm64 wheel's machine code:
#   "delta": xtol + rtol*fabs(xcur)               -> fmadd(rtol, |xcur|, xtol)
#   "extrapolation": fblk*dblk - fpre*dpre        -> fmadd(fblk, dblk, -(fpre*dpre))
#   "limit": 3*fabs(sbis) - delta                 -> fnmsub(3, |sbis|, delta)
UNCONTRACTED = frozenset()
MACOS_ARM64 = frozenset({"delta", "extrapolation", "limit"})


def brentq_c(f, xa, xb, xtol, rtol=4*EPS, maxiter=100, fused=UNCONTRACTED):
    """scipy/optimize/Zeros/brentq.c (scipy 1.15-1.18, unchanged), with ``fused``
    expressions evaluated as one FMA. Returns the root; raises like scipy."""
    xpre, xcur = float(xa), float(xb)
    xblk = fblk = spre = scur = 0.
    fpre = f(xpre)
    fcur = f(xcur)
    if fpre == 0:
        return xpre
    if fcur == 0:
        return xcur
    if math.copysign(1., fpre) == math.copysign(1., fcur):
        raise ValueError("f(a) and f(b) must have different signs")
    for _ in range(maxiter):
        if fpre != 0 and fcur != 0 and math.copysign(1., fpre) != math.copysign(1., fcur):
            xblk, fblk = xpre, fpre
            spre = scur = xcur - xpre
        if abs(fblk) < abs(fcur):
            xpre, xcur, xblk = xcur, xblk, xcur
            fpre, fcur, fblk = fcur, fblk, fcur
        delta = (fma(rtol, abs(xcur), xtol) if "delta" in fused else xtol + rtol*abs(xcur))/2
        sbis = (xblk - xcur)/2
        if fcur == 0 or abs(sbis) < delta:
            return xcur
        if abs(spre) > delta and abs(fcur) < abs(fpre):
            if xpre == xblk:
                stry = -fcur*(xcur - xpre)/(fcur - fpre)
            else:
                dpre = (fpre - fcur)/(xpre - xcur)
                dblk = (fblk - fcur)/(xblk - xcur)
                if "extrapolation" in fused:
                    numerator = fma(fblk, dblk, -(fpre*dpre))
                else:
                    numerator = fblk*dblk - fpre*dpre
                stry = -fcur*numerator/(dblk*dpre*(fblk - fpre))
            limit = fma(3., abs(sbis), -delta) if "limit" in fused else 3*abs(sbis) - delta
            if 2*abs(stry) < (abs(spre) if abs(spre) < limit else limit):  # C MIN
                spre, scur = scur, stry
            else:
                spre = scur = sbis
        else:
            spre = scur = sbis
        xpre, fpre = xcur, fcur
        xcur += scur if abs(scur) > delta else (delta if sbis > 0 else -delta)
        fcur = f(xcur)
    raise RuntimeError(f"Failed to converge after {maxiter} iterations.")


def cubic(a, b, c):
    """a*(x-b)^3 + c*(x-b) with multiplications only, so it rounds the same everywhere."""
    return lambda x: a*((x - b)*(x - b)*(x - b)) + c*(x - b)


def quadratic_product(a, b, c):
    return lambda x: (x*x - a)*(x + c) + b


# Deterministic regression cases: (function, bracket, xtol, root without contraction,
# root with the macOS arm64 contraction). Only + - * / so the roots are platform-independent.
BRENTQ_REGRESSION = [
    (quadratic_product(0.24893458508806693, -1.9292590739323057, 3.8032865291744513), 0., 5., 1e-5,
     0.8164246392707546, 0.8164246392707547),
    (cubic(0.7184872714930493, -0.3816142679501473, 3.1665666506728334), -10., 10., 1e-5,
     -0.3816140292867905, -0.38161402928679045),
    (quadratic_product(1.166854402688302, 0.8718266522236346, 0.7944980744533326), 0., 5., 2e-12,
     0.783905056684862, 0.7839050566848619),
    (cubic(0.40064941297631373, 0.11383138361244516, 0.7083087860750586), -10., 10., 1e-5,
     0.1138293840610529, 0.11382938406105293),
]


def scipy_brentq_fused():
    """Which brentq.c expressions the installed scipy build fuses (from the regression cases)."""
    from scipy.optimize import brentq
    f, lo, hi, xtol, plain, contracted = BRENTQ_REGRESSION[0]
    root = brentq(f, lo, hi, xtol=xtol)
    if root == plain:
        return UNCONTRACTED
    if root == contracted:
        return MACOS_ARM64
    raise AssertionError(f"scipy.optimize.brentq rounds unlike any known build: {root!r}")


# np.interp computes slope*(x - xp[j]) + fp[j]; this point rounds differently when fused.
_INTERP_PROBE = ([0.0, 1.0], [-3.656357558875988, 3.4743373693723267], 0.763774618976614)


def numpy_interp_contracted():
    import numpy as np
    xp, fp, x = _INTERP_PROBE
    value = float(np.interp(x, xp, fp))
    slope = (fp[1] - fp[0])/(xp[1] - xp[0])
    if value == slope*(x - xp[0]) + fp[0]:
        return False
    if value == fma(slope, x - xp[0], fp[0]):
        return True
    raise AssertionError(f"np.interp rounds unlike any known build: {value!r}")


def scipy_contracted():
    """Whether the installed scipy's compiled code contracts (all its modules share the flags)."""
    return bool(scipy_brentq_fused())
