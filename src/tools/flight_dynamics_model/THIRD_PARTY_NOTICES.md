# Third-party notices

The flight dynamics model contains code ported from SciPy and NumPy. Ported means that
the algorithm and its floating-point operations were rewritten in Python, operation for
operation, so that the model gives exactly the results of the installed SciPy or NumPy
(see [Real-time performance](docs/realtime_performance.md)); no SciPy or NumPy source
file is copied. Both projects are distributed under the 3-clause BSD license, whose
conditions apply to these parts. The text of each license is reproduced below.

Runtime dependencies installed with pip (numpy, scipy, matplotlib, PyYAML, nicegui,
plotly, pymavlink and, optionally, numba and llvmlite) are not part of this source; each
installed package carries its own license files in its `*.dist-info` directory, including
in the hosted Docker image. Numba and llvmlite are BSD 2-clause; llvmlite contains LLVM,
which is under the Apache License 2.0 with LLVM exceptions.

## Ported code

| Model source | Ported from | Upstream author / copyright | Upstream version checked |
|---|---|---|---|
| `spearhead/_simplex.py`: `_distplane`, `_walk` (lifting the point, the walk over the lifted paraboloid and the directed search), `_bruteforce`, `_coordinates` (barycentric coordinates), `find`, `contains` | `scipy/spatial/_qhull.pyx`: `_lift_point`, `_distplane`, `_find_simplex`, `_find_simplex_directed`, `_find_simplex_bruteforce`, `_barycentric_coordinates`, `_barycentric_inside`, `_barycentric_coordinate_single`, `Delaunay.find_simplex` | Copyright (C) Pauli Virtanen, 2010; distributed under the same BSD license as SciPy | SciPy 1.18.1 (commit e4e854eaa8f18d807cd3496028e257e36caa93cc); these functions are identical in 1.15.3 |
| `spearhead/_simplex.py`: `interpolate` | `scipy/interpolate/_interpnd.pyx`: `LinearNDInterpolator._do_evaluate` (tolerances `100*DBL_EPSILON` and `sqrt(DBL_EPSILON)`, the barycentric sum) | Copyright (C) Pauli Virtanen, 2010; distributed under the same BSD license as SciPy | SciPy 1.18.1; same algorithm in 1.15.3 (1.18 only adds the `simplex_tolerance` argument, default 1) |
| `spearhead/_fastmath.py`: `brentq_start`, `brentq_iterate`, `brentq_update`, `brentq`; `tests/_arithmetic.py`: `brentq_c` | `scipy/optimize/Zeros/brentq.c` and the NaN check and messages of `scipy.optimize.brentq` | Written by Charles Harris; SciPy Developers | SciPy 1.18.1; `brentq.c` is byte-identical in 1.15.3 |
| `spearhead/_fastmath.py`: `interp_span`, `interp_scalar` | `numpy/_core/src/multiarray/compiled_base.c`: `arr_interp` (scalar case, including its NaN fallback) | NumPy Developers | NumPy 2.5.5 |

Why: one call of the scipy or numpy routine for a single point costs several
microseconds of argument handling, and the model needs one per Runge-Kutta stage for each
control surface and speed plane. The triangulations themselves are still built by SciPy
(Qhull) at load time; Qhull's code is not ported.

How equivalence is kept: the tests compare the ported code with the installed SciPy and
NumPy on every run of the suite (`tests/test_simplex.py`, `tests/test_fastmath.py`):
bit for bit where the installed build evaluates `a*b + c` with two roundings (the Linux
wheels, x86-64 and aarch64), and, where the build fuses them (the macOS arm64 wheels), as
that same algorithm with the fused operations (`tests/_arithmetic.py`). A SciPy or NumPy
release that changes these algorithms makes those tests fail.

## SciPy license

Copyright (c) 2001-2002 Enthought, Inc. 2003, SciPy Developers.
All rights reserved.

Redistribution and use in source and binary forms, with or without
modification, are permitted provided that the following conditions
are met:

1. Redistributions of source code must retain the above copyright
   notice, this list of conditions and the following disclaimer.

2. Redistributions in binary form must reproduce the above
   copyright notice, this list of conditions and the following
   disclaimer in the documentation and/or other materials provided
   with the distribution.

3. Neither the name of the copyright holder nor the names of its
   contributors may be used to endorse or promote products derived
   from this software without specific prior written permission.

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS
"AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT
LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR
A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT
OWNER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL,
SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT
LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE,
DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY
THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT
(INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.

## NumPy license

Copyright (c) 2005-2025, NumPy Developers.
All rights reserved.

Redistribution and use in source and binary forms, with or without
modification, are permitted provided that the following conditions are
met:

    * Redistributions of source code must retain the above copyright
       notice, this list of conditions and the following disclaimer.

    * Redistributions in binary form must reproduce the above
       copyright notice, this list of conditions and the following
       disclaimer in the documentation and/or other materials provided
       with the distribution.

    * Neither the name of the NumPy Developers nor the names of any
       contributors may be used to endorse or promote products derived
       from this software without specific prior written permission.

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS
"AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT
LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR
A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT
OWNER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL,
SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT
LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE,
DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY
THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT
(INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
