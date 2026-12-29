# Real-time performance

This page explains what limits the simulation speed, what has been optimized, why the
optimizations do not change any result, and how to measure speed and equivalence. The
current state is the third pass below; the first- and second-pass sections are kept for the
reasoning behind them, and their measurements are historical. Measurements were collected on
a development VM (Intel Xeon @ 2.30 GHz, 2 cores, Python 3.13, numpy 2.5, scipy 1.18). They
still have to be repeated on the Openship server (see
[Measuring on the server](#measuring-on-the-server)).

## Production aircraft and atmosphere (29 December 2026)

The `pt15_190kv` aircraft adds the tail increment, a density axis in the lift table and more
recorded channels. Mean ms per frame against the previous default aircraft (7 alternating runs,
2-core VM, compiled kernels):

| Flight | Before → now | P99 |
|---|---|---|
| Hover hold | 1.17 → 1.35 | 1.83 → 2.00 |
| Forward flight | 1.46 → 1.60 | 2.40 → 2.46 |
| Ground start | 2.47 → 2.50 | 4.30 → 4.15 |

Closed loop with the firmware, two FBWA flights or two hovers at once and each transition alone
all held real time (1.00). A new airfield does not recompile anything and does not build another
table: the lift equilibrium is solved once on a fixed density grid (0.04–0.17 s, 12 540 values)
and one table is kept per process.

## Third pass: exact kernels, optionally compiled

The second pass left three numerical kernels whose cost was almost entirely Python
overhead: the point lookup in the sparse control planes (scipy's `LinearNDInterpolator` and
`Delaunay.find_simplex`, about 5 µs per call for one point), the per-surface increment sum
with its speed-plane interpolation, and the pusher's steady-RPM solve (Brent's method on
the duty, current and power residual, about nine propeller-map lookups per solve). All run
in every RK4 evaluation. This pass makes them exact and cheap, in four steps, each
bit-identical to the previous tree on every recording and test on Linux (x86-64 and
aarch64), and equal to roundoff on macOS arm64 ([cross-platform agreement](#cross-platform-agreement)):

1. **scipy's point algorithm in Python** (`spearhead/_simplex.py`). The triangulation scipy
   builds is kept; one point is located and interpolated with scipy's own algorithm and
   arithmetic order: bounding box, the walk over the lifted paraboloid from simplex 0, the
   directed search and the brute-force fallback, with scipy's tolerances
   (`scipy/spatial/_qhull.pyx`, `scipy/interpolate/_interpnd.pyx`, scipy 1.18). Two
   shortcuts skip the walk where its answer is certain: a point whose barycentric
   coordinates in one triangle all exceed 1e-6 (or two do and it lies on a hull edge of
   that triangle) cannot pass scipy's 1e-14 test in any other triangle, and a point more
   than 1e-6 of the data span beyond a hull edge passes it in none. The geometric bound
   that makes this true is checked for each triangulation at load time (smallest height ×
   smallest angle / largest height); if it fails, the shortcuts stay off.
2. **Loads as floats from one force core.** The RK4 derivative, the sensor loads and the
   force breakdown now share `force_moment._component_loads`, which returns Python floats
   computed with the same operations and summation order as the numpy arrays before
   (gravity and matrix products remain numpy calls, because BLAS may fuse or reorder).
3. **Brent's method ported** from `scipy/optimize/Zeros/brentq.c`, step for step,
   including signed-zero tests, the NaN check and scipy's exceptions.
4. **Kernels, optionally compiled** (`spearhead/_jit.py`). The point lookup, the surface
   increment sum, the interaction residuals and the pusher solve are written once as
   kernels: plain Python functions over flat tables. If Numba is installed they are
   compiled on first use and cached on disk; otherwise, or with `SPEARHEAD_JIT=0`, the
   same source runs in the interpreter. There is no second implementation.

Two further exact changes: the lift loads are reused across frames while the lift commands
are bit-identical (they are a pure function of the commands and the parameters; in
forward flight the commands are zero for thousands of frames), and the interior/edge
shortcut covers deflections clamped onto the hull boundary.

### Why compiled and interpreted results are identical

Compiled kernels keep IEEE semantics: no `fastmath`, no fused multiply-add (LLVM contracts
`a*b+c` only with fast-math flags, which Numba does not set without `fastmath=True`), and
the same correctly rounded `+ − × ÷ √`. Two operations differ between CPython and LLVM and
are not used in kernels: `x**n` with an integer `n` (Numba multiplies, CPython calls libm
`pow`) and `math.pow(x, 2.0)` (LLVM turns it into `x*x`). The pusher's `n**3` is written
`math.pow(n, 3.0)`, which both modes pass to libm. Transcendental functions stay in
numpy outside the kernels. `tests/test_jit.py` compares the compiled and interpreted form
of every kernel and the full state derivative in a `SPEARHEAD_JIT=0` subprocess.

Compiled and interpreted kernels agree on every platform: verified on Linux x86-64 and
Linux aarch64 here, and on macOS arm64 by an independent review. Whether both equal scipy
and numpy depends on how scipy and numpy were compiled; see
[Cross-platform agreement](#cross-platform-agreement).

### Execution policy, kernel cache and hosted use

- **Optional locally.** `requirements-jit.txt` lists `numba>=0.61`. Wheels exist for
  Linux, macOS (x86-64 and arm64) and Windows; nothing is compiled at install time and no
  compiler is needed. Without Numba every result is the same, only slower; the ordinary
  requirements do not include it.
- **One mode per process** (`spearhead/_jit.py`), chosen at import and never changed
  during a flight. `SPEARHEAD_JIT=auto` (default) compiles when Numba imports, a probe
  kernel compiles, is cached and equals the interpreter's result, and the cache
  directory works; otherwise it runs interpreted and says why (`_jit.status()`, and a
  warning unless Numba is simply not installed). `SPEARHEAD_JIT=required` raises
  `JitUnavailable` at import instead. `SPEARHEAD_JIT=off` never imports Numba. A kernel
  that fails to compile later raises an error; it does not switch modes.
- **Cache.** `<NUMBA_CACHE_DIR or the user cache directory>/spearhead-kernels/<fingerprint>`.
  The fingerprint hashes every source file of the `spearhead` package and the Python,
  Numba, llvmlite and numpy versions, because Numba's own check only compares the
  timestamp and size of the file that defines a kernel and misses changed constants or
  kernels imported from other files. Numba keys entries by CPU as well, so a cache from
  another CPU is recompiled, not reused. Truncated or garbled cache files are removed
  before use. Concurrent processes may compile into the same directory; Numba writes
  each file atomically.
- **Warm-up.** `python -m spearhead.sitl.warmup` flies every Flight Deck preset (hover at
  20 m, both transition setups, forward trim at 22 m/s, the ground start) through
  `load_setup` and `Session.process` for one simulated second with the surfaces
  deflected both ways, so every kernel and argument type a flight uses is compiled; a
  second pass must compile nothing new. It reports one JSON line per preset and a
  summary.
- **Hosted image.** Numba 0.68.1 is installed from `requirements-hosted.lock`, a pinned,
  hashed set for Python 3.12 that leaves numpy 2.5.5 and scipy 1.18.1 unchanged. The
  image sets `SPEARHEAD_JIT=required` and `NUMBA_CACHE_DIR=/var/cache/spearhead` (the
  container's own filesystem, owned by the `flightdeck` user, not the `/data`
  recordings volume), and its build runs `tests/test_jit.py` and `tests/test_simplex.py`.
  At startup the server runs the warm-up in the background, so the kernels are compiled
  for the runtime CPU; flight starts wait in the queue meanwhile, and `/healthz` reports
  the state under `kernels`. If the warm-up fails, flights are refused and `/healthz`
  is not ok; if Numba or the cache directory is unusable, the server does not start.
  [Validating a hosted image](preview_validation.md) describes how to check an image.

### Equivalence of the third pass

With `scripts/fdm_equivalence.py` (described [below](#equivalence)), each tree was traced
once per input and every pair compared: A (9197184) with B, B with C, A with C, and C
compiled with C interpreted. On Linux x86-64 (this VM: numpy 2.5.5, scipy 1.18.1, Numba
0.68.1) every value of every frame was bit-identical in all four comparisons, on all nine recordings of the second-pass table (hover hold twice, hover
pitch and roll doublets, transition, back-transition, forward pitch and roll doublets,
ground start; 14,630 to 43,625 frames each) and on these variants: wind 6 m/s with a
4 m/s gust (hover, forward, back-transition, ground), a front-right lift motor failure
50 s after release (hover), a pusher failure 10 s after release (forward) and an aft CG
(transition). Where an open-loop replay diverges, all trees stop at the same frame with
the same error. This is a statement about Linux x86-64; other platforms are covered next.

### Cross-platform agreement

The ports (`_simplex.py`, `brentq`, `interp_scalar`) evaluate every `a*b + c` as two
rounded operations, as C does without floating-point contraction. The numpy and scipy
wheels for Linux are compiled that way, on x86-64 and on aarch64. The macOS arm64 wheels
are not: clang fuses `a*b + c` into one multiply-add with a single rounding. In the
scipy 1.15.3 macOS arm64 wheel the C `brentq` contains three fused instructions (the
tolerance `xtol + rtol*|x|`, the extrapolation numerator `fblk*dblk - fpre*dpre` and the
step limit `3*|sbis| - delta`), and `_qhull` and `_interpnd` contain 191 and 155 fused
instructions; numpy 2.2.6's `arr_interp` contains two. The Linux wheels of both versions
contain none (`llvm-objdump` of the wheels).

So on macOS arm64, A, which calls scipy and numpy, rounds some of these operations
differently from C, which does not fuse. This explains the differences an independent
review measured there between A and C over 660-frame scenarios: at most 1.2e-12 in an
acceleration (body z) and about 4e-13 in the state in forward flight and the
transitions, and none in hover trim, which uses neither the control-surface lookups nor
the pusher. A test that once failed there by one ulp,
`test_brentq_matches_scipy_root_for_root` (0.04620675338464917 against scipy's
0.04620675338464916), is reproduced exactly by brentq.c with those three operations fused
(`tests/_arithmetic.py`). C itself does not depend on how scipy and numpy were compiled
in these kernels, so C on macOS agrees more closely with C on Linux than A on macOS does
with A on Linux; the remaining platform differences in C come from numpy, libm and BLAS
calls that both A and C make (trigonometric functions, matrix products, `solve`).

The tests therefore require exact agreement with scipy and numpy wherever the installed
build does not contract, recognised from probe results rather than the platform name,
and on a contracting build check scipy's root against brentq.c with exactly those fused
operations and the interpolated values within a rounding bound derived from the
barycentric sums.

Verified:

- **Linux x86-64** (this VM; numpy 2.5.5, scipy 1.18.1, Numba 0.68.1): A, B and C and
  compiled and interpreted C bit-identical on all inputs (above).
- **Linux aarch64** (a virtual machine on Apple Silicon with the first review's versions:
  Python 3.10, numpy 2.2.6, scipy 1.15.3, Numba 0.64.0): the whole test suite passes
  compiled and interpreted; A against C and compiled against interpreted C are
  bit-identical on six full recordings (forward pitch doublet, forward flight with wind
  and gust, hover, hover-to-forward, forward-to-hover, ground start). Against the Linux
  x86-64 traces C differs by roundoff from the first frame (the trim solution and numpy,
  libm and BLAS results differ between the platforms): after 60 to 100 s of open-loop
  replay at most 3e-11 m in position on hover, the transition and forward flight, 4e-5 m
  on the back-transition, and the 218 s ground replay diverges (a ground-contact flag
  differs at frame 40,353 of 43,625). A and C are bit-identical on each Linux platform,
  so A differs between the platforms in exactly the same way; the replays have no
  controller to correct small differences.
- **macOS arm64** (independent reviewer measurements on an Apple Silicon Mac, not
  reproduced here; Python 3.10.4, numpy 2.2.6, scipy 1.15.3, Numba 0.64.0, llvmlite
  0.46.0; the production-readiness patch applied to a clean 9197184 tree):
  - 161 selected numerical and JIT tests pass compiled; 157 pass and 4 are skipped
    interpreted; the 8 hosted-image, warm-up and queue tests pass. The Brent test that
    failed in the first review passes.
  - The arithmetic probe of the installed scipy reports exactly the three fused
    operations above (`limit`, `extrapolation`, `delta`), and numpy contraction is
    detected, as predicted from the disassembly.
  - Five recorded PWM sequences replayed without intermediate state resets, all 12
    aircraft state variables compared: compiled and interpreted C byte-identical on all
    114,475 frames evaluated. Largest A-to-C difference in a position component:

    | Replay | Largest A-to-C position difference |
    |---|---|
    | Forward pitch doublet | 2.96e-11 m |
    | Hover to forward | 1.19e-12 m |
    | Forward to hover | 1.28e-9 m |
    | Hover | 0 |
    | Ground start | 0 |

  - Two of these open-loop replays stop early on macOS: the back-transition after
    19,007 of 22,306 frames (last pitch about 85 degrees) and the ground start after
    37,982 of 43,625 frames. A, compiled C and interpreted C stop at exactly the same
    frame in both. This is an existing limitation of open-loop replay across platforms,
    not of the optimization: the recorded PWM sequence has no controller to correct the
    platform's roundoff, so the trajectory drifts from the recorded one until the
    replay's numerical protection stops it (the Linux aarch64 ground replay above
    diverges the same way). It is not addressed by changing the physics or the
    protection thresholds.
  - These are state-trajectory comparisons. Unlike the Linux comparisons above they do
    not compare forces, moments, sensor values or RK4 stages.

  The review package's portable kit (replay inputs made with `fdm_equivalence.py slim`,
  digests of the Linux x86-64 traces made with `digest`, compared with `against`)
  repeats these comparisons with drift, final state and flag differences.

Bit-exactness against A is therefore verified on Linux (x86-64 and aarch64) only. On
macOS arm64, C agrees with A to roundoff and compiled and interpreted C are identical;
results there are not bit-identical to A.

### Measured speed of the third pass

Development VM as above, Numba 0.68.1; median of 5 alternating runs per tree (`compare`,
`--mode record`, as in the Flight Deck); A = 9197184 (deployed), B = the second pass,
C = this pass. Recorded flights are ArduPlane 4.7.3 closed-loop runs replayed from their
start; the phase windows are timed after replaying the earlier frames.

| Flight (frames timed) | A ms | B ms | C ms | C P95 / P99 ms | A→C | B→C |
|---|---|---|---|---|---|---|
| Forward trim, 22 m/s (2000) | 6.81 | 2.62 | 1.05 | 1.31 / 1.81 | 6.5× | 2.5× |
| Forward pitch doublet, recorded (4000) | 7.16 | 2.79 | 1.03 | 1.22 / 1.69 | 6.9× | 2.7× |
| Forward roll doublet, recorded (4000) | 7.21 | 2.77 | 1.07 | 1.49 / 1.79 | 6.7× | 2.6× |
| Forward wind gust (2000) | 7.34 | 2.98 | 1.17 | 1.64 / 1.92 | 6.3× | 2.5× |
| Transition: QHOVER before (1800) | 3.58 | 1.80 | 0.89 | 1.09 / 1.41 | 4.0× | 2.0× |
| Transition: hover → forward (3900) | 6.69 | 2.58 | 1.08 | 1.42 / 1.79 | 6.2× | 2.4× |
| Transition: FBWA after (2000) | 6.96 | 2.64 | 1.01 | 1.08 / 1.18 | 6.9× | 2.6× |
| Back-transition: FBWA before (2000) | 6.64 | 2.68 | 1.08 | 1.36 / 1.68 | 6.1× | 2.5× |
| Back-transition: deceleration (1600) | 4.21 | 2.11 | 0.89 | 1.01 / 1.17 | 4.7× | 2.4× |
| Back-transition: QLOITER after (2000) | 3.69 | 1.97 | 0.88 | 1.06 / 1.39 | 4.2× | 2.2× |
| Hover hold, recorded (2000) | 1.86 | 1.28 | 0.83 | 0.98 / 1.27 | 2.2× | 1.6× |
| Hover trim (2000) | 1.81 | 1.19 | 0.83 | 1.19 / 1.36 | 2.2× | 1.4× |
| Ground start, recorded (2000) | 2.88 | 2.21 | 1.82 | 2.12 / 3.07 | 1.6× | 1.2× |

Physics only (`--mode physics`), forward trim: 6.52 → 2.25 → 0.87 ms (7.5× A→C); the whole
`Session.process()`: 7.40 → 2.54 → 0.93 ms. Without Numba (`SPEARHEAD_JIT=0`, the same
kernels interpreted) C runs forward trim in 1.68 ms and the transition in 1.63 ms (1.6×
faster than B) and hover in 0.78 ms.

Closed loop with the firmware (`fdm_benchmark.py closed-loop`, 60 s of free flight,
samples every 0.5 s, A and C alternating; C after a warm-up, as on the hosted server).
The primary CPU cost is the FDM process's CPU time integrated from the first free-flight
sample to the last sample after which the simulated time still advanced, divided by the
simulated time between them. The sustained real-time factor uses the same span; the
median of 1-second windows is listed as well. This VM's speed varies by up to 30 %
between runs, so ranges over the repeats are given.

| Flight (repeats) | Sustained RTF A / C | Median window RTF A / C | FDM CPU per simulated s A / C | A→C |
|---|---|---|---|---|
| Forward flight, FBWA hold (3) | 0.61–0.65 / 1.000 | 0.63–0.69 / 1.01 | 1.52–1.64 / 0.34–0.38 | 4.5× |
| Two forward flights at once (3, 6 flights) | 0.59–0.62 / 1.000 | 0.62–0.65 / 1.01 | 1.55–1.62 / 0.30–0.35 | 5.0× |
| Hover → forward transition (2) | 0.54–0.60 / 1.000 | 0.48–0.60 / 1.01 | 1.63–1.84 / 0.40–0.46 | 4.1× |
| Forward → hover back-transition (2) | 0.70–0.81 / 1.000 | 0.68–0.81 / 1.01 | 1.19–1.41 / 0.28–0.37 | 4.1× |
| Hover hold (2) | 0.98–1.00 / 1.000 | 1.01 / 1.01 | 0.60–0.73 / 0.27–0.29 | 2.4× |

By phase (both repeats): in the hover-to-forward flight A runs the hover at 0.92–0.97×,
the transition at 0.51–0.60× (1.64–1.96 CPU s per simulated s) and the forward flight
after it at 0.49–0.54× (1.85–2.02); C runs all three at 1.00× with 0.39–0.49 CPU s per
simulated s. In the forward-to-hover flight A runs the forward flight at 0.48–0.57×
(1.73–2.08), the braking at 0.73–0.80× (1.24–1.34) and the hover at 0.78–0.91×
(1.05–1.26); C runs them at 1.00× with 0.26–0.43.

The ratio of CPU medians of the per-window values that earlier reports used (median CPU
utilization over median real-time factor) gives slightly different numbers (forward
4.8×, two flights 5.0×, transition 4.5×, back-transition 4.4×, hover 2.4×). The sustained
real-time factors of 0.984–0.999 reported earlier for C were a sampling artefact: they
ended at the first sample at the final simulated time, which can be up to one sampling
interval after the flight ended; ending at the last sample before it gives 0.9998–1.0001
for the same runs.

**Kernels first used during a flight compile during the flight.** Without a warm-up and
with an empty cache, a hover-to-forward flight compiled a kernel at the start of the
transition: the FDM used a full core for about 1.5 s and the simulation ran at
0.74–0.83× in those windows (sustained 0.995 instead of 1.000). With the warm-up the same
flight shows no such window. The hosted server always warms up; locally this happens
once per source and dependency version.

The closed-loop ratio is lower than the frame ratio because each closed-loop frame also
pays for the UDP exchange, writing the truth record and the firmware running between frames
on the same cores, which leaves the FDM with colder caches; none of that changed. In a C
forward flight the FDM physics thread spends about 67 % of its samples in
`Session.process()`, 27 % waiting for the firmware and 4 % writing the record.

**Openship estimate (not measured).** The deployed build ran forward flight there at 0.25×
with the FDM at one full core, 4.0 CPU seconds per simulated second, 2.6 times this VM's
A. Divided by the measured closed-loop ratios, C would need about 0.8–0.9 CPU seconds per
simulated second in forward flight (real time with 10–20 % headroom on one core; two
flights need two of the three cores). In the hover-to-forward flight, where A ran at
0.25× overall and 0.23× in the forward flight after the transition, the same scaling
gives 0.95–1.0: at the limit of one core, so it may run slightly below real time there.
This has to be measured on the server with `scripts/preview_validation.py`
([Validating a hosted image](preview_validation.md)), whose initial acceptance criteria
for the warmed production path are a sustained real-time factor of at least 0.98 per
flight and at least 0.95 in every 10-second slice, with no timeouts, unexpected exits,
OOM events or kernel compilation in released flight. The development-VM numbers above
are measurements; the Openship numbers in this paragraph are projections.

**Measured on Openship** (the preview at 3c50600: 3 cores, 3 GiB, no swap,
`MAX_FLIGHTS=2`, hashed lock, `SPEARHEAD_JIT=required`; reported by the infrastructure
team, not repeated here): FBWA hold 22 m/s at 1.00× (0.25× before), hover → forward
and forward → hover at 1.00× in every phase, two FBWA flights at once at 1.00× each,
default hover at 1.00×, and two simultaneous 300-second FBWA flights at 1.00× in all 29
10-second slices. Each FDM process used 0.56–0.69 of a core, the web server 0.09–0.19,
the container 1.7 of 3 with two flights, without throttling; the warm-up took 11.9 s and
no kernel compiled during a flight. Memory: when both 300-second flights ended together
each runner reached about 1.2 GB and the container 3,071 MB of 3,072, the post-flight
analysis that the streaming analyses now replace (see
[Validating a hosted image](preview_validation.md#measured-on-the-development-vm)).

Startup: with an empty kernel cache the first process compiles the kernels during flight
setup (4.9–6.6 s instead of 0.8 s); with the cache, setup takes 0.9–1.2 s. Numba and
llvmlite add about 100 MB to each FDM process's peak memory (363 MB instead of 266 MB in
the measurement that replays a recording).

## Second pass for forward flight (historical)

The pusher root search needs only power. Each trial RPM evaluates Cp using the original
two RPM sections and advance ratio. Only the final operating point needs thrust, the map
coverage flag and a complete result dictionary. The solver, limits and tolerances are unchanged.

The force loop skips unused control coverage diagnostics and path formatting. The recorded
frame still includes full coverage. The elevator/rudder interaction tables are grouped once
by rudder sign. Each evaluation continues to use NumPy interpolation at the current alpha.
Each RK4 stage still recomputes all speed-dependent quantities.

Re-run the frame and closed-loop benchmarks on the target server before drawing conclusions
about sustained wall-clock speed. The first-pass timings and profiles below are historical.

## What a physics frame does

The firmware sends one servo packet per physics frame and waits for the sensor reply
(lockstep at 200 Hz, so 5 ms of simulated time per frame). For each frame the FDM:

1. decodes the PWM and maps it to surface angles and motor commands, and applies an
   injected failure;
2. integrates the 12-state equations of motion with RK4: two 2.5 ms substeps, four
   derivative evaluations each, eight in total. Every evaluation computes the aerodynamic
   loads (AeroDB base coefficients, measured control increments, provisional rate terms),
   the pusher operating point, the lift rotor loads, gravity and the ground contact;
3. evaluates the loads once more at the new state for the accelerometer, and the lift motor
   current for the battery;
4. builds the sensor JSON for the firmware and the truth record, which the Flight Deck
   writes to `truth.jsonl`.

What each quantity depends on decides what may be reused:

| Constant for the whole flight | Constant within a frame | Changes with every RK4 evaluation |
|---|---|---|
| Aircraft parameters, CG, inertia, rotor positions, aerodynamic and propeller tables, reference geometry, nominal battery voltage | Motor and surface commands (held by the firmware for the frame), injected failures, **lift rotor thrust, torque and current** | State, airspeed, angle of attack and sideslip, dynamic pressure, aerodynamic coefficients and control increments, **pusher operating point** (depends on axial airspeed), wind at the stage time, ground contact, rotation matrices |

Nothing in the model is constant within one RK4 substep but different between substeps;
the substep only fixes the stage times. State-dependent quantities are never reused across
stages.

## Optimizations

All three keep the physics, the RK4 scheme, the 200 Hz rate, the 2.5 ms substep, the data
resolution and every model component unchanged, and give bit-identical results (see
[Equivalence](#equivalence)).

### 1. Lift rotor loads once per frame

Before, `lift_propulsion()` ran ten times per frame: in each of the eight RK4 evaluations,
for the accelerometer and for the battery current. Each call interpolates the static motor
curve for four rotors and sums their forces and moments about the CG. The inputs are the
four motor commands, the profile's nominal voltage and fixed geometry, so all ten calls
give the same result.

`Physics.advance()` now computes `LiftLoads.evaluate(control, params)` once, after the
failure has been applied to the commands, and passes it explicitly to the RK4 derivative,
the sensor loads and the battery current (`lift_loads=` arguments of `dynamics()`,
`compute_force_moment_breakdown()`, `propulsion_model()`, `sensor_state()` and
`BatteryModel.pack_current()`). Without that argument every function evaluates lift
propulsion itself, as before, so Model Lab, trim, stability analysis and scripts are
unchanged.

Safeguards:

- The loads belong to one frame of one `Physics` instance; there is no global or shared
  cache, so concurrent flights cannot see each other's values.
- `LiftLoads.check()` refuses loads computed for other motor commands or another
  parameter object, so a changed command can never reuse stale loads.
- The force and moment arrays are read-only and the motor samples are read-only mappings.

**When this stops being valid.** Reuse is correct only while lift loads depend on nothing
that changes within a frame. Any of these model extensions would require evaluating lift
propulsion in every RK4 evaluation again, as the pusher already is:

- rotor speed or motor current as states (rotor or ESC dynamics);
- thrust that depends on the aircraft state: inflow or axial velocity, advance ratio,
  propwash, ground effect, wind over the rotors;
- battery voltage sag or motor temperature fed back into thrust during the frame (a
  voltage taken once per frame from the battery state would keep the reuse valid).

The `LiftLoads` docstring lists the same conditions.

### 2. Pusher operating point

The pusher thrust depends on the axial airspeed, which differs in every RK4 evaluation, so
it is still solved in every evaluation (a Brent root search for the steady RPM, about nine
propeller-map lookups each). Two changes make each solve cheaper:

- `load_propeller_map()` resolved and stat'ed the APC file on every call, about ten times
  per frame. During a flight (`frozen_data_files()`, as for the AeroDB and lift curve
  files) it is now loaded once; outside a flight every call checks the file as before.
- `PropellerMap.coefficients()` does its scalar interpolation in plain Python with the
  same floating-point operations as `numpy.interp`, `numpy.searchsorted` and `numpy.clip`
  (new helper `_fastmath.interp_scalar`). The numpy version is kept as
  `_coefficients_numpy()`; tests compare both.

### 3. Control-surface increments

`SparseSurface.bounds_at()` rebuilt the hull edge list with `numpy.roll` on every call; the
edges are now stored once as Python floats and the same arithmetic runs on them. Scalar
`numpy.clip` and `numpy.searchsorted` calls in the increment lookup use the existing
bit-identical scalar helpers. The scipy triangulation lookups are unchanged.

## Equivalence

`scripts/fdm_equivalence.py` replays the PWM of recorded Flight Deck runs through
`Session.process()` of two source trees in separate processes and compares, frame by frame
and bit for bit: the 12-state, the sensor JSON sent to the firmware (accelerometer, gyro,
position, velocity, attitude, airspeed, battery), the truth record, the derivative of every
RK4 stage and, at the end of every frame, the state derivative, every force and moment
component, the lift and pusher loads, each lift motor's thrust, torque and current, the
pusher operating point and the battery state. Only the first recorded state is used; there
are no resets, so any difference would accumulate and show.

Compared with commit 9197184, every value was identical on:

| Recording (ArduPlane 4.7.3 closed loop) | Frames |
|---|---|
| Hover hold (two runs) | 21,428 and 21,425 |
| Hover pitch doublet, hover roll doublet | 18,424 and 18,428 |
| Hover → forward transition | 21,426 |
| Forward → hover back-transition (with air-start teleport) | 22,306 |
| Forward pitch doublet, forward roll doublet | 14,632 and 14,630 |
| Ground start, takeoff, hover, landing | 43,625 |

and on the same inputs with changed settings: wind 6 m/s with a 4 m/s gust (hover,
forward, back-transition, ground), a lift motor failure (hover), a pusher failure
(forward), and an aft CG (transition). Open-loop inputs make some of these flights diverge;
both trees stop at the same frame with the same error. As a check of the comparison
itself, moving the CG by 0.1 mm is reported as a difference in the first frame.

`tests/test_frame_local_lift.py` repeats this inside the test suite against the frame loop
as it was before: a 20 s free flight under a test-only attitude hold, varying asymmetric
commands including zero and full throttle on single motors, other CG positions, another
battery and lift-curve voltage, wind and gusts, a motor failure, hold and release, a ground
start and two interleaved flights. It also checks that lift propulsion now runs once per
frame (ten before), that stale or foreign loads are refused and that the reused loads are
read-only. `tests/test_fastmath.py` compares the new scalar paths with the numpy
calculations; as for the existing fast paths, results are bit-identical on x86-64 and agree
to 1e-12 relative on other platforms' numpy builds.

## Measured speed

Development VM, x86-64, 2 cores; median of alternating runs (`compare`, 5 or 9 runs per
tree, 1800–2000 timed frames each, `--mode record`); B = 9197184, O = optimized. The CPU
time per frame follows the wall time within 1 %. This VM's speed drifts by up to a factor
of two within minutes: the hover gains ranged from 1.2× to 1.7× across repeated
comparisons, while the forward-flight gains stayed between 2.0× and 2.3×.

| Recorded flight (frames timed) | Mean ms B → O | P95 ms B → O | Frames over 5 ms B → O | Unpaced real-time factor B → O | Throughput |
|---|---|---|---|---|---|
| Hover hold | 2.28 → 1.77 | 3.11 → 2.33 | 0.5 % → 0.1 % | 2.2 → 2.8 | 1.3× (1.3–1.6×) |
| Hover pitch doublet | 2.62 → 1.80 | 4.30 → 2.57 | 0.8 % → 0.1 % | 1.9 → 2.8 | 1.5× |
| Hover roll doublet | 3.01 → 2.03 | 4.59 → 2.86 | 2.5 % → 0.3 % | 1.7 → 2.5 | 1.5× |
| Ground start (takeoff, hover) | 3.98 → 2.73 | 5.06 → 4.68 | 7.8 % → 3.4 % | 1.3 → 1.8 | 1.5× |
| Forward pitch doublet | 8.42 → 3.96 | 12.25 → 6.25 | 100 % → 18 % | 0.59 → 1.26 | 2.1× |
| Forward roll doublet | 10.65 → 4.82 | 16.37 → 6.93 | 100 % → 40 % | 0.47 → 1.04 | 2.2× |
| Hover → forward transition | 10.15 → 4.61 | 14.08 → 6.94 | 100 % → 39 % | 0.49 → 1.09 | 2.2× |
| Forward → hover back-transition | 9.64 → 4.21 | 14.99 → 6.50 | 100 % → 23 % | 0.52 → 1.19 | 2.3× |

The forward pitch doublet in the other modes: physics only 8.81 → 3.96 ms, whole
`Session.process()` 10.64 → 5.12 ms (separate runs; their difference to `record` is within
this VM's drift, so recording costs less than the noise, about 0.1–0.2 ms per frame in
profiles).

Closed loop with the firmware (`closed-loop`, 60 s of free flight after the 47 s startup,
same VM, both flights at once share its two cores):

| Flight | Real-time factor B → O (median of 1 s windows) | Sustained over the free flight B → O | FDM physics thread, cores B → O |
|---|---|---|---|
| Hover hold, one flight | 1.00 → 1.00 | paced at 1.0 | 0.56 → 0.45 |
| Hover hold, two flights | 1.00 → 1.00 | 0.99 → 0.99 | 0.58 → 0.48 |
| Forward flight (FBWA hold), one flight | 0.48 → 0.93 | 0.48 → 0.91 | 0.95 → 0.92 |
| Forward flight, two flights | 0.53 → 0.96 | 0.52 → 0.93 | 0.93 → 0.89 |

On this VM hover was already paced at real time and only uses less CPU; forward flight was
FDM-bound at about half real time and now nearly reaches it. The firmware itself used 0.03–
0.06 of a core per flight and the runner's MAVLink thread 0.02–0.05. The hosting page
measured the same hover hold at 0.73× on an Openship core and at up to 2.6× on a 2.3 GHz
Xeon like this VM's, so a server core is roughly three times slower. If that holds, forward
flight and transitions stay well below real time on the server after these changes
(roughly 0.35–0.4×) and hover is about at real time. These are estimates until measured
there.

## Timing architecture

- **Who owns time.** The FDM's sensor `timestamp` is the simulation clock. ArduPlane's JSON
  backend advances its own time by the timestamp difference of consecutive replies
  (`SIM_JSON.cpp`), and each reply is exactly 5 ms later. The firmware's scheduler runs in
  that simulated time.
- **Pacing.** With `--speedup 1` ArduPlane sleeps after a frame only when it is ahead of the
  wall clock (`Aircraft::sync_frame_time()`): it accumulates the difference between 5 ms
  and each frame's wall time and sleeps once the surplus exceeds 5 ms. The simulation never
  runs faster than real time, so the closed-loop real-time factor is at most 1.0, and below
  1.0 it equals 5 ms divided by the wall time of a frame.
- **Catching up.** The deficit is capped at 100 ms. After a stall the simulation runs
  unpaced until it has recovered at most 100 ms; a longer stall is lost for good and the
  flight stays behind the wall clock. A flight can therefore only show 1.0× if frames are
  cheaper than 5 ms on average *and* the occasional slow frame is shorter than about 100 ms.
- **Frame wall time.** In lockstep the FDM and the firmware take turns, so a frame costs the
  FDM's compute, the firmware's compute (EKF3, controllers, scheduler), two UDP hops on the
  loopback and the recording. Both processes of a flight together need about one core.
- **The FDM process has two threads.** The lockstep physics loop runs in a background
  thread; the runner's main thread reads MAVLink telemetry from the firmware, writes
  `telemetry.jsonl` and sends mode and RC commands. Both share the Python GIL. `closed-loop`
  reports their CPU time separately.
- **Displayed speed.** The Flight Deck shows simulated time over wall time across the last
  3 s, sampled at the page's refresh rate. It is the closed-loop real-time factor over a
  short window, so it moves with single slow frames and with the refresh timing; the
  sustained factor is simulated over wall time across the whole free flight.

## Measuring

`scripts/fdm_benchmark.py` measures without a profiler and without network access. See its
help for all options.

```bash
cd src/tools/flight_dynamics_model
# Frame cost of a recorded flight (replayed from the start; timing from --start):
python scripts/fdm_benchmark.py frames --recording <run directory> --start 12000 --frames 2000
# Built-in open-loop scenario, physics only:
python scripts/fdm_benchmark.py frames --scenario forward_trim --mode physics
# Two source trees alternately (a checkout of the baseline commit, and this tree):
python scripts/fdm_benchmark.py compare --source <baseline FDM dir> --source . \
    --recording <run directory> --start 12000 --frames 2000 --repeat 5
# Real flights with the firmware, two at once (Linux):
python scripts/fdm_benchmark.py closed-loop --scenario quad_hover --flights 2 --duration 120
```

`--mode physics` times `Physics.advance()` only, `session` the whole `Session.process()`,
and `record` (default) adds writing the truth record, as in the Flight Deck. Compare
modes, not absolute numbers of separate runs: shared and virtual CPUs drift by tens of
percent within minutes, which is why `compare` alternates the trees and reports medians.
Use profiles (`python -m cProfile`) only to find hot spots; the profiler itself multiplies
the cost of small calls.

Equivalence with another tree:

```bash
python scripts/fdm_equivalence.py trace --source <baseline FDM dir> --recording <run> --output /tmp/a.jsonl.gz
python scripts/fdm_equivalence.py trace --source . --recording <run> --output /tmp/b.jsonl.gz
python scripts/fdm_equivalence.py compare /tmp/a.jsonl.gz /tmp/b.jsonl.gz
```

### Measuring on the server

Measure in a separate container started from the image under test, not in the live
service, with the same CPU allowance (`--cpus 3`) and the Flight Deck recordings mounted
read-only. The image contains the scripts; the firmware is `.sitl/arduplane` and the
Flight Deck stores runs under `/data/flight-deck`:

```bash
docker run --rm --cpus 3 -v <flight-deck data volume>:/data:ro ghcr.io/arrow-air/spearhead-flight-deck:<commit> \
  python scripts/fdm_benchmark.py frames --recording /data/flight-deck/<...>/<run> --start 12000 --repeat 5
docker run --rm --cpus 3 ghcr.io/arrow-air/spearhead-flight-deck:<commit> \
  python scripts/fdm_benchmark.py closed-loop --binary .sitl/arduplane --scenario fbwa --flights 2 --duration 120
```

To measure an older image that does not contain the scripts, copy `scripts/fdm_benchmark.py`
into its container and pass `--source /repo/src/tools/flight_dynamics_model`. Run the two
images alternately, a few times each, and compare medians. Useful scenarios: `quad_hover`,
`fbwa` (forward flight) and `quad_transition`, with one flight and with two at once;
report `free_flight_sustained_real_time_factor`, the CPU per wall second of the FDM
physics thread, the FDM main thread and the firmware, and the `environment` block.

## Remaining costs and next steps

Sampling profile (py-spy) of a C forward-flight frame, recorded pitch doublet, inclusive
shares: base aerodynamics (`_adb_state`: AeroDB coefficients, angles, rate terms) 26 %,
pusher operating point 16 % (the compiled solve plus the final operating point in Python),
measured control increments 16 %, rigid-body terms and rotations about 10 %, sensor loads
10 %, sensor JSON and truth record 7 %. In hover the base aerodynamics and the rigid-body
terms dominate; on the ground the contact model does.

The remaining cost is spread over many small Python functions. Further exact gains would
come from compiling the force core as a whole (base AeroDB lookup, rate terms, component
sums and the rigid-body equations), which needs the transcendental functions kept identical
to numpy's (numpy's `arctan2`, `arcsin` and `tan` differ from libm in the last bit on this
CPU), or from reducing the per-frame work outside the physics (recording, the UDP loop).
Neither is needed for real time on the measured hardware.

### Earlier assessment of compiled kernels

The table below was written before the third pass; the kernels described there are now
implemented without the result changes it expected, by porting scipy's algorithms exactly
instead of replacing them.

| Option | Expected gain on the hot spots | Reproducibility | Cost |
|---|---|---|---|
| Numba (`@njit`, no `fastmath`) | 10–50× on the pusher solve and surface lookup; whole frame maybe 3–5× | Arithmetic follows IEEE without fast-math, but `sin`/`cos`/`atan2` come from LLVM/libm rather than numpy, and scipy's triangulation and `brentq` would need rewriting: results change in the last bits | Compile time seconds per process (cacheable), +~50 MB image (numba, llvmlite), wheels for Linux, macOS, Windows; follows new Python releases with a delay; the jitted code is the only physics code if the Python version is replaced |
| Cython | similar on typed loops | C compilers contract `a*b+c` into FMA on Haswell unless built with `-ffp-contract=off`; same rewrite of scipy parts | Build step on every platform, compiler needed for source installs, a second language |
| C++ extension | similar | as Cython | Highest maintenance; risk of a second physics implementation |

Numba on the two kernels is the least intrusive if real time is still out of reach, but it
needs approval because results would no longer be bit-identical to the Python model.
