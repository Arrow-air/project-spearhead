# Validation summary

**29 December 2026 · provisional engineering baseline.** What has been checked, with which
result, and what is not validated. The PT1.5 hardware changed on 21 November (MAD lift units,
HOBBYWING pusher) and the AeroDB reference density was corrected on 26 November; see the
[hardware update](update_2026_11_21.md). Engineering conclusions for the earlier 21 kg KDE
configuration are in
[Flight Dynamics note 0003](../../../../docs/information-note/phase-1/Flight-Dynamics/0003-PT1-5-Hover-and-Fixed-Wing-Assessment/information-note.md);
the model itself is described in the [model reference](model_reference.md).

## Configuration of the November baseline

- ArduPlane 4.7.1 (`dbe79216`) in JSON SITL lockstep with the FDM; normal arming, frozen gains
  (PT1 logged VTOL gains, 9 October fixed-wing proposal), Ankara home (1125 m above sea level).
- PT1.5 (`pt15`): 22 kg; MAD V8013 150KV / AMPX 80A / FLUXER PRO 26×7.8 lift units at the
  14 October drawing stations; HOBBYWING 5230SL 380KV / AMPX 80A / APC 20×12 pusher limited to
  45 % of the ESC range (`SERVO3_MAX` 1450 µs); proposed ±30° surface travel.
- October AeroDB with reference density 1.092 kg/m³ (CFD run condition), flown at 1.021 kg/m³.
- Simulation CG (−0.040, 0, +0.065) m: the target inside the 22 m/s window, not a measurement.
  PT1.5 without ballast is estimated at about −0.085 m.

## Production aircraft and selectable atmosphere (29 December 2026)

`pt15_190kv` is the default aircraft and each flight has its own airfield elevation and
temperature; see [atmosphere](atmosphere.md) and [model reference](model_reference.md). This is
simulation evidence. The aircraft is not flight-validated, the 24 kg mass is an estimate
(±1.5 kg), and hover margin and transition behaviour have no flight comparison.

**Unchanged models.** Selected explicitly, `pt15`, `pt1_as_built` and `reference_design` give
bit-identical results to the commit before this work, in trims, forces and nine SITL setups.

**Closed-loop flights** with ArduPlane 4.7.3 and unchanged scenario criteria: 86 flights in seven
airs (sea level, Ankara and 2000 m in ISA, Ankara at 35 °C; a smaller set at 0 m/−20 °C,
600 m/28 °C and 3000 m/45 °C). 72 passed. Hover, ground takeoff and landing, FBWA hold, both
transitions, the doublets and five CG positions passed in every air they were flown in, except
the last row below. The 14 others:

| Case | Flights | What happened | Kind |
|---|---|---|---|
| FBWA hold with wind and gusts | 4 | Pitch error 0.57–0.68° RMS against 0.5°; roll within the limit; height within 2 m | Acceptance criterion, unchanged. About 71 % of the squared pitch error comes from the steady wind appearing at release, not from the gust; see below |
| FBWA hold, pusher failed | 4 | Glides, loses about 55 m in the scenario; attitude error 1.0–1.3° RMS | Physically infeasible: level flight needs thrust. Same on the previous aircraft |
| Hover, one lift motor failed | 5 | Leaves the attitude envelope within a second | Physically infeasible for a quad-X. Same on the previous aircraft |
| Forward → hover, 3000 m/45 °C | 1 | Start-up does not hand over: 22 m/s true is 17.3 m/s equivalent, below `AIRSPEED_MIN` 18 | Firmware limit. The Flight Deck now refuses this setup before the flight |

Two passes need care; both reports now say so.

- **Hover → forward with the pusher cut at 25 s** met the 10 s criterion **after** the failure, not before
  it. The lift motors reached armed idle at 25.46 s and the aircraft glided within the 20–30 m/s and ±15 m
  limits until 37.12 s, when it had sunk 15 m. It ended at 32 m and 17.3 m/s, sinking at 1.5 m/s. This is not
  a recovery.
- **Hover → forward at 3000 m/45 °C** timed out in the firmware at 30.0 s ("Transition failed, exceeded time
  limit"), which switched to QRTL. The test script requested FBWA again and the transition completed at
  41.7 s.

**Full length.** Two 600 s FBWA holds (Ankara ISA and 35 °C) and a 600 s hover passed. FBWA holds
attitude, not height: the aircraft drifted up by 8–10 m.

**Tests.** 1347 passed with compiled kernels, 1342 with `SPEARHEAD_JIT=0`, 1335 without Numba. In
hosted mode two visitors flew at once in different air while a third waited; each flight kept its own
air. Three recordings of the earlier aircraft open and read "air not recorded".

**Gust hold: what fails.** Forward starts are trimmed in still air, and the 5 m/s crosswind appears in one
step at release. Pitch error RMS over the flight:

| Case, 1.021 kg/m³ | Previous aircraft | Default aircraft |
|---|---|---|
| Still air | 0.01° | 0.02° |
| Gust only (+3 m/s at 20 s for 3 s) | 0.13° | 0.20° |
| Steady crosswind only | 0.35° | **0.55°** |
| Crosswind and gust | 0.41° | **0.65°** |

The steady wind alone fails the default aircraft. From 10 s on, wind and gust together give 0.39°. The
difference from the previous aircraft is the tail setting: adding only the −2° tail to it gives 0.61°,
only the mass 0.42°, only the pusher 0.41°. The sideslip moment is nearly the same (9.1 and 9.5 N m), but
the elevator is trimmed near −4° instead of −19°, where the CFD data give it 17–20 % less effect.

**Height gain in hover → forward.** The transition itself gains 1–2 m. The rest is a climb in FBWA, which
holds pitch, not height, while the test script keeps 80 % throttle. At 1.021 kg/m³ the aircraft is at
81.9 m when the lift motors stop (previous aircraft 80.2 m) and then climbs steadily at 0.64 m/s
(0.31 m/s) at constant speed. It does not level off. At 60 s that is 103.6 m against 89.0 m. The
higher thrust of the 190 KV pusher with its 90 % envelope accounts for +12.0 m of the difference (−0.3 m
when its envelope is cut to the old static thrust), the tail for +3.5 m and the mass for −1.5 m.

**Trend with density.** From −20 °C at sea level to 45 °C at 3000 m the mean hover lift command
rises from 60 to 76 % and the peak pusher thrust in the transition falls from 82 to 52 N, so lift
motors stop at 22.5 s and 42 s. The firmware's equivalent airspeed followed the model within
0.04 m/s and its altitude above sea level within 0.2 m.

**Outside the data.** All forward-flight samples are flagged: aileron and rudder effects were
computed at 25 m/s only, and the −2° tail increment is held at the edge of its speed and alpha
range for most of the flight. A pass here does not validate those loads.

**Host overload.** One forward → hover flight at 3000 m/45 °C descended to 5 m while the computer ran out
of memory. ArduPilot had logged 37 "No JSON sensor message received, resending servos" lines. The same
setup passed in all four flights on an idle computer. A result from a run whose `sitl.log` has these
lines is not reliable; the Flight Deck does not flag them yet.

**Still unknown.** Take-off mass (24 kg is an estimate), CG as flown, the wooden propeller, the nose-up
moment under loaded lift rotors, aileron and rudder effects away from 25 m/s, tail increments outside
their CFD range, rotor wake on the airframe, and Reynolds-number effects.

## Firmware update to ArduPlane 4.7.3 (December 2026)

The baseline above was flown on 4.7.1; the pin moved to 4.7.3 (`d9c5097c`, ArduPlane stable
since 14 November 2026). Release notes and source were compared first: no Plane-specific or
parameter changes, and none of the firmware code the model reproduces changed (motor
linearisation and density compensation, RC dead zone, AHRS, JSON SITL and airspeed, mode IDs).
The same Flight Deck setups were then flown on both versions with identical model code:

| Case | 4.7.1 | 4.7.3 | Difference |
|---|---|---|---|
| Hover hold 60 s (×2) | pass | pass | Within run-to-run spread (attitude RMS ±0.001°, altitude ±0.003 m) |
| Hover pitch doublet | pass | pass | On-axis response < 2 % |
| Hover roll doublet (×3) | pass | pass | On-axis unchanged (roll peak −0.04°); off-axis pitch +0.09° and 2.4 m less horizontal drift over the run |
| Hover → forward transition | pass | pass | All metrics < 2 % |
| Forward → hover transition, 22 m/s | pass | pass | Metrics < 2 %; lower EKF variances |
| Forward pitch doublet, 22 m/s | pass | pass | Metrics < 2 %; lower EKF variances |
| Forward roll doublet, 22 m/s (×3) | pass | pass | Overlapping ranges; peaks vary in 0.37° steps from run to run on both |
| Ground takeoff → hover → landing | pass | pass | All checks equal |

The small off-axis and EKF differences are consistent with the EKF3 fixes in 4.7.2. No result
or conclusion of this summary or of note 0003 changes; the trim results do not involve the
firmware.

## Trim at the target CG

| TAS | Alpha | Elevator | Pusher command | Pusher current | Static margin | Phugoid real part |
|---|---:|---:|---:|---:|---:|---:|
| 20 m/s | 3.27° | −21.7° | 70 % | 15.5 A | 4.4 % | −0.044 |
| 22 m/s | 2.10° | −18.8° | 75 % | 18.3 A | 5.5 % | −0.053 |
| 24 m/s | 1.20° | −16.4° | 81 % | 21.8 A | 6.9 % | −0.062 |
| 26 m/s | 0.51° | −15.0° | 87 % | 26.0 A | 8.3 % | −0.077 |
| 28 m/s | −0.04° | −14.4° | 93 % | 31.1 A | 9.8 % | −0.081 |

All five meet the six-axis trim and level-flight residual checks. The pusher command is a
percentage of the limited range (100 % = 1450 µs = 45 % of the ESC range). Elevator trim is beyond
the measured ±15° up to 24 m/s and at the limit at 26 m/s (linear extrapolation until the AQ-12 cases arrive). The spiral
mode stays mildly divergent (+0.06 to +0.09 1/s).

The density correction lowers the aerodynamic loads by 6.5 %, so every trim needs more alpha.
The static margin falls with alpha in this database, so the 22 m/s window (margin at least 5 %,
elevator no lower than −20°) narrows from −0.046…−0.027 m to about −0.042…−0.033 m. The
−0.040 m target is still inside it. The untrimmed CLmax of the 25 m/s table is 1.30, a stall
speed of 13.4 m/s at 22 kg (12.9 m/s before the correction).

## Checks, 26 November (new hardware, corrected density)

| Check | Result |
|---|---|
| Model tests | 572 passed (1 skipped: PT1 DataFlash sample not in the repository) |
| Corrected AeroDB | Coefficients from the preserved dimensional loads at 1.092 kg/m³ match the revised note 0003 table within its 10⁻⁴ rounding; dimensional loads unchanged |
| Lift curve against the MAD sheet | Thrust within 5 %, current within 7.5 %, RPM within 2 % at 48 V and sea level |
| Pusher fit against the HOBBYWING sheet | Duty within 4.8 % of throttle, battery current RMS 2.3 %, up to 80 A |
| Hover hold, calm | Passed: 60 s free flight, max tilt 0.58°, settled altitude error 0.68 m, lift PWM 1630–1656 µs; QHOVER drift 73 m (no position hold) |
| Hover hold, 6 m/s headwind + 3 m/s gust | Passed: max tilt 0.64°, altitude error 0.87 m, lift PWM 1593–1648 µs |
| Front-right lift motor out at 20 s | Left the attitude envelope 0.46 s after the failure, as expected for a quad-X |
| Ground start (takeoff, 10 m, 20 s hover, landing) | Passed: normal arming, max tilt 0.31°, landed on the gear and disarmed |
| Hover → FBWA, calm | Passed: 32.2 s sustained FBWA without lift, 26.3 m/s, peak pitch 1.7°, altitude loss 0.4 m; pusher up to 90 % of the limited range, 33 A and 55 N |
| Hover → FBWA, 6 m/s headwind | Passed: 34.2 s sustained FBWA, 26.3 m/s, peak pitch 1.7°, no altitude loss |
| 22 m/s FBWA hold, 60 s | Passed: speed 22.00–22.02 m/s, altitude within 0.05 m, pusher 76 % and 18.3 A |
| Forward → hover (QLOITER), 9 October parameters | Passed: 38.8 s sustained hover, altitude loss 0.4 m, peak pitch 20.9° during the deceleration |
| Hover doublets, ±8° pitch / roll | Passed: rise to 90 % in 0.60 / 0.61 s, overshoot on the reversal 16 % / 13 % (KDE: 36 % / 24 %), within 1° 0.6 s after neutral |
| Hover doublet, yaw stick ±20 % | Passed: 20.6 / −20.8°/s achieved against 38 / −51°/s demanded (KDE: about 15°/s), lag 1.1 s; heading oscillation period 5.0 s, damping ratio 0.11, within 2° after 15 s (KDE: 28 s) |
| Hover doublet, collective ±10 points | Passed: +1.8 / −2.5 m/s², climb 3.3 m/s, QHOVER holds the new height (+2.9 m) |
| 22 m/s doublets, elevator ±3° | Passed: q 9.2°/s (2.3°/s per degree), pitch 4.6°, load factor 0.34 g; rates within 1°/s 1.9 s after the input |
| 22 m/s doublets, aileron ±5° / rudder ±5° | Passed: Dutch roll period 2.75 / 2.70 s, damping ratio 0.24 / 0.22; adverse yaw, sideslip 5.1° from aileron; rudder trim 2.2° |
| 22 m/s doublet, pusher ±10 points | Passed: speed 0.8 m/s, height 2.1 m; pusher up to 27 A |

No run reached the pusher output limit; the highest command was 90 % of the limited range, in
the transitions. The 45 % limit is unchanged.

## Checks, October baseline (21 kg, KDE lift; superseded hardware)

| Check | Result |
|---|---|
| Model tests | 568 passed, from the repository root and from the FDM folder |
| Fresh setup | The [setup guide](setup_guide.md) followed from a clean clone on Ubuntu 24.04 / Python 3.13: packages, firmware build, tests, a 60 s hover and the Flight Deck page |
| Default model on `main` | The default 20 s open-loop run, `run_trim.py` and the pitch-doublet scenario give results identical to `main` |
| Moment reference | Restored October base matches an independent wrench transfer for all 32 761 rows within 6×10⁻¹⁴ N·m |
| Hover hold, calm | Passed: 60 s free flight, max tilt 0.61°, settled altitude error 0.39 m; QHOVER drift 71 m (no position hold) |
| Hover hold, 6 m/s wind + 3 m/s gust | Passed: max tilt 0.8°, altitude error 1.0 m |
| Hover → FBWA, calm | Passed: 30.4 s sustained FBWA without lift, 24.2 m/s, peak pitch 2.1°, altitude loss 3.0 m |
| Hover → FBWA, 6 m/s headwind | Passed on airspeed: 32.5 s sustained FBWA, 24.2 m/s |
| KDE pusher option | Hover → FBWA passed (33.6 s sustained FBWA, 26.4 m/s, pusher up to 35.6 A); 60 s FBWA hold at 22 m/s passed (speed within 0.04 m/s, altitude within 0.3 m, 69 % and 18.7 A) |
| Hover doublets (pitch, roll, yaw, collective) | All passed; pitch/roll well damped, yaw sluggish and lightly damped (note 0003) |
| 22 m/s doublets (elevator, aileron, rudder, pusher) | All passed; Dutch roll period 2.50–2.53 s and damping ratio 0.22–0.24 against the linear 0.41 Hz / 0.24 |
| Front-right lift motor out at 20 s | Left the attitude envelope 0.4 s later, as expected for a quad-X |
| Lift-pack telemetry | The firmware read 46.6 V and 83 A in hover with a temporary `BATT_MONITOR = 4` overlay |
| Speed | About 0.3× real time on a two-core cloud machine running several simulations or a build at once |

Rows without a pusher named used the MAD pusher. Recordings made before 14 October used the
former rotor rectangle and CG and do not validate the current geometry.

## Physical consistency review

Checked against the September aerodynamic questions, the delivery specification and the
30 September CFD request:

- Control signs match the agreed convention, and the firmware's elevator (reversed) and rudder
  mappings match them.
- The base table is antisymmetric in sideslip (stable Cn_beta and Cl_beta), so zeroing Fy, Mx and
  Mz at beta = 0 adds no kink.
- Control-case drag stays near CD 0.03, so the 30 N actuator disk's direct thrust is not in the
  integrated loads and the pusher thrust is not counted twice.
- Open: the speed dependence of the neutral cases (AQ-18), lateral loads in the elevator
  increments, and the 0.97 N·m neutral pitching-moment residual. See the
  [model reference](model_reference.md#known-data-issues).
- The reference design is statically unstable with ADB v1.1 at its stated CG (static margin
  about −17 %); its fixed-wing SITL configurations use a CG 0.45 m below the origin and are for
  software regression only.

## Not validated

- Measured PT1.5 mass, CG and inertia; lift and pusher bench data with the installed propellers;
  the pusher mount height; servo and ESC PWM calibration and the ±30° travel; the V-tail mixer
  outputs.
- Sparse control and sideslip coverage, provisional rate damping, the low-speed aerodynamic data.
- Rotor inflow, propwash, ground effect, actuator dynamics, battery sag on thrust, detailed wind.
- Any physical flight envelope. Simulation passes support test planning; they are not flight
  clearance.
