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
| FBWA hold with wind and gusts | 4 | Pitch error 0.57–0.68° RMS against 0.5°; roll within the limit; height within 2 m | Acceptance criterion, unchanged. The cause was the start: the steady wind appeared in one step at release. Forward starts now begin in the wind; see below |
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

**Tests.** 1470 passed with compiled kernels, 1465 with `SPEARHEAD_JIT=0`, 1458 without Numba. In hosted
mode two visitors flew at once in different air and wind while a third waited; each flight kept its own.
Three recordings of the earlier aircraft open and read "air not recorded" and "Not assessed".

**Wind at the start.** The four failed holds above were trimmed in still air and met the 5 m/s crosswind in
one step at release. A forward start now begins trimmed in the moving air
([startup](sitl_integration.md#startup-sequence)). Pitch error RMS over 60 s at 22 m/s, criterion 0.5°:

| Case | Previous aircraft, 1.021 kg/m³ | Default aircraft, 1.021 kg/m³ | Default aircraft, Ankara ISA |
|---|---|---|---|
| Still air | 0.01° | 0.02° | 0.02° |
| 5 m/s crosswind | 0.01° | 0.02° | 0.02° |
| Crosswind and side gust (+3 m/s at 20 s for 3 s) | 0.13° | 0.21° | 0.18° |
| The same with the wind stepping in at release (regression) | 0.41° | **0.65°** | **0.63°** |

A steady wind of 5 or 10 m/s from ahead, behind or the side gives the still-air result within 0.002°, as it
must: true airspeed starts at 22.000 m/s, sideslip at 0, and nothing moves at release.

**Gusts along the flight path fail the criterion.** The gust above blows from the side. The same 3 m/s gust gives
0.94° from ahead, 1.05° from behind and 0.81° from 215°, the last one with or without steady wind (previous aircraft
0.61°). True airspeed changes by about 2 m/s and the firmware holds pitch at a fixed throttle. This is the response of
the aircraft and its unchanged gains to the gust, not of the start. The 0.5° criterion is unchanged for every gust
direction. It is an engineering comparison value of these tests, not an approved requirement for the aircraft.

**After hover → forward.** The transition itself gains 1–2 m. FBWA then holds pitch, not height. The test script
used to leave the throttle at 90 % of the pusher channel (an earlier version of this page said 80 %, which is the
stick position above center), so the aircraft kept climbing at 0.64 m/s and reached the 120 m limit after 85 to 102 s.
The script now moves to the 24 m/s trim throttle in 5 s, once the firmware has finished its transition:

| Flight | Height, lowest to highest | At the end | True airspeed in cruise |
|---|---|---|---|
| Ankara ISA, 600 s | 75.0–83.6 m | 77.6 m | 23.9–24.5 m/s |
| Sea level ISA, 600 s | 75.1–85.1 m | 77.5 m | 23.9–24.5 m/s |
| 3000 m/45 °C, 600 s | 79.0–84.8 m | 79.1 m | 23.9–24.5 m/s |
| Ankara 35 °C; 2000 m ISA, 120 s | 79.5–84.4 m | 81.2; 80.4 m | 24.1–24.5 m/s |
| Ankara ISA, 5 m/s headwind; crosswind, 120 s | 79.3–85.0 m | 80.8; 80.5 m | 24.1–24.5 m/s |
| Ankara ISA, 5 m/s tailwind, 120 s | 53.1–88.3 m | 53.1 m | 25.0–25.8 m/s |
| Ankara ISA, throttle left at 90 % (regression) | 78.8–120 m | stopped at 120 m | up to 28.4 m/s |

- Up to the start of the cruise command the flights are the same as before (height within 2 mm).
- The command is open loop. It holds neither height nor speed, and a flight longer than 600 s was not flown.
- **Tailwind.** The aircraft sinks at 0.35 m/s. During the transition the firmware's estimator takes on a forward
  accelerometer bias of −0.17 to −0.35 m/s², so its pitch reads 1.1° too high and it flies 1.1° too low. The flight
  with the throttle left alone has the same kind of error (1.4° at 60 s). Why the estimator does this in a tailwind is not known.
- **Pusher cut** before (8 s) or during (16 s) the transition: the firmware reports a timeout, the cruise command
  does not start and the test fails. Cut at 45 s: the aircraft had met the criterion before; it then glides, about
  20 m lower at 60 s, with no correction by the script. Cut at 25 s, the misleading pass described above stays the same.

**Trend with density.** From −20 °C at sea level to 45 °C at 3000 m the mean hover lift command
rises from 60 to 76 % and the peak pusher thrust in the transition falls from 82 to 52 N, so lift
motors stop at 22.5 s and 42 s. The firmware's equivalent airspeed followed the model within
0.04 m/s and its altitude above sea level within 0.2 m.

**Outside the data.** All forward-flight samples are flagged: aileron and rudder effects were
computed at 25 m/s only, and the −2° tail increment is held at the edge of its speed and alpha
range for most of the flight. A pass here does not validate those loads.

**The failed high-altitude flight.** One forward → hover flight at 3000 m/45 °C descended to 5 m while the
computer ran out of memory, with 37 "No JSON sensor message received, resending servos" lines in the firmware's
console. The simulation used to answer each repeated packet, and the firmware takes every extra answer for its
next frame. Experiments demonstrate the effect: a 41 s pause with 37 repeats, and 37 extra answers without any
pause, both leave the firmware on sensor data 185 ms old and lose 75.0 m, and they closely reproduce the original
flight. The original raw record is no longer available, so its historical cause cannot be established
independently with certainty. Repeats are no longer answered, and the same pause now gives the result of an
undisturbed flight (0.26 m lost). Ten extra answers (50 ms) changed no outcome in this scenario. Each report states
its [simulation timing](sitl_integration.md#simulation-timing). Slow answers (10 ms each, half real-time speed) and
pauses of 5 to 41 s on either side are verified, as they should be.

**Offsets of the firmware clock.** A script that wakes up 6 ms late gives an offset of one or two frames for 53 s,
although the servo outputs show the firmware in step in every second that can be decided (31 of 61). One superfluous
answer gives a similar offset, and there the outputs are one frame late. The offset alone does not tell the two apart
([simulation timing](sitl_integration.md#simulation-timing)).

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
