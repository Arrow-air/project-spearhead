# PT1.5 İnönü reconstruction

**Not validated for hover or transition control margins, tuning, loads or flight clearance.**

Offline research profile from the December 2026 flight tests. It is the default aircraft `pt15_190kv` with a recording's mass, `SERVO3_MAX`, supply voltage and air density. The default aircraft took its hardware and tail setting from this work, but none of the recorded inputs, missions, estimator settings or RPM scaling. Firmware settings, flight limits and acceptance thresholds are unchanged. Nothing here is a flight recommendation.

The profile is used by explicit scripts only: `spearhead/inonu.py` (aircraft), `spearhead/field_log.py` and `spearhead/field_replay.py` (recorded-input validation), and `spearhead/sitl/field_test.py` (closed loop). All of them call the shared FDM.

```sh
python -m scripts.compare_inonu [--bin45 /path/to/00000045.BIN]
python -m scripts.replay_inonu --log54 /path/to/00000054.BIN --log45 /path/to/00000045.BIN --csv lift54.csv
python -m scripts.validate_inonu --log /path/to/00000054.BIN --window auto:361:371.9 --json out.json
python -m spearhead.sitl.field_test --binary PATH_TO_PINNED_SITL --output RUN_DIR
python -m pytest -q tests/test_inonu.py tests/test_field_validation.py
```

Recordings stay outside the repository. No script writes a position or a file path to its output.

## What the profile contains

| Item | Value | Status |
| --- | --- | --- |
| Pusher motor | Hobbywing 5230SL 190 KV, R 0.0328 ohm, I0 2.67 A | Winding from the purchase invoice, not read off the installed motor; constants fit to 63 of 66 manufacturer points (≤ 80 A) |
| Pusher propeller | wood 20×12 | Assumed: APC Sport 20×12 coefficients and RPM bound |
| Pusher supply | 44.4 V, independent of the lift pack | Assumed: not recorded |
| `SERVO3_MAX` | required input (1495 us in Log 45, 1940 us in Log 54) | Recorded; 1050–1940 us ESC span assumed linear |
| Lift map | MAD V8013 PRO 150 KV with FLUXER 26×7.8, solved at the profile's density | Manufacturer sheet, `spearhead/lift_motor.py` |
| Density | 1.140 kg/m³ by default; any value in 0.45–1.50 (`rho=`) | Derived 1.107–1.156 kg/m³ from recorded pressure and bounded temperature |
| Mass | explicit argument; 24 kg used for validation | Estimate, 24 ± 1.5 kg, from hover PWM and the manufacturer's thrust; not weighed |
| CG, inertia | (−0.040, 0, 0.065) m and October estimates | Assumed; see below |
| Tail incidence | −2° (`tail_delta=True`) | CFD increments, `spearhead/tail_incidence.py` |

The endpoint fraction, supply voltage, density and tail increment each enter once. The tail increment is normalized with the CFD density and added before the moment transfer to the CG.

### Tail increments

A database run with the tail at +1.96° cannot represent the aircraft at −2°. The increments come from the cases of aerodynamics note 0004 at 17, 22, 25 and 28 m/s, with alpha between −1° and 6° depending on speed; two entries are differences of matched cases and the rest use the linear dependence on incidence. The case that was left out is missed by 0.8 N and 1.3 N m. Take ±3 N m as the moment error. Outside the table the nearest value is held. `TailIncrement.coverage` and `scripts.validate_inonu` report how much of a window is matched, interpolated or held: every flight window is held, except 11 % of the Log 54 AUTO transition. The increments say nothing about stall, sideslip, elevator effectiveness at −2° or thrust effects on the tail.

At 22 m/s and 25 kg the trim elevator moves from −18.88° (extrapolated) to −3.16°, and to −2.07° at 22 kg. Required thrust is 23.75 N and 22.21 N.

### Lift ESC RPM

`ESC.RawRPM` reads two thirds of the shaft speed. Two sources support this: IMU vibration at 1.50 and 2.99 times RawRPM in both logs, and the manufacturer's RPM table, which 1.5 times RawRPM matches within about 1 %. The cause is unverified. A 28-pole motor read by an ESC set to 42 poles would give this ratio. ArduPilot passes the DroneCAN value through, so no `SERVO_BLH`/`FTW` pole setting is involved. This is an observation model only (`shaft_rpm`, `predict_raw_rpm`); thrust and torque never use it. Confirm with a tachometer or the ESC configuration tool.

A matching RPM does not prove that the propulsion is healthy. At a fixed command, 10 % less propeller torque raises the RPM by only 1–1.5 %.

### Lift ESC current

Do not use `ESC.Curr` for power, efficiency or motor health. In Logs 40, 45 and 54 all four ESCs follow one shape against throttle, and it is not monotone: the current jumps near 1480 µs (to 2–13 A, depending on the motor), falls to 2–4 A near 1650 µs and rises steeply after 1680 µs, while RPM rises smoothly. The four reported powers in the calm Log 40 hover add up to 1.70 kW. Holding up 24 kg needs at least 2.06 kW of ideal induced power, before any propeller or motor loss. The pack voltage sags with the current the thrust table predicts, not with the reported one. No correction is applied, because no reference current was recorded.

The 75 ms filter in `predict_raw_rpm` is a descriptive fit that includes telemetry latency. Sparse telemetry (about 3.5 Hz) cannot identify a 15 Hz rotor response.

## What the flights support

Residuals are model minus measured. Windows and full tables are produced by `scripts.validate_inonu`.

- **Forward force.** The 380 KV profile over-predicts body X specific force by 3.1 m/s² in both Log 45 forward windows. With the 190 KV motor the mean error is 0.4–0.5 m/s². The winding comes from the invoice and was not fitted to these flights. The better agreement supports 190 KV; it is not an independent identification of the motor, because the propeller map and supply voltage are assumed.
- **Remaining forward error.** In Log 54 at 80–115 N of predicted thrust, 1.3–1.4 m/s² remain. A single thrust factor of about 0.64 (24 kg) explains both logs equally well, and so does a smaller thrust loss with extra drag. The flights cannot separate them. No factor is applied.
- **Hover lift.** Static thrust balances 24–25 kg in the calm hovers of Logs 40 and 45 and low in Log 54. Higher up in Log 54 the level hover at 300–322 s needs about 20 % more model thrust than 24 kg explains. The cause is unknown. The model has no axial-inflow effect: the apparent mass rises by about 4 % per m/s of climb.
- **Pitch moment.** The model is too nose-down whenever the lift motors carry load. The missing nose-up moment is 13–19 N m in hover and grows to 45–50 N m at 9–14 m/s, in Logs 45 and 54 alike. With the lift motors at idle at 22 m/s it is −7 N m, with an uncertainty of about ±15 N m from wind. The recomputed lever arms agree with the FDM to 1e-9 N m, and with the PT1 design CAD. That shows consistency with the design, not with the aircraft as built. Wind, inertia, surface travel and the tail increment do not explain it in the cases tried. A CG at x = −0.10 m would supply 14 N m, which covers hover only; it is a balance observation, not a measured CG. The static lift map has no loss at the rear rotors, no rotor hub moment and no rotor wake on the tail. These could supply the rest in combination. That ranking is provisional and no term was added.
- **Vertical force together with pitch.** In steady Log 45 flight 18 N of lift are missing as well as 47 N m. Rotor changes alone would have to be +41 N at the front pair and −24 N at the rear pair; this is an equivalent, not a measurement. Rear thrust loss and tail download both take lift away, so they need a third effect that adds lift, such as the thrust gain of rotors in edgewise flow. One metre per second of vertical wind changes the lift by about 70 N there, so the vertical force alone cannot decide.
- **Roll and lift in the transition.** In the Log 54 AUTO transition the model predicts roll accelerations of up to about 10 rad/s² where 1–2 rad/s² were measured, and too much lift near 370–372 s. Rotor moments, sideslip and the true angle of attack cannot be separated.
- **Surfaces.** 30° aileron and 15° ruddervator travel are believed limits. The Log 45 failed-transition abort balances about 0.7–1.15 times the modelled aileron moment at 30° against the lift motors, so that travel is plausible.
- **Aileron direction.** The ailerons moved the wrong way in Log 45; `SERVO9_REVERSED` and `SERVO10_REVERSED` were corrected before Log 54 (confirmed by the owner). Do not use Log 45 as nominal roll-control validation. `SurfaceCalibration` keeps the physical direction, so a Log 45 replay contains the reversal. With it the roll acceleration error in the abort is 0.9 rad/s²; with the nominal direction it is 12.7 rad/s².
- **Synthetic airspeed.** At 371.98 s in Log 54 the transition completes, EKF3 starts to estimate wind and the airspeed source changes from DCM to EKF3. The estimate falls below `Q_ASSIST_SPEED`, assistance starts, wind estimation stops and the source returns to DCM. The log shows this estimator sequence; it does not show a gust or a stall, and it cannot exclude them. The simulation reproduces the sequence in a side-gust scenario. That shows the mechanism is possible, not that this gust happened.

Open-loop errors grow quickly because the pitch moment is wrong: use horizons up to about 0.25 s for translation, and do not read attitude beyond 0.1 s with the lift motors running. Predictions and measurements are compared at exactly the requested horizon.

`spearhead/moment_budget.py` splits the moments of one frame by source. The FDM's "wing", "tail" and "fuselage" entries are fixed 65/25/10 % shares of the total, not component loads (`model_reference.md`).

## Closed loop

`spearhead.sitl.field_test` flies the pinned firmware with the recorded controller and estimator settings (`sitl_configs/field_test_log54_parameters.json`), without an airspeed sensor, from hover through a full-throttle FBWA transition and back. It is a diagnostic and reports no pass or fail. `load_setup`, the Flight Deck and the other runners reject or never read its configuration.

- With `SERVO3_MAX` 1495 us and the 190 KV motor the transition never completes and speed stays below 15 m/s, as in Log 45. The 380 KV profile completes it and reaches 28 m/s.
- With the October tail the simulated aircraft tucks nose down after the lift motors stop. With the −2° increments it does not, and neither did the aircraft.
- With `SERVO3_MAX` 1940 us the simulated acceleration from 5 to 17 m/s is 4.4 m/s² in still air. Log 54 shows 1.7 and 3.0 m/s². This is the unresolved forward-force error listed above.
- The source change at "Transition done" appears in every run that completes the transition. The return to DCM with a restarted transition appears in a scenario with a lateral gust and not in steady wind. The gust is a scenario input, not an estimate of the İnönü wind.
- `mission` flies AUTO with a loiter placed relative to the start. The 45° roll demand at "Transition done" is reproduced: `Q_OPTIONS` bit 0 holds roll to `LEVEL_ROLL_LIMIT` during the transition while the loiter guidance already asks for a steep turn, and the limit ends in one step.
- `aileron_reversed` and `roll_stick` reproduce the Log 45 abort. With reversed ailerons and the recorded full right stick the simulated aircraft rolls left, as it did in flight; with correct ailerons it follows the stick.
- The simulated aircraft needs less lift motor differential than the real one in normal flight. Do not use the profile to judge control margins.

## Still needed

Weighed takeoff mass and CG with the wing fitted, one lift motor on a bench with a reference DC current sensor, a static thrust test of the installed pusher (thrust, voltage, current, RPM), pusher RPM and pack voltage in flight, measured surface travels, propeller data for the wooden 20×12, a calibrated airspeed sensor, and tail CFD at −2° over the transition range.
