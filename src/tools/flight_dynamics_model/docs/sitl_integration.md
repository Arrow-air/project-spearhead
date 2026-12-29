# ArduPilot SITL integration

How the Spearhead flight dynamics model (FDM) runs with the real ArduPlane firmware, which
runners exist and what each run checks. Installation is in the [setup guide](setup_guide.md);
using the browser interface is in the [Flight Deck guide](flight_deck.md).

![ArduPilot and the FDM exchange motor and servo commands and simulated sensor feedback.](diagrams/firmware_model.svg)

ArduPilot owns state estimation, arming, flight modes, controllers, motor mixing and servo
outputs. The FDM turns those outputs into forces and moments, integrates the aircraft motion
and returns simulated sensors. The Flight Deck only observes and records the run; opening a
browser does not create a second physics model. Nothing is flashed to hardware.

## Firmware

- Pinned to ArduPlane **Plane-4.7.3** (the ArduPlane stable release since 14 November 2026),
  commit `d9c5097c3d8333435712ffed86bca8ce00c4bb46`. `scripts/build_ardupilot_sitl.sh` clones that
  tag into `.sitl/ardupilot-4.7.3`, refuses any other commit or a modified checkout, builds
  `waf plane --board sitl` and copies the executable to `.sitl/arduplane-4.7.3`.
- Every run checks the executable identity string (`ArduPlane V4.7.3 (d9c5097c)`) and records
  its SHA-256. Another binary is refused; a firmware upgrade needs its own compatibility review
  and fresh flight checks (see [Changing the firmware](#changing-the-firmware)).
- Recordings made with 4.7.1 (the pin until December 2026) still open in the Flight Deck.
- Each run gets its own working folder, parameter file, EEPROM and DataFlash logs. Parameters
  are loaded only into that SITL session.

## Changing the firmware

The pin lives in `spearhead/sitl/__init__.py` (`FIRMWARE_VERSION`, `FIRMWARE_COMMIT`).
`scripts/build_ardupilot_sitl.sh`, the `Dockerfile` and `firmware:` in `sitl_configs/*.yaml`
repeat it; `tests/test_firmware_pin.py` fails until they agree. Before moving the pin:

1. Read the Plane release notes between the two versions for parameter renames and QuadPlane
   changes; update `sitl_configs/plane_4_7.parm` (or start a new file for a new series).
2. Diff the firmware code that the model reproduces: `AP_Motors` thrust linearisation and
   density compensation (`quad.py`, `ardupilot_density_ratio`), `RC_Channel` dead zone,
   `AP_AHRS`, `SITL/SIM_JSON` and the airspeed conversion (`physics.py`), and `ArduPlane/mode.h`
   (`ground_control.py`).
3. Build the new SITL and repeat the hover, doublet, transition and back-transition runs on
   both versions; compare the metrics before accepting the change.

The move from 4.7.1 to 4.7.3 (December 2026): no Plane-specific or parameter changes; none of
the reproduced code changed; the differences are EKF3 fixes, a harmonic-notch fix (not used
here), sensor drivers and a QuadPlane position-controller fix that applies only under high
vibration.

## Protocol and timing

- ArduPilot JSON SITL (`--model JSON:127.0.0.1`). The firmware sends binary servo packets
  (16 or 32 channels); the FDM answers each with one newline-terminated JSON sensor frame.
- Lockstep at 200 Hz from the sensor timestamp, never from wall time. A new frame advances the
  physics one step. After waiting over a second the firmware repeats its packet. A repeat never
  advances the physics, and it is answered only when the answer was really lost: the firmware takes a
  superfluous answer for its next frame and stays one frame behind for the rest of the flight. Stale
  frames, counter restarts, a different peer, NaN/Inf values or a 10 s silence stop the run with an
  error; uint32 counter wrap is handled.
- The advertised firmware frame rate is recorded but does not change the physics step.
- Simulation may run slower than real time. Runners allow five times the simulated time
  including about 60 s of startup (`--wall-timeout` overrides it); only the host deadline
  changes, not physics or controller timing.

## Channels and actuators

| Output | Mapping |
|---|---|
| SERVO1–4 | Virtual aileron, elevator (reversed), pusher, rudder |
| Pusher PWM | AMPX 80A range 1050–1940 µs; `SERVO3_MAX` 1851 µs is the 90 % simulation envelope of the default profile (`output_limit`; `pt15`: 1450 µs), checked against the profile when a configuration loads |
| SERVO5–8 | Lift motors 1–4 (Quad-X); FDM rotor order front-right, rear-right, rear-left, front-left = channels 5, 8, 6, 7 |
| Lift PWM | 1100–1940 µs (`Q_M_PWM_MIN/MAX` from the PT1 log); the AMPX lift ESCs are assumed calibrated to this range |
| Surface travel | PT1.5: ±30° over 1000–2000 µs (Aero team proposal, uncalibrated); reference fixed-wing configurations: ±20° |

Servo and ESC dynamics are ideal (no delay or rate limit). The two-surface V-tail outputs
(`SERVOn_FUNCTION` 79/80) are not modelled yet; the virtual elevator and rudder channels map
directly to the aerodynamic control increments.

## Sensors

- Position and velocity in NED, gyro and accelerometer in body FRD. The accelerometer reports
  specific force `(F_total − F_gravity)/m`, with the IMU at the CG.
- Airspeed: the dynamic pressure of the FDM's air, so the firmware's equivalent airspeed matches the
  model at every airfield, temperature and height.
- Barometer: the simulator computes it from the geometric altitude with standard temperature. The
  interface cannot carry another pressure profile; see [what the firmware knows](atmosphere.md#what-the-firmware-knows).
- Wind (steady plus 1-cosine gusts) acts through the air-relative velocity for aerodynamics,
  pusher inflow and pitot; the state keeps the inertial velocity.
- Lift-pack voltage and current go in the JSON `battery` field (generic LiPo curve, 45 mΩ, lift
  motors plus 1.5 A avionics). The firmware reads it only with `BATT_MONITOR = 4` (SITL analog
  pins 13/12, `BATT_VOLT_MULT` 10.1, `BATT_AMP_PERVLT` 17), which is not yet in the repository
  parameters. Thrust uses nominal pack voltage.
- Home is at the selected airfield elevation, by default the Ankara test field (39.8582, 32.5460,
  1125 m above sea level). Latitude and longitude do not change with the preset.

## Startup sequence

![Four stages from flight plan to recorded review, with early-stop handling.](diagrams/flight_lifecycle.svg)

1. The FDM holds the aircraft stationary while the firmware calibrates the barometer and the
   pitot (zero airspeed), starts EKF3 and gets a GPS fix; home is set and confirmed.
2. Normal arming (`ARMING_REQUIRE 1`, `ARMING_SKIPCHK 0`, `AHRS_EKF_TYPE 3`); no forced arming
   or EKF truth mode. A run is not released without EKF attitude, velocity and position flags.
3. Air starts: motors spool up in the starting mode, then the hold is released on the next
   physics step and the flight clock starts (about 47 simulated seconds after launch). Ground
   starts run free physics on the landing gear from the beginning.
4. After release every actuator command comes from the firmware's PWM. There is no trim
   override or hidden force.

The pitot calibration always sees still air. Then the wind follows its `onset`:

| `wind.onset` | Used for | Meaning |
|---|---|---|
| `air_start` | Airborne forward starts, from the Flight Deck | The steady wind is there from the air start, before release. Initial ground velocity = trimmed velocity through the air + wind. The heading is kept: the aircraft drifts, no crab angle is added |
| `release` (default without the key) | Hover and ground starts; every recording and configuration without `onset` | Still air until release (ground starts: until the lift motors spin up), then the full steady wind in one step |

A gust is never part of the initial condition; its time counts from release in both cases. `air_start`
is refused for hover and ground starts. Their aircraft is at rest over the ground, so a steady wind
still reaches them as a step; a hover trimmed in moving air would need a tilt the starts do not compute.
`sitl_configs/regression_wind_step_at_release.yaml` keeps the step on a forward start as a scenario.

Injected failures act between the firmware outputs and the physics; the firmware
is not told.

## Runners

All commands run from `src/tools/flight_dynamics_model` with the environment active and
`PYTHONPATH` set to that folder. Each run needs a new `--output` folder; use different
`--port`/`--mavlink-port` values to run several at once.

| Runner | Scenarios | Pass criteria |
|---|---|---|
| `python -m spearhead.sitl.quad` | Hover hold (default); `--doublet pitch_doublet\|roll_doublet\|yaw_doublet\|throttle_doublet`; `--transition` (hover → FBWA) | Hover: full duration, settled tilt RMS < 2°, altitude within 2 m after settling, tilt < 15°, lift PWM 1100–1940 µs. Transition: full duration, confirmed FBWA, and at least 10 s continuous with fresh FBWA heartbeats, true airspeed 20–30 m/s (inertial speed in recordings made before true airspeed was recorded), lift at idle, roll/pitch within ±15°, altitude within ±15 m |
| `python -m spearhead.sitl.flight` | PT1.5 forward-trim starts (with a forward-start `--config`): `fbwa`, `back_transition`, `pitch_doublet`, `roll_doublet`, `yaw_doublet`, `throttle_doublet`. Reference-design regression with the default configuration: `manual`, `steps`, `elevator` | Doublets: both input lobes delivered and neutral restored, full duration, attitude envelope; recovery reported separately. Forward → hover: 10 s with fresh QLOITER confirmation, inertial speed (3-D velocity magnitude) ≤ 2 m/s, vertical speed ≤ 1 m/s, roll/pitch within ±10°, altitude within ±15 m, lift active, pusher off. Steps: settling < 5 s, overshoot < 30 % |
| `python -m spearhead.sitl.ground_flight` | Takeoff → timed hover → landing on gear in AUTO | Normal arm, mission accepted, liftoff, target height, hover dwell, landing on gear, firmware disarm, tilt < 15°, pusher off |
| `python -m spearhead.sitl validate\|smoke\|serve` | Configuration check; 30 s protocol smoke test with the bootstrap hold; backend for an external ground station | `validate` checks data, density and reference center; `smoke` checks firmware version, heartbeat, attitude, GPS and servo telemetry |
| `python -m spearhead.sitl.replay <run>` | Recomputes a finished run from its recorded PWM history without firmware | Position < 0.01 m, velocity < 0.001 m/s, attitude < 0.01° |

Examples:

```sh
python -m spearhead.sitl.quad --binary .sitl/arduplane-4.7.3 --output .sitl/runs/hover-001 --duration 60
python -m spearhead.sitl.quad --doublet roll_doublet --binary .sitl/arduplane-4.7.3 \
  --output .sitl/runs/hover-roll-001 --duration 45
python -m spearhead.sitl.quad --transition \
  --binary .sitl/arduplane-4.7.3 --output .sitl/runs/transition-001 --duration 60
python -m spearhead.sitl.flight pitch_doublet --config my_forward_setup.yaml \
  --forward-parameters first_transition_2026_10_09 \
  --binary .sitl/arduplane-4.7.3 --output .sitl/runs/fw-pitch-001 --duration 45
```

When a runner ends (normally, on an error or on **Stop**) it stops the firmware itself with
SIGKILL and records how in `report.json` (`firmware_shutdown`). In lockstep the firmware waits in
its JSON receive loop for the stopped physics and never reaches the point where it acts on
SIGTERM, and its exit does not write the DataFlash buffer, so a graceful signal would only add a
wait. The runner itself turns SIGINT (Stop) and SIGTERM into a normal unwind, so the firmware is
stopped and the report written either way; the Flight Deck kills whatever is left of the run's
process group after the runner exits, so no firmware can keep a slot's ports.

**After the hover → forward handover.** With `post_transition: trim_cruise` (the Flight Deck's choice) the
script moves the sticks in 5 s from the transition command to the 24 m/s trim (`fbwa_command.py`). It starts
when the firmware has reported "Transition done", confirms FBWA and has its lift motors at armed idle; until
then the flight is the same as before. In FBWA the throttle is (RC3 − 1000)/1000 of the pusher channel, so
the transition's 1900 µs is 90 %. The pitch stick is relative to `PTCH_TRIM_DEG`, which is already the 24 m/s
trim pitch. The command is open loop: it does not see height, speed or a failure. A transition that times out
does not start it, and a renewed transition or the loss of FBWA withdraws it. Without the key, or with
`fixed_throttle`, the sticks stay at the transition command
(`sitl_configs/regression_transition_fixed_throttle.yaml`).

A forward-start configuration is easiest to create from the Flight Deck (the setup is saved
next to each recording) or with `spearhead.gui.flight_setup.FlightSetup(...).config()`.
`scripts/analyse_input_responses.py` turns hover and forward doublet runs into response
metrics and figures.

## Configurations and parameters

| File | Use |
|---|---|
| `sitl_configs/quad_hover.yaml`, `quad_ground.yaml`, `quad_transition.yaml` | PT1.5 air start, ground start and hover → forward; target CG (−0.040, 0, +0.065) m |
| `sitl_configs/quad_hover_controller.json` | VTOL gains as logged on PT1 (frozen) |
| `sitl_configs/plane_4_7.parm` | Base parameter file (ArduPlane 4.7 series) |
| `sitl_configs/fixed_wing_control.yaml`, `fixed_wing_new.yaml`, `elevator_demo.yaml` | Reference-design software regression only: they use a CG 0.45 m below the origin so that ADB v1.1 trims, which is not physical |

Fixed-wing gains come from one frozen set, `first_transition_2026_10_09` (the 9 October
proposal); servo trims are derived from the computed physical trim. The ground start adds
`Q_GUIDED_MODE 1`, `Q_OPTIONS 65536`, `Q_NAVALT_MIN 2`, `Q_WP_SPD_UP 1`, `Q_WP_SPD_DN 1`,
`Q_LAND_FINAL_SPD 0.5` and `TERRAIN_ENABLE 0`. Aligning the SITL parameters with the aircraft
(battery monitor and failsafe, servo ranges, loop rate) is pending approval.

## Recorded files

| File | Content |
|---|---|
| `manifest.json` | Configuration, aircraft and AeroDB identity, source hashes, firmware identity, CG, wind, failure, parameter overlay |
| `truth.jsonl` | FDM state, PWM, controls, sensors, alpha/beta, airspeed, wind, battery and pusher data at 200 Hz |
| `telemetry.jsonl` | MAVLink messages from the firmware |
| `logs/*.BIN` | Firmware DataFlash log, written in 4 KiB blocks; the last partial block is lost when SITL stops (see Runners) |
| `events.json`, `report.json` | Run events and the pass/fail analysis. Transitions and flights with a failure add `flight_record` |
| `integrity-events.jsonl` | Only when the timing was lost: the warning shown during the flight |
| `simulation-ended.json` | Written when the flight loop reaches its planned end (not by failed or stopped runs); the Flight Deck shows "finishing" from it |

`flight_record` never changes the verdict. It holds every qualifying interval with its start and end and
whether it lies before, across or after the failure; the firmware's transition messages; when the
failure first acted; altitude lost after it; the final state; warnings; and a timeline. Reports name the
speed they used (`speed_source`): recordings without true airspeed are judged on inertial speed, as
before, and that value is stored as `final_inertial_speed_m_s`, not as true airspeed.

## Simulation timing

`report.json` has an `integrity` record (`spearhead/sitl/integrity.py`). It says whether the firmware and the
flight dynamics stayed in step while the aircraft was released. It is separate from the outcome, which it
never changes, and from speed.

| State | Meaning |
|---|---|
| Verified | The firmware clock and the stick commands were followed from release to the end of the flight and showed none of the faults below |
| Timing warnings | The firmware clock was observed late for 3 s without a break, by no more than one controller period (1/`SCHED_LOOP_RATE`), or no stick command for more than 0.25 s, half of the shortest scripted pulse |
| Timing compromised | The same by more than one controller period; or the firmware asked for a frame before the previous answer and the delay is that large or unknown; or no stick command for `RC_OVERRIDE_TIME` (3 s), after which the firmware drops the input. The outcome is not reliable |
| Not assessed | Not enough evidence: the firmware clock was not followed for more than 1.5 s, the flight is too short, the aircraft was never released, or the recording is older than this check |

- **Clock offset.** In step, a MAVLink message is read one frame (5 ms) after its `time_boot_ms`. Each answer the
  firmware takes too early adds 5 ms for good. The check takes the smallest difference of every simulated second
  and counts whole frames beyond the first.
- **What an offset does not show.** The reading time is taken when the script gets to the message. A script that
  waits for the processor reads a frame late while the firmware is in step, and on a busy computer this can last
  for seconds. So an offset is worded as an observation. Only a request ahead of its answer, counted separately,
  confirms late sensor data. The stamp itself is exact to 2 ms and cannot add a whole frame. To settle a
  recording, compare the outputs in `SERVO_OUTPUT_RAW` (stamped with the firmware clock) with the outputs that
  each frame of `truth.jsonl` used: in step they appear one frame after the stamp, whatever the reading delay.
- **Separate offsets are never joined.** One second in step ends an interval. `evidence.clock_offsets` has the exact
  number of intervals, affected seconds, the longest one and the largest offset. Reports list at most 40 entries
  of a kind and say when they list fewer than there are; the state always comes from all of them.
- **Coverage** counts from release to the end the runner recorded: the planned end, the landing, Stop or a failure.
  Gaps at the start, inside and at the end count alike. What happened before release proves nothing about the
  flight. A missing firmware clock is no evidence of a fault, so it leads to Not assessed. Missing stick commands
  are: the script itself reports each one. A fault that was seen stays, whatever else is missing.
- **Pauses and speed** are recorded under `performance` only. In lockstep a slow or paused computer slows both
  sides: a flight at half speed is verified.
- Packet repeats are counted under `evidence`. They are not a fault by themselves.

A 45 s run is about 50 MB. Recordings stay under `.sitl/`, which Git ignores; curated figures
and metrics for published results go into the information note that uses them.

## Tests

`python -m pytest tests -q` covers the packet formats, duplicate/wrap/restart/peer handling,
actuator ranges, rotor moments, IMU and frame transforms, the stepping integrator against
offline RK4, loopback UDP, runner analyses and the GUI helpers. The tests do not start the
firmware; `smoke` and the runners above do.
