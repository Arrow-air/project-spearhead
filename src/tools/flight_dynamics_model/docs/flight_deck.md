# Flight Deck guide

The Flight Deck is the browser interface to the ArduPilot simulation. It plans a test, starts
the firmware and the FDM, shows the flight live and keeps the recording. Install and start it
with the [setup guide](setup_guide.md); how the firmware connection works is in
[SITL integration](sitl_integration.md).

The Flight Deck flies **PT1.5** (`pt15_190kv`, estimated 24 kg) only. Recordings of the earlier
22 kg profile open with the aircraft they flew and are marked "earlier aircraft". The 25 kg reference design stays available
in Model Lab and on the command line. Results are simulations of a provisional model, not
flight clearance.

## Layout

| Area | Content |
|---|---|
| **Plan** | The aircraft as simulated, the stationary 3D model with motor and CG markers, the flight sequence, the flight setup, wind and failure injection, then Start |
| **Fly** | 3D aircraft, flight instruments, propulsion and control outputs, live alerts, progress and simulation speed |
| **Review** | Overview, Messages, Technical details, Compare with aircraft; Recorded flights. The flight plots are the Plots view |
| **Analyze** | Post-flight analysis of one of your completed recordings: Overview and Data Explorer |
| **Model tools** | Local server only: Model Lab (model only, no firmware), Simulation Review, Stability and the CG window |

The page is at `/` (`/sitl` and `/embed` show the same page). A local server runs one flight at a
time; closing the tab does not stop it. **Stop flight** ends the firmware and FDM processes.
A hosted server (`--public`) gives every visitor their own session and a flight queue; see
[Hosting](hosting.md).

## Plan

**Plan** is the first view of the page when no flight is shown (`/?view=plan`). It follows the
approved Plan design (`Spearhead-Plan-Fly.html`) and edits the same `FlightSetup` the Start
button submits; the backend validates it again when the flight starts.

- **Left: the aircraft as simulated.** Mass, nominal pack voltage, lift and pusher hardware and
  the pusher output limit come from the selected aircraft profile. The mass is an estimate. The tail
  incidence is the one set on the aircraft. Lift and pusher have separate 12S packs at nominal
  voltage. **Mass properties** lists the
  CG cases with their x position and approximate static margin; the scale places the cases from
  aft to forward and is not a ranking. **Model details** gives the full CG, ESCs, limits,
  inertia, AeroDB version, Reynolds number, the CG summary computed for the selected CG, pusher and atmosphere, and how the
  3D model's hardware compares with the simulated hardware.
- **Centre: the aircraft.** The Fly 3D view in a stationary planning state: no spinning rotors,
  no flight data, the same camera controls. Motor labels (M1 front right, M2 rear left, M3 front
  left, M4 rear right) follow the projected hubs; clicking a label shows the motor, location and
  propeller, and never schedules a failure. **Layers** toggles motor labels, the CG marker, the
  body axes (x forward, y right, z down, at the CG) and the wind arrow. The wind arrow is drawn in
  the world frame through the CG and points where the air moves (wind from 0° moves air south);
  a dashed line marks world north. Clicking **Lift ×4** or the pusher highlights those motors.
- **Flight sequence.** The phases of the selected test as the runner commands them. Times count
  from release (ground starts: from lift spin-up) and are shown only where the runner fixes them;
  requested modes are requests, and ground takeoff and landing are event-driven. Gust and failure
  markers sit on the same clock.
- **Right: the flight.** Start position, test, duration (−/+ in 5 s steps within the test's
  minimum and 600 s), initial true airspeed and forward parameters, then the environment: atmosphere
  preset, airfield elevation (m AMSL), air temperature, initial height (m AGL) and the resulting
  altitude, density, density altitude and pressure; wind and gust (fixed at 20 s for
  3 s, added to the steady wind; a gust after the end of the flight is reported, not moved) and
  failure injection. Failures that the setup does not allow are listed with the reason; changing
  the setup so that a chosen failure no longer applies removes it and says so.
- **Status bar.** Ready, checking, requires attention, invalid, warming up, queued, starting,
  running (read-only) or unavailable, with the reason when Start is disabled. **Notes** lists
  blocking errors, warnings, provisional assumptions and information separately. **Save plan**
  downloads the plan as JSON (below). **Reset defaults** returns every plan field to the backend
  defaults and leaves recordings and running flights alone.

**Start** submits exactly the plan shown, once, and opens Fly; if the server queues it, Plan stays
read-only with **Leave queue** and opens Fly when that flight starts. While a flight runs or is
queued, Plan shows its configuration read-only. After a flight, Plan shows that flight's setup as
an editable draft; **Fly again** in the flight line repeats it.

**Saved plans** (`spearhead-flight-plan`, `format_version` 2, which adds the atmosphere) hold `setup` (exactly the
`FlightSetup` fields; `FlightSetup(**setup)` rebuilds it), `described` (scenario, CG body xyz,
forward parameters, duration limits, time, height, speed and wind conventions, the atmosphere with its derived values, gust timing) and `model`
(aircraft id and label, AeroDB and geometry versions, pusher option, firmware). They contain no
server paths, visitor identifiers or runtime state. The Flight Deck does not import plans.

## Starting points and tests

| Starting point | Tests |
|---|---|
| Ground · VTOL takeoff | Takeoff → hover → land |
| Hover · 20 m, Custom hover | Hover hold, Interactive flight, hover doublets |
| Hover · 80 m (transition) | Hover → forward flight test, plus the hover tests |
| Forward trim · 22 / 24 / 26 m/s, Custom forward trim (22–26 m/s) | Straight & level hold, Interactive flight, Forward → hover transition, forward doublets |

- **Hover doublets:** pitch or roll attitude ±8°, yaw stick ±20 %, lift collective ±10 points;
  2 s per half after 10 s of settling; at least 45 s. Pitch, roll and yaw run in QHOVER;
  collective uses QSTABILIZE for the input and returns to QHOVER. The input is checked from the
  firmware's own RC readback.
- **Forward doublets:** elevator ±3° for 0.75 s per half, aileron ±5° for 0.5 s, rudder ±5° for
  0.75 s, pusher up to ±10 points for 2 s (limited symmetrically by the trim headroom). Input in
  MANUAL, recovery in FBWA; at least 45 s.
- **Hover → forward:** 10 s hover, FBWA request, then a 5 s pusher ramp that starts at confirmed
  FBWA. After the firmware's handover the script moves to the 24 m/s trim throttle in 5 s, open loop: no
  height or speed is held, so a slow climb or descent remains. At least 60 s. Losing FBWA returns the
  pusher to neutral.
- **Forward → hover:** settle 10 s at the forward trim, then QLOITER braking and position hold;
  at least 60 s.
- **Takeoff → hover → land:** an AUTO mission (VTOL takeoff, VTOL-mode hold, timed loiter, VTOL
  land) on spring/damper landing gear. Choose takeoff height (3–30 m) and hover time (15–600 s);
  climb and landing add to it. The run ends with gear contact and firmware disarm.
- **Interactive flight:** after startup, request any firmware mode from the selector and watch
  what the firmware does. Pilot sticks stay neutral (hover throttle in QSTABILIZE/QACRO, center
  throttle in altitude-holding Q modes); there is no joystick. At most 10 simulated minutes.

All controller gains are frozen: the VTOL gains logged on PT1 and the 9 October fixed-wing
proposal. Pass criteria for each test are in [SITL integration](sitl_integration.md#runners).
A pass covers the stated checks only. Peaks, drift, altitude offsets and use of extrapolated
aerodynamic data stay visible in the result even when the checks pass.

## Starting conditions

**Atmosphere.** Choose a preset and fly, or edit the airfield elevation or temperature, which selects
**Custom**. Heights are above the airfield and speeds are true airspeeds; the start conditions show the
equivalent airspeed the firmware will see. Named start positions keep their height and speed in every
atmosphere. Limits, equations and what the firmware does not know are in
[Atmosphere](atmosphere.md).

**Pusher motor.** HOBBYWING PLATINUM 5230SL 190KV with a MAD AMPX 80A V2.0 and a wooden 20×12
propeller (APC map as a proxy), with a simulation output limit of 90 % of the ESC range. It is
currently the only option; the selector stays for future alternatives. See the
[model reference](model_reference.md#pusher).

**CG.** The simulation CG (target, not measured) defaults to x −40 mm, z +65 mm from the CFD
origin. Alternatives: PT1 logged x −47.5 mm, aft −60 mm, forward −25 mm and 0 mm. Below the
choice the panel shows, for that CG, the static margin at 22 m/s, elevator trim at 20/22/24 m/s
with ±30° travel (marked when beyond the measured ±15°), pusher command and current at 22 m/s in
the chosen air, and the busiest lift rotor's thrust as a fraction of its 95 % spin thrust. Forward trim is recomputed for the chosen CG; gains do not
change.

**Wind and gusts.** Steady wind 0–15 m/s from a chosen direction (meteorological "from") and an
optional 1-cosine gust up to 10 m/s in the same direction, starting 20 s after release and
lasting 3 s. Aerodynamics, pusher inflow and the simulated pitot use the air-relative velocity.
The field is uniform: no turbulence, shear or rotor wake. Forward starts fly
in the steady wind from the start: trimmed relative to the air, heading unchanged, drifting with it.
Hover and ground starts are at rest over the ground, and the wind reaches them in one step at release.
Recordings from before this change had the step in forward starts too; Analyze names it.

**Failure injection.** One failure at a chosen time after release:

| Failure | Effect | Available for |
|---|---|---|
| Lift motor FR / RR / RL / FL out | That rotor's command is zeroed | Hover, ground, forward → hover |
| Pusher cut | Pusher command is zeroed | Forward starts, hover → forward |
| Low battery | Lift pack drops to 15 % charge | Disabled until the SITL battery parameters are approved |

The firmware is not told; it sees only the aircraft's response. Recordings keep both the
commanded and the applied control.

## While flying

Startup (calibration, EKF, arming, motor start) takes about 1–2 minutes before the flight
clock starts. The page shows the stage, the simulator clock and the measured simulation speed;
below 1× the computer is slower than real time, which does not change the physics.

While a flight is shown the page follows the
approved Fly design (`Spearhead-Fly.html`): one **flight line**, one **alerts line**, the
aircraft beside the instruments, then the propulsion and control-surface tables, all on the first
screen of a 1280 × 800 window.

- **Header.** *Plan*, *Flight Deck*, *Engineering* and *Plots* are views of this page (`?view=`
  keeps the choice on reload; the 3D view is shared, not reloaded); *Analyze* and *Scenarios* are separate pages (on phones under the
  **More pages** menu). The right side shows the session state: ready, queued, starting, held,
  live, stale, finishing (the runner has reached its planned end and is saving the recording;
  shown as stale with an alert if that takes more than 30 s), stopping, finished, failed or
  recorded.
  A saved recording is never labelled live, and the Flight Deck has no replay controls:
  recordings open read-only at their last sample.
- **Flight line:** aircraft, the selected flight, phase (details behind its information button),
  firmware mode, arming, flight time with progress, simulation speed, link state, **Plan**
  (opens Plan) and **Stop**, or **Start** / **Fly again** without a running flight and
  **Leave queue** while queued.
- **Alerts line:** lost or stale connections (red; the firmware link only after its first
  heartbeat, and not while the runner finishes a flight that reached its planned end),
  operational limits and injected failures
  (amber), and one line of model-coverage notes whose **Model notes** button lists every original
  message. With nothing to report during a flight the line says so.

**3D aircraft.** The PT1.5 visual model (`spearhead/gui/assets/models`) moves with the FDM
attitude, rotated about the simulation CG; the browser renders it with WebGL 2 and interpolates
between received samples (at most one sample interval behind, never ahead of the newest one).
Held, stale, stopped and recorded frames stay still. If no new sample arrives for three expected
intervals (at least 1.5 s), the view settles on the newest sample, stops the rotors and shows
"no new data" until samples return. Lift propellers turn in their modelled direction at an
illustrative rate (not RPM) only while fresh live data shows their delivered command above zero;
the pusher shows a swept disc because its direction is not modelled. The ailerons follow the
aileron command (left +, right −). Ruddervator positions are reconstructed from the simulated
elevator and rudder inputs using the aerodynamic surface mapping (left = elevator + rudder,
right = elevator − rudder, information note 0002); actual servo positions are not measured. The
view draws surfaces up to the proposed ±30° travel and the table marks larger reconstructed
values. Cameras: Orbit (world-fixed; drag, pinch or Ctrl/⌘ + scroll, Reset), and Chase, Top,
Side, Front and Rear, which follow the heading. The thin ring is a level reference at the CG with
N, E, S and W marks. **2D** hides the 3D view; the instruments stay live, and they are also used
when WebGL 2 or the model is unavailable. The footer states whether the 3D model's PT1.5
reference hardware matches the hardware the run simulates (motor maker, family and KV, propeller
diameter and pitch), differs, contradicts itself or is not fully recorded.

Aircraft name, mass, motors and propellers come from the selected profile in Plan and from the
recording's own manifest in Fly, Engineering and Analyze. A recording keeps the hardware it flew
with; what it does not state reads "not recorded" and is never filled in from the current profile.

**Flight instruments** beside the aircraft (FDM truth): artificial horizon with roll and pitch,
true airspeed (the recorded air-relative speed, never groundspeed), altitude, heading and climb
rate, each with a trend of the last 10 s of received or recorded data (gaps where data are
missing), and body rates p, q, r. **Propulsion** lists the lift motors as seen from above (FL · M3,
FR · M1, RL · M2, RR · M4) and the pusher: command bar (requested → delivered after an injected
failure), PWM ("No signal" at zero output), and bench-curve thrust and RPM estimates; pusher RPM
is not recorded. **Control surfaces** shows signed bars on a ±30° scale with the run's measured
CFD deflection range shaded and held or extrapolated samples marked; the ruddervators are
reconstructed. Missing values show a dash, zero shows 0; stale and recorded values are
labelled. On phones the aircraft comes first, then the instruments and the tables. A recording
shows only the hardware, CG and mass it recorded; what it lacks reads "not recorded".

**Engineering view:** angle of attack and sideslip (hidden below 1 m/s true airspeed), true
airspeed, equivalent airspeed, air density, altitude above sea level, groundspeed (horizontal) and inertial speed (3-D, the hover acceptance speed), FDM and
firmware roll, pitch and heading and their differences, body rates, the pusher's requested and
delivered command, configured output limit, limited throttle and requested duty where the run
records them, pusher current and thrust, wind, lift pack, the sample's aerodynamic coverage and how
the tail increment was obtained (matched, interpolated or held).
**Plots view:** the flight plots (see Review).

**Live alerts:** elevator beyond the measured ±15° data (or any other control beyond measured
coverage), forward flight between 3 and 20 m/s where the aerodynamic data are least reliable,
pusher above its current limit (80 A, the AMPX continuous rating), lift
pack below 3.5 V per cell, and an injected
failure.

**Readiness line** (during startup and in the Engineering view): GPS fix and satellites, EKF
navigation validity, sensor-health failures and the reported battery; link, armed state and mode
from the firmware heartbeat are in the flight line.

## Interactive mode commands

The selector lists the QuadPlane modes of the pinned build: MANUAL, CIRCLE, STABILIZE,
TRAINING, ACRO, FBWA, FBWB, CRUISE, AUTOTUNE, AUTO, RTL, LOITER, TAKEOFF, AVOID_ADSB, GUIDED,
QSTABILIZE, QHOVER, QLOITER, QLAND, QRTL, QAUTOTUNE, QACRO, THERMAL and LOITER_ALT_QLAND, each
with a short description. Commands show queued, sent, accepted and confirmed; acceptance alone
does not count as a mode change, only the heartbeat does. The firmware may refuse a mode or fall
back to another one.

Some modes need inputs the Flight Deck does not supply: AUTO needs a mission (only the
ground-start runner uploads one), GUIDED needs targets, THERMAL needs a soaring setup. Commands
are disabled during startup, on a stale link, in scripted tests and in recordings.

## Review

- **Messages:** the latest 200 firmware and Flight Deck messages with severity, timed from
  release (T−/T+).
- **Flight plots** (Plots view): roll, pitch, body rates, heading and sideslip, alpha (hidden below
  1 m/s true airspeed), true airspeed, groundspeed, inertial speed and altitude, firmware outputs or lift PWM with the 1100–1940 µs limits, elevator against
  its trim, surface travel against the assumed limits, pusher command and, for doublets, the
  requested and measured input. Time is flight time: 0 at release, startup negative.
- **Technical details:** firmware and database identity, recorded CG, control coverage, forward
  trim, parameter overlay.
- **Recorded flights:** reopens finished runs and command-line runs under `.sitl/`, read-only.

### Compare with aircraft

Takes a DataFlash `.BIN` from the aircraft (a path on this computer or an upload) and compares it
with the open SITL run:

- lift outputs, roll and pitch, altitude and pack voltage, from takeoff (log) and release or
  spin-up (SITL), at 10 Hz; a log with several flights lists them, choose one by number
  (0 = last);
- median lift PWM per rotor after 5 s and the front share of PWM above idle;
- parameter differences between the aircraft and the run's SITL parameters (read from the run's
  own DataFlash log), leaving out calibration, telemetry, hardware and simulator settings.

A `.param` file gives the parameter comparison only.

## Analyze

**Analyze** (`/?view=analyze`) opens after a flight (**Analyze** on the flight line) or from
**Recorded flights**. It reads one completed recording of your own session; it never starts a
simulation and never shows a running flight. Plan drafts, the queue and an active flight are not
affected. A recording is indexed next to it (`analysis/v2/`, a few MB) in a separate process;
later looks read that index. The FDM part is prepared in the background as soon as a flight ends,
at low CPU priority so live flights keep theirs; the DataFlash part is built only when someone
first opens the Data Explorer. The recorded outcome is shown at once, before any index exists.

**Passed** means that the acceptance criterion was met, not that the whole flight was uneventful. A
transition or a flight with an injected failure also shows warnings: a firmware transition timeout, when
the failure acted relative to the accepted interval, altitude lost afterwards and an end state outside
the limits. The outcome then reads **Passed · with warnings**, with the event timeline below it. Older
recordings show only what their own files state.

**Simulation timing** is a separate line: Verified, Timing warnings, Timing compromised or Not assessed. It
says whether the firmware and the flight dynamics stayed in step, not whether the aircraft flew well or the
computer was fast. A compromised flight keeps its recorded outcome but is labelled **· timing compromised**
in Fly and Analyze with the affected interval: do not use its result, fly it again. During the flight a
warning appears in the alert line and in the messages. Recordings from before this check read Not assessed. See
[SITL integration](sitl_integration.md#simulation-timing).

While an index is prepared the page shows what the server is doing, from its own job state:
waiting behind other recordings (how many, never whose), reading the flight recording or indexing
the DataFlash log (a percentage of bytes read), or preparing the plots. There is no estimated time.
Index jobs run one at a time per server; a visitor's request runs before background preparation,
and pages or tabs asking for the same recording share one job. A failed job is reported and does
not hold up the others.

Times are seconds from **t0**: the release time in the report, else the first sample outside
the startup hold. The note under the plots names the origin and the analysis window.

**Overview**

- Recorded outcome: the runner's own verdict and check flags, never recomputed. Stopped, failed
  (an error in the report or a recorded `failed` event), not passed, incomplete, unavailable and
  passed are shown separately.
- Max TAS, min altitude, peak |roll|, peak |pitch| and peak pusher current, over every valid
  native FDM sample in the window, with the time and the source (FDM truth or FDM model
  estimate; the pusher current is a model estimate, not a measurement). A missing TAS stays
  missing; there is no fallback.
- Flight, Attitude, Rates and Propulsion, three linked time histories each. The cursor reads the
  exact nearest native sample (drag, click or touch; on a focused chart the arrow keys step one
  sample, Shift+arrow 1 s, Page Up/Down 10 s, Home/End to the window ends). Gaps are drawn as
  breaks.
- Flight modes as confirmed by the firmware HEARTBEAT; requested modes are marked ▾ and are not
  confirmations. Model coverage flags (control extrapolation, pusher over rating, failure
  active) with a jump to their first sample in the window.
- **View in Fly** opens the same recording frozen at the nearest FDM sample, with its offset from
  the requested time. Nothing runs; **Back to Analyze** returns to the same place.
- **Export CSV**: every FDM channel over the window, one row per native sample (analysis time at
  1 ns resolution, simulation time exact).

**Data Explorer**

The catalog is read when the tab opens. It lists the FDM channels and every DataFlash log of the
recording, grouped by message and instance (`IMU[0]`, `IMU[1]`). Location fields are not offered.
A recording without a log is analysed from FDM data only; an unreadable or compressed log is
reported and skipped; with several logs each keeps its own groups (`00000002.BIN:ATT`).

*Units.* Values are decoded as pymavlink decodes them, then shown in the FMTU **base unit**: a
field stored with a multiplier is converted once (MAG MagX 247 mGauss → 0.247 Gauss, BARO SMS
59209 ms → 59.209 s, CTUN GU cm/s → m/s, RATE A cm/s² → m/s²). Fields whose format already scales
them (`c`, `C`, `e`, `E`, `L`, e.g. XKF1 Roll in degrees) are not scaled again. Missing or
contradictory metadata is labelled, not guessed: no FMTU, an unknown unit, an unknown multiplier,
or a format scale that contradicts the multiplier keeps the decoded value and is never overlaid.
ArduPilot's `?` multiplier ("not worked out yet") keeps the value as logged, as pymavlink does,
and overlays only with other `?` fields of the same unit. The field tooltip shows the stored unit
and the conversion.

*Clock.* Each log's clock is checked against FDM truth: SIM attitude, heading and position are
matched to the truth over lags of ±0.25 s, using free flight only (from t0). The lag is accepted
only if at least one channel changes clearly with the lag, all such channels agree within 5 ms,
the best lag is sharp and unique, lies within ±0.2 s and SIM attitude matches truth within 0.5°
RMS. Then the log's time is TimeUS − t0 plus that lag, on the FDM clock. Otherwise (no SIM, a
clock restart or gap, too little overlap, a steady flight that does not identify the lag, an
ambiguous or too large lag) no lag is applied: the log keeps its own clock, labelled on its plots,
is never overlaid with FDM data or another log, and **View A in Fly** is off while its signals are
plotted. The reason is shown above the plots.

- Plots: one unit on one clock per plot, up to six signals; other units or clocks get their own
  plot. At most 24 signals at a time (the server's limit, shown next to the field count); a
  request over the limit is refused, never cut short. Drag to zoom, **Fit A–B**, **Full range**,
  ◀ ▶ or the arrow keys to pan, + and − to zoom.
- Cursors **A** and **B** (click, Shift-click, or the A and B keys) read the nearest native
  sample within half a gap tolerance and show its source time; that sample can lie just outside
  [A, B]. The table gives the samples in [A, B] and their min, max, mean and RMS, NaN excluded.
  Headings use a circular mean and have no RMS; mode and status fields count changes.
- Intervals are inclusive at 1 ns resolution: analysis times are differences of two clocks and
  carry about 1e-11 s of float noise, so a sample within half a nanosecond of A or B is on it.
  Statistics and CSV use the same interval.
- Presets from the approved design (Attitude tracking, Rate tracking, Transition, Lift balance,
  Vibration, Estimator, Pusher, Aerodynamics) are offered only when every signal exists in the
  recording. A missing `RATE` message or sensor instance is never replaced by another; a preset
  plot is split where its signals do not share a unit and clock.
- **Export A–B CSV**: native samples of the plotted signals in [A, B], long format: analysis time
  (1 ns resolution), time base (`fdm` or `log:<file>`), source time (TimeUS exact), signal, value
  and unit as shown, the stored value and unit as decoded, the conversion, and the source. Floats
  at full precision (Python `repr`). Every requested signal is exported, or the export is refused.

Plots are reduced on the server to each pixel's minimum and maximum, so peaks survive; values
under the cursors and in the table always come from the native samples. Nothing is
interpolated.

CSV links are single use, expire after two minutes and work only in the browser that asked for
them. Downloads stream in 64 KiB pieces formatted off the server's event loop; nothing is held in
memory beyond one piece, and a cancelled download stops reading the recording.

A recording's DataFlash log normally ends with one incomplete record. ArduPilot writes the log in
4 KiB blocks and keeps the remainder (under 4 KiB; up to about 0.1 s of log data in the runs
measured) in memory, and SITL has no way to write it out when it stops. The Explorer reports the
incomplete record, its type and size, and never uses it; the file itself is left as recorded. When
the file ends on a 4 KiB boundary the note adds that this is consistent with that cause; the
boundary alone does not prove it, so no other cause is ruled out.

On a hosted server every request is resolved through the visitor's own recordings. The index
(`analysis/v2/`) is rebuilt whenever a source file is added, removed, renamed, replaced or
(de)compressed, or an index file is damaged, and its DataFlash part also when it was made by an
older version of the scanner; errors shown on the page never contain server paths.

## Model tools

Local server only (header: **Model tools**, `/analyze`). These are model results without the
firmware, not SITL recordings.

- **CG window:** static margin, elevator trim and hover headroom over a list of CG positions,
  the same quantities as the CG summary. October-AeroDB estimates, not a measured envelope.
- **Model Lab** (`/model-lab`): the model without firmware. Choose aircraft, aerodynamic dataset,
  scenario and maneuver; play, pause, step and reset at 0.5–5× speed with attitude, telemetry,
  control and response plots. Batch simulation and stability analysis use the same model.

## Limits

- No joystick or manual stick flying; no general parameter editor or mission editor.
- One local session per server; no hosted multi-user mode.
- Rotor inflow, propwash, ground effect, actuator dynamics and battery sag on thrust are not
  modelled; landing gear properties are assumptions.
- Control surfaces have no aerodynamic effect at zero airspeed (no propwash model). In QHOVER and
  QSTABILIZE the firmware still moves aileron and elevator; the rudder is centered.
- QHOVER holds attitude and height, not position: hover runs drift horizontally.
