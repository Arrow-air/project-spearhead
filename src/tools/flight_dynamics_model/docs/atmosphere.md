# Atmosphere

`spearhead/atmosphere.py` is the only place that computes air properties. Trim, the equations of
motion, SITL, the Flight Deck and the engineering tools all use it.

## Choosing the air

In Plan, choose an atmosphere or select **Custom** and enter the airfield.

| Atmosphere | Elevation | Temperature | Density at the airfield | Density altitude |
|---|---|---|---|---|
| Ankara · ISA (default) | 1125 m | 7.7 °C (standard) | 1.0981 kg/m³ | 1125 m |
| Sea level · ISA | 0 m | 15 °C (standard) | 1.2250 kg/m³ | 0 m |
| Ankara · hot day | 1125 m | 35 °C | 1.0008 kg/m³ | 2057 m |
| High altitude · ISA | 2000 m | 2.0 °C (standard) | 1.0066 kg/m³ | 2000 m |
| Custom | 0–3000 m | −20 to 45 °C | 0.768–1.394 kg/m³ | −1370 to 4610 m |

Two heights are separate inputs: the **airfield elevation** (m AMSL) and the aircraft's **initial
height** (m AGL). Their sum is the initial altitude. A ground start begins at the airfield; its height
input is the takeoff target.

Values outside the ranges are refused with the reason. Nothing is clamped. The elevation of 1125 m
comes from the GPS in the PT1 flight logs. The temperature range is the usual operating range of the
motors and speed controllers. The lift model is built for 0.45–1.50 kg/m³, which covers every airfield
in the range with more than 3 km of climb.

There is no İnönü preset. Its elevation has not been checked against a source.

In a setup file:

```yaml
atmosphere: {elevation_m: 1125, temperature_c: isa}   # or a number in °C
```

## Equations

With geopotential height `H = R_E z / (R_E + z)`, `R_E` = 6 356 766 m, airfield temperature `T0` at
elevation `z0`, lapse rate `L` = 0.0065 K/m, `R` = 287.053 J/(kg·K) and `n = g0/(R L)` = 5.256:

```text
standard     T_isa(H) = 288.15 − L H          p_isa(H) = 101325 (T_isa/288.15)^n
this air     T(H) = T0 − L (H − H0)           p(H) = p_isa(H0) (T(H)/T0)^n
             ρ = p / (R T)
```

- **Temperature:** the airfield temperature shifts the whole profile. The lapse rate stays standard.
- **Pressure:** the airfield has the standard pressure of its elevation (QNH 1013.25 hPa). There is no
  weather pressure input.
- **Humidity:** the air is dry. At 35 °C and saturation, real air is up to about 2.5 % less dense.
- The model ends at 11 km.

Temperature changes the density through the gas law and, above the field, through the hydrostatic
pressure. No other correction is applied. The standard part matches the 1976 US Standard Atmosphere
table within 0.01 % up to 10 km.

**Pressure altitude** and **density altitude** are the altitudes at which the standard atmosphere has
the same pressure or density.

## Where density enters

The density follows the aircraft's altitude throughout the flight.

| Quantity | How density enters |
|---|---|
| Aerodynamic forces and moments, control increments, rate damping, tail increment | Once, through `q̄ = ½ ρ V²` with the true airspeed |
| Lift thrust, torque, RPM, current | Motor and propeller equilibrium at that density (`lift_motor.py`) |
| Pusher thrust, torque, RPM, current | Motor and propeller equilibrium at that density (`pusher.py`) |
| Hover and forward trim | Solved with the loads above at the initial height |

Lift loads are evaluated once per 5 ms frame, at the altitude where the frame starts. The density
changes by less than 0.002 % within a frame. Over a 2 s climb the state differs by less than 2 × 10⁻⁵ from
an evaluation at every integration stage.

The CFD reference density of the AeroDB (1.092 kg/m³) is not the flight density and never follows it.

## True, equivalent and ground speed

| Place | Speed |
|---|---|
| Plan speed, initial state, full trim, AeroDB and tail increment lookup | True airspeed (TAS) |
| Transition acceptance (20–30 m/s) and the low-speed data alert | TAS |
| Hover acceptance (≤ 2 m/s) | Inertial speed, 3-D |
| Firmware airspeed, `AIRSPEED_MIN/CRUISE/MAX`, `SCALING_SPEED`, `Q_ASSIST_SPEED`, TECS demands | Equivalent airspeed (EAS) |
| Pitot check before a forward release | EAS equal to 20 m/s TAS |
| Fly instruments | TAS |
| Engineering, Analyze and Data Explorer | TAS, EAS, groundspeed and inertial speed, each by name |

`EAS = TAS √(ρ/1.225)`. At 22 m/s TAS the firmware sees 20.7 m/s in Ankara on a standard day and
19.8 m/s at 35 °C. Aerodynamics never use the groundspeed.

The firmware parameters are the same at every altitude, as on the aircraft. A given
`AIRSPEED_MIN` therefore means a higher true airspeed in thin air. Forward → hover needs more than
18 m/s EAS to finish the firmware's start-up, so the Flight Deck refuses a slower start before launch and
names the lowest true airspeed that works (22.9 m/s at 3000 m and 45 °C). The acceptance limits have not
been changed.

## What the firmware knows

ArduPlane 4.7 takes the density from the 1976 standard atmosphere at its altitude above sea level.
`BARO_GND_TEMP` does not change this in the pinned build, and the simulator's barometer uses the same
standard atmosphere. The interface has no field for air pressure or temperature. On a standard day the
firmware and the FDM agree. On other days they do not:

| Airfield | Firmware TAS from EAS | Density in motor compensation | Real barometric height at 80 m |
|---|---|---|---|
| Ankara, 35 °C | 4.5 % low | 9.7 % high | 72.9 m |
| 0 m, −20 °C | 6.7 % high | 12.1 % low | 91.1 m |
| 3000 m, 45 °C | 8.1 % low | 18.4 % high | 67.6 m |

The first two errors are in the simulation, because the same firmware code runs. The aircraft has
them too. The third error is **not** simulated: the simulator computes barometer pressure itself, from
the geometric altitude, so a simulated barometer reads 80 m where a real one would read the value in
the table. Altitude-hold flights on hot or cold days are therefore slightly too accurate.

The pitot value sent to the firmware is the dynamic pressure of the FDM's air. The hover thrust
parameter is computed for the firmware's own compensation. No sensor value is adjusted to make the two
atmospheres agree.

`--home` gets the airfield elevation. Latitude and longitude stay at the Ankara field in every
preset. They only place the origin: the ground is flat and gravity is constant.

## Reynolds number

The aerodynamic tables have no Reynolds-number dimension, and none of the CFD cases separates it. The
model assumes that the coefficients do not depend on it. No correction is applied.

`AirState.reynolds` reports it as a diagnostic, with Sutherland viscosity and the 0.457 m reference
chord. At 22 m/s it is 0.69 million at sea level, 0.63 in Ankara, 0.59 at 2000 m and 0.53 on the hot
day; the supported extremes are 0.40 and 0.87 million. The CFD ran at about 0.7 million (25 m/s,
1.092 kg/m³, standard viscosity). The propeller tables carry the same assumption.

## Records

The manifest stores the selection, model version, temperature and pressure assumptions, the
airfield and the initial state. Every frame stores `air_density_kg_m3` and
`equivalent_airspeed_m_s`. Fly estimates lift from the recorded density.

Recordings without an atmosphere stay as they are. They read "air not recorded", and their earlier
profile keeps its single density.

## Reproducing the numbers

```sh
python scripts/report_atmospheres.py --output report.md
python -m pytest -q tests/test_atmosphere.py tests/test_aero_atmosphere.py \
  tests/test_density_propulsion.py tests/test_sitl_atmosphere.py tests/test_sitl_airspeed.py
```
