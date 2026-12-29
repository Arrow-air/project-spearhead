"""Offline PT1.5 field reconstruction. Never changes the hosted or firmware defaults."""
from dataclasses import replace
import math

from .aircraft import load_aircraft_config
from .pusher import estimate_pusher
from .tail_incidence import minus_two_degrees


def inonu_pt15(*, servo3_max_us, mass_kg, rho=1.140, pusher_voltage_v=44.4, tail_delta=False):
    """Produce AircraftParams for the shared FDM. Supply the endpoint from the recording.

    ``tail_delta`` applies the -2 deg tail (tail_incidence.py): CFD increments for 17-28 m/s and small
    alpha, held outside. The October derivatives, control increments, inertia and CG remain estimates.
    """
    base = load_aircraft_config("pt15")
    if rho not in (1.021, 1.140):
        raise ValueError("No matching MAD lift curve at this density")
    lift = base.lift_system
    if rho == 1.140:
        lift = replace(lift, performance_path=lift.performance_path.with_name(
            "mad_v8013_150_fluxer26_rho1140.csv"))
    old = base.pusher_system
    low, high = old.esc["pwm_range_us"]
    if not low < servo3_max_us <= high:
        raise ValueError("SERVO3_MAX outside the assumed AMPX range")
    if not all(math.isfinite(x) and x > 0 for x in (rho, mass_kg)):
        raise ValueError("Expected positive finite mass and air density")
    system = replace(
        old, option="hobbywing190", label="5230SL 190KV / wood 20x12 (APC proxy)",
        motor={"model": "HOBBYWING PLATINUM 5230SL 190KV", "kv_rpm_per_v": 190,
               "no_load_current_a": 2.66831009,
               "data_edition": "Hobbywing 44.4 V fit (hobbywing_5230sl_190_source.json)"},
        equivalent_resistance_ohm=0.032840212,
        output_limit=(servo3_max_us - low) / (high - low),
        propeller={**old.propeller, "model": "Wood 20x12 (APC Sport map and RPM bound as proxy)"})
    ref = base.aerodb_reference
    return replace(base, aircraft_id="pt15_inonu", aircraft_label="PT1.5 İnönü (research)",
                   aircraft_description="190KV estimate, APC proxy, assumed CG and inertia. "
                                        + ("Local -2 deg tail increment." if tail_delta else "October tail."),
                   rho=rho, mass=mass_kg, lift_system=lift, pusher_system=system, pusher_voltage_v=pusher_voltage_v,
                   tail_increment=minus_two_degrees(ref.S, ref.c) if tail_delta else None,
                   Tmax=estimate_pusher(system, pusher_voltage_v, 1, 0, rho)["thrust_n"])


# Motor numbers in FR/RR/RL/FL order. ESC instances 4..7 correspond to C5..8.
MOTOR_ORDER = (1, 4, 2, 3)


def replay_frame(params, c3_us, c5_to_c8_us, esc4_to_7_v):
    """Map a measured propulsion frame to the shared FDM. No inferred surface input."""
    from .controls import Control
    if params.aircraft_id != "pt15_inonu":
        raise ValueError("Expected the İnönü profile")
    low, high = params.pusher_system.esc["pwm_range_us"]
    span = params.pusher_system.output_limit * (high - low)
    if not low <= c3_us <= low + span + 1e-8:
        raise ValueError("C3 outside recording endpoints")
    if len(c5_to_c8_us) != 4 or not all(1000 <= v <= 2000 for v in c5_to_c8_us):
        raise ValueError("Expected C5..8 in 1000..2000 us")
    if len(esc4_to_7_v) != 4 or not all(36 <= v <= 50.4 for v in esc4_to_7_v):
        raise ValueError("Expected four in-range ESC voltages")
    voltages = tuple(float(esc4_to_7_v[i-1]) for i in MOTOR_ORDER)
    lift = tuple((c5_to_c8_us[i-1] - 1000.) / 1000. for i in MOTOR_ORDER)
    return (replace(params, lift_voltages_v=voltages),
            Control(0., 0., 0., (c3_us-low)/span, lift_motor_throttles=lift))


# ESC.RawRPM per shaft RPM. Evidence: IMU vibration at 1.50 and 2.99 times RawRPM (once and twice per
# revolution) in Logs 45 and 54, and the manufacturer's RPM table within about 1 %. The cause is not
# known. A 28-pole motor read by an ESC set to 42 poles would give exactly 2/3, but nobody has checked
# either number on the aircraft. ArduPilot passes the DroneCAN value through unchanged.
RAW_RPM_SCALE = 2/3


def shaft_rpm(raw_rpm):
    """Shaft speed for a recorded ESC.RawRPM. Telemetry only: never scales thrust or torque."""
    return raw_rpm/RAW_RPM_SCALE


def predict_raw_rpm(static_rpm, previous, dt, *, tau=.075, scale=RAW_RPM_SCALE):
    """Observation model of ESC.RawRPM for a table RPM. Never feed it back into the thrust table.

    ``scale`` is the observed RawRPM to shaft ratio. ``tau`` minimizes the error on Log 54 and includes telemetry
    latency; it is not a measured motor time constant.
    """
    if not all(math.isfinite(v) and v >= 0 for v in (static_rpm, previous, dt, tau, scale)):
        raise ValueError("Expected finite nonnegative RPM, time and scale")
    target = scale * static_rpm
    if not tau:
        return target
    return previous + (target-previous) * (-math.expm1(-dt/tau))
