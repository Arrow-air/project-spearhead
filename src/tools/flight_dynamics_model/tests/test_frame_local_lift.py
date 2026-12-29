"""Lift rotor loads are evaluated once per physics frame and reused (LiftLoads).

The physics must stay bit-for-bit identical to evaluating lift propulsion in every
RK4 stage, in the sensor loads and in the battery current, as before. The reference
stepping below is the frame loop as it was before the reuse (commit 9197184): it calls
the standalone functions, which evaluate lift propulsion themselves. Bit-identity
holds on every platform because the reuse only skips repeated, identical calls.

In an atmosphere the lift density belongs to the altitude where the frame starts, so there the
reference evaluates lift anew for every consumer at that density. How little the density changes
within a frame is tested separately (test_density_at_the_frame_start_is_enough).
"""

from dataclasses import replace
import math
import random

import numpy as np
import pytest
import yaml

from spearhead import propulsion
from spearhead.controls import Control
from spearhead.dynamics import dynamics
from spearhead.force_moment import compute_force_moment_breakdown
from spearhead.propulsion import LiftLoads, lift_propulsion, propulsion_model
from spearhead.rotations import euler_body_to_ned
from spearhead.sitl.backend import CONFIG_ROOT, load_setup
from spearhead.sitl.battery import BatteryModel
from spearhead.sitl.failures import Failure
from spearhead.sitl.physics import sensor_state


def reference_advance(physics, dt, control, *, stage_density=False):
    """Physics.advance as of 9197184: no reuse, every consumer evaluates lift itself."""
    x = physics.state.copy()
    params = physics.params
    rho = params.density_at(-x[2])

    def lift():
        """A fresh evaluation, or None to let the consumer evaluate at its own state."""
        return None if params.atmosphere is None or stage_density else LiftLoads.evaluate(control, params, rho)
    if not physics.hold and physics.release_time is None:
        spinning = control.lift_throttle > 0 or any(v > 0 for v in (control.lift_motor_throttles or ()))
        if physics.ground is None or spinning:
            physics.release_time = physics.time
    if physics.hold:
        x[:3] += (euler_body_to_ned(*x[6:9]) @ x[3:6]) * dt
    else:
        n = math.ceil(dt / physics.max_step)
        h = dt / n
        for i in range(n):
            t = physics.time + i*h
            k1 = physics.derivative(t, x, control, lift())
            k2 = physics.derivative(t+h/2, x+h*k1/2, control, lift())
            k3 = physics.derivative(t+h/2, x+h*k2/2, control, lift())
            k4 = physics.derivative(t+h, x+h*k3, control, lift())
            x += h*(k1+2*k2+2*k3+k4)/6
            if not np.isfinite(x).all() or abs(x[7]) >= math.radians(85) or x[2] >= (0 if physics.ground is None else .05):
                raise ValueError("Physics diverged, reached ground, or approached Euler singularity")
    physics.state, physics.time = x, physics.time + dt
    reading = None
    if physics.battery is not None:
        current = physics.battery.pack_current(control, params, lift(), rho)
        physics.battery.consume(current, dt)
        reading = physics.battery.reading(current)
    return sensor_state(physics.time, x, physics.params, control, hold=physics.hold, ground=physics.ground,
                        battery=reading, wind_ned=physics.wind_ned(physics.time), lift_loads=lift())


def pair(tmp_path, name="quad_hover.yaml", **changes):
    """Two independent Physics instances from the same setup (one per stepping method)."""
    config = yaml.safe_load((CONFIG_ROOT / name).read_text())
    config.update(changes)
    path = tmp_path / f"setup-{len(list(tmp_path.iterdir()))}.yaml"
    path.write_text(yaml.safe_dump(config))
    first, _, manifest = load_setup(path)
    second, _, _ = load_setup(path)
    return first, second, Control(**manifest["trim_control"])


def commands(trim, frames, seed, spread=.02):
    """Time-varying, asymmetric per-motor commands around trim, with zero and full throttle."""
    rng = random.Random(seed)
    base = trim.lift_motor_throttles or (trim.lift_throttle,)*4
    sequence = []
    for frame in range(frames):
        lift = tuple(min(1., max(0., value + rng.uniform(-spread, spread))) for value in base)
        if frame % 97 == 13:
            lift = (0., lift[1], lift[2], lift[3])  # one motor at zero
        if frame % 89 == 7:
            lift = (lift[0], 1., lift[2], lift[3])  # one motor at full throttle
        sequence.append(replace(trim, lift_motor_throttles=lift,
                                de=rng.uniform(-.02, .02), da=rng.uniform(-.02, .02), dr=rng.uniform(-.02, .02)))
    return sequence


def assert_same_flight(optimized, reference, sequence, *, failure=None, release_at=None):
    for frame, control in enumerate(sequence):
        if release_at is not None and frame == release_at:
            optimized.hold = reference.hold = False
        applied_optimized = control if failure is None else failure.apply(control, optimized)
        applied_reference = control if failure is None else failure.apply(control, reference)
        assert applied_optimized == applied_reference
        sensor = optimized.advance(.005, applied_optimized)
        expected = reference_advance(reference, .005, applied_reference)
        assert sensor == expected, f"sensor output differs at frame {frame}"
        assert optimized.state.tobytes() == reference.state.tobytes(), f"state differs at frame {frame}"
        assert optimized.time == reference.time
        if optimized.battery is not None:
            assert optimized.battery.consumed_ah == reference.battery.consumed_ah


class Stabilizer:
    """A test-only attitude hold, so that a long free flight stays bounded.

    Commands depend on each flight's own state, as the firmware's do, so the two
    flights receive identical commands only while their states stay identical.
    """

    def __init__(self, params, trim):
        self.trim = trim
        base = np.array(trim.lift_motor_throttles)
        moments = []
        for motor in range(4):
            step = base.copy()
            step[motor] += 1e-3
            moments.append((lift_propulsion(replace(trim, lift_motor_throttles=tuple(step)), params)[1]
                            - lift_propulsion(trim, params)[1])/1e-3)
        self.mixer = np.linalg.pinv(np.array(moments).T)
        self.rng = random.Random(12)

    def __call__(self, state):
        phi, theta, _ = state[6:9]
        p, q, r = state[9:12]
        desired = np.array([-8*phi - 3*p, -8*theta - 3*q, -2*r]) + [self.rng.uniform(-.5, .5) for _ in range(3)]
        lift = np.clip(np.array(self.trim.lift_motor_throttles) + self.mixer @ desired, 0, 1)
        return replace(self.trim, lift_motor_throttles=tuple(float(v) for v in lift))


def test_long_closed_loop_hover_is_bit_identical(tmp_path):
    optimized, reference, trim = pair(tmp_path)
    optimized.hold = reference.hold = False
    pilot_optimized, pilot_reference = Stabilizer(optimized.params, trim), Stabilizer(reference.params, trim)
    for frame in range(4000):  # 20 s of free flight, no resets
        command = pilot_optimized(optimized.state)
        assert command == pilot_reference(reference.state)
        assert_same_flight(optimized, reference, [command])
    assert abs(optimized.state[6]) < .3 and abs(optimized.state[7]) < .3


def test_varying_asymmetric_open_loop_commands_are_bit_identical(tmp_path):
    optimized, reference, trim = pair(tmp_path)
    optimized.hold = reference.hold = False
    assert_same_flight(optimized, reference, commands(trim, 400, seed=1))


@pytest.mark.parametrize("cg_x", [-.06, -.025])
def test_other_cg_positions_are_bit_identical(tmp_path, cg_x):
    optimized, reference, trim = pair(tmp_path, cg_body_xyz_m=[cg_x, 0., .065])
    optimized.hold = reference.hold = False
    assert_same_flight(optimized, reference, commands(trim, 400, seed=2))


def test_other_battery_configuration_and_voltage_are_bit_identical(tmp_path):
    optimized, reference, trim = pair(tmp_path)
    # Another pack (cells, capacity, resistance, charge) and another lift-curve voltage.
    voltage = optimized.params.battery.voltage_v - 2.
    for physics in (optimized, reference):
        physics.params = replace(physics.params, battery=replace(physics.params.battery, voltage_v=voltage))
        physics.battery = BatteryModel(cells=12, capacity_ah=16., resistance_ohm=.06, consumed_ah=3.)
        physics.hold = False
    assert_same_flight(optimized, reference, commands(trim, 400, seed=3))


def test_wind_and_gusts_are_bit_identical(tmp_path):
    wind = {"speed_m_s": 5., "from_deg": 45., "gusts": [{"start_s": .5, "duration_s": 1., "speed_m_s": 4.,
                                                          "from_deg": 45.}]}
    optimized, reference, trim = pair(tmp_path, wind=wind)
    for physics in (optimized, reference):
        physics.hold = False
    assert_same_flight(optimized, reference, commands(trim, 500, seed=4))


def test_motor_failure_is_applied_before_the_frame_and_bit_identical(tmp_path):
    optimized, reference, trim = pair(tmp_path)
    for physics in (optimized, reference):
        physics.hold = False
    failure = Failure("lift_rr_out", start_s=.5)
    assert_same_flight(optimized, reference, commands(trim, 160, seed=5), failure=failure)
    assert failure.active(optimized)


def test_hold_release_and_ground_start_are_bit_identical(tmp_path):
    optimized, reference, trim = pair(tmp_path)
    assert optimized.hold and reference.hold
    assert_same_flight(optimized, reference, commands(trim, 300, seed=6), release_at=100)
    ground_optimized, ground_reference, ground_trim = pair(tmp_path, "quad_ground.yaml")
    assert not ground_optimized.hold
    idle = [replace(ground_trim, lift_motor_throttles=(0.,)*4)]*40
    assert_same_flight(ground_optimized, ground_reference, idle + commands(ground_trim, 300, seed=7, spread=.01))
    assert ground_optimized.release_time is not None


def test_independent_flights_do_not_share_lift_loads(tmp_path):
    first, first_reference, trim = pair(tmp_path)
    second, second_reference, _ = pair(tmp_path, cg_body_xyz_m=[-.06, 0., .065])
    for physics in (first, first_reference, second, second_reference):
        physics.hold = False
    first_inputs, second_inputs = commands(trim, 300, seed=8), commands(trim, 300, seed=9)
    for frame in range(300):  # Interleaved, as two flights in one process would be.
        assert_same_flight(first, first_reference, first_inputs[frame:frame+1])
        assert_same_flight(second, second_reference, second_inputs[frame:frame+1])


def test_lift_propulsion_runs_once_per_frame(tmp_path, monkeypatch):
    optimized, _, trim = pair(tmp_path)
    optimized.hold = False
    calls = []
    original = propulsion.lift_propulsion
    monkeypatch.setattr(propulsion, "lift_propulsion", lambda *a: calls.append(1) or original(*a))
    for control in commands(trim, 10, seed=10):
        optimized.advance(.005, control)
    # Previously ten per frame: eight RK4 stages, the sensor loads and the battery current.
    assert len(calls) == 10
    optimized.hold = True
    optimized.advance(.005, trim)
    assert len(calls) == 11  # held: battery current only, as before


def test_changed_commands_change_loads_in_the_next_frame(tmp_path):
    optimized, _, trim = pair(tmp_path)
    optimized.hold = False
    first = optimized.advance(.005, trim)
    stronger = replace(trim, lift_motor_throttles=tuple(min(1., v + .05) for v in trim.lift_motor_throttles))
    second = optimized.advance(.005, stronger)
    assert second["imu"]["accel_body"][2] < first["imu"]["accel_body"][2] - .5
    assert second["battery"]["current"] > first["battery"]["current"]


def test_loads_for_other_commands_or_aircraft_are_refused(tmp_path):
    physics, _, trim = pair(tmp_path)
    params = physics.params
    loads = LiftLoads.evaluate(trim, params)
    other = replace(trim, lift_motor_throttles=(0.5,)*4)
    with pytest.raises(ValueError, match="other lift commands"):
        propulsion_model(other, params, 0., lift_loads=loads)
    with pytest.raises(ValueError, match="other lift commands"):
        propulsion_model(trim, replace(params), 0., lift_loads=loads)
    with pytest.raises(ValueError, match="other lift commands"):
        physics.battery.pack_current(other, params, loads)
    state = physics.state.copy()
    with pytest.raises(ValueError, match="other lift commands"):
        dynamics(0., state, params, other, lift_loads=loads)


def test_the_november_profile_is_bit_identical_without_any_atmosphere(tmp_path):
    from spearhead.gui.flight_setup import FlightSetup
    config = FlightSetup("pt15", "hover20", "hold").config()
    optimized, reference, trim = pair(tmp_path, **config)
    assert optimized.params.atmosphere is None
    optimized.hold = reference.hold = False
    assert_same_flight(optimized, reference, commands(trim, 150, 5))


def test_density_at_the_frame_start_is_enough(tmp_path):
    """Against density taken at every RK4 stage: a 2 s climb differs by far less than any model error."""
    frame, stage, trim = pair(tmp_path)
    frame.hold = stage.hold = False
    climb = replace(trim, lift_motor_throttles=tuple(v+.05 for v in trim.lift_motor_throttles))
    for _ in range(400):
        frame.advance(.005, climb)
        reference_advance(stage, .005, climb, stage_density=True)
    assert frame.state[5] < -1.5
    np.testing.assert_allclose(frame.state, stage.state, atol=2e-5)


def test_reused_loads_cannot_be_modified():
    from spearhead.aircraft import load_aircraft_config
    from spearhead.propulsion import hover_trim_control
    params = load_aircraft_config("pt15")
    loads = LiftLoads.evaluate(hover_trim_control(params), params)
    with pytest.raises(ValueError):
        loads.force_b[2] = 0.
    with pytest.raises(ValueError):
        loads.moment_b += 1.
    with pytest.raises(TypeError):
        loads.samples[0]["thrust_n"] = 0.
    with pytest.raises(AttributeError):
        loads.commands = ()


def test_standalone_functions_give_the_same_results_with_or_without_reuse():
    from spearhead.aircraft import load_aircraft_config
    from spearhead.propulsion import hover_trim_control
    params = load_aircraft_config("pt15")
    trim = hover_trim_control(params)
    rng = np.random.default_rng(11)
    for _ in range(200):
        control = replace(trim, lift_motor_throttles=tuple(rng.uniform(0, 1, 4)), throttle=float(rng.uniform(0, 1)))
        x = np.r_[0., 0., -20., rng.uniform(-3, 25, 3), rng.uniform(-.4, .4, 3), rng.uniform(-.5, .5, 3)]
        loads = LiftLoads.evaluate(control, params)
        assert dynamics(0., x, params, control).tobytes() == dynamics(0., x, params, control, lift_loads=loads).tobytes()
        plain = compute_force_moment_breakdown(0., x, params, control)
        reused = compute_force_moment_breakdown(0., x, params, control, lift_loads=loads)
        assert all(plain[k][f].tobytes() == reused[k][f].tobytes() for k in plain for f in ("force_b", "moment_b"))
        force, moment, samples = lift_propulsion(control, params)
        assert loads.force_b.tobytes() == force.tobytes() and loads.moment_b.tobytes() == moment.tobytes()
        assert [dict(s) for s in loads.samples] == samples


def test_aircraft_without_lift_system_or_lift_data_still_works():
    from spearhead.aircraft import load_aircraft_config
    params = load_aircraft_config("reference_design")
    assert params.lift_system.performance_path is None
    loads = LiftLoads.evaluate(Control(0, 0, 0, .5), params)
    assert loads.commands == (0.,)*4 and not loads.force_b.any() and loads.samples == ()
    with pytest.raises(ValueError, match="No lift performance curve"):
        LiftLoads.evaluate(Control(0, 0, 0, .5, lift_throttle=.3), params)
    no_lift = replace(params, lift_system=None)
    loads = LiftLoads.evaluate(Control(0, 0, 0, .5), no_lift)
    assert loads.commands == () and not loads.moment_b.any()
    with pytest.raises(ValueError, match="no configured lift system"):
        LiftLoads.evaluate(Control(0, 0, 0, .5, lift_throttle=.3), no_lift)
