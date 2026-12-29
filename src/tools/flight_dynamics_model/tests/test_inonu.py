from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest

from spearhead.aero import aero_loads, aero_model
from spearhead.aircraft import load_aircraft_config
from spearhead.controls import Control
from spearhead.inonu import inonu_pt15
from spearhead.propulsion import hover_collective, pusher_performance
from spearhead.sitl.actuators import Channel
from spearhead.sitl.backend import check_pusher_endpoints

ROOT = Path(__file__).resolve().parents[1]
FULL = Control(0., 0., 0., 1.)


def field(**kwargs):
    return inonu_pt15(**{"servo3_max_us": 1495, "mass_kg": 25, **kwargs})


def test_field_fit():
    from scripts.fit_hobbywing_pusher_motor import fit, load_points
    source, points = load_points(ROOT / "data/propulsion/hobbywing_5230sl_190_source.json")
    mask = points["current_a"] <= 80
    assert mask.sum() == 63
    result = fit(source, {k: v[mask] for k, v in points.items()})
    motor = field().pusher_system
    assert motor.motor["kv_rpm_per_v"] == 190
    assert motor.motor["no_load_current_a"] == pytest.approx(result["idle"])
    assert motor.equivalent_resistance_ohm == pytest.approx(result["resistance"])
    assert result["current_rms"] < .015


def test_endpoint_once_and_independent_supply():
    params = field()
    check_pusher_endpoints(Channel(number=3, minimum=1050, maximum=1495), params.pusher_system)
    assert params.pusher_system.duty(1., 44.4) == .5
    assert pusher_performance(params=params, control=FULL)["thrust_n"] == params.Tmax
    other = replace(params, battery=replace(params.battery, voltage_v=42.))
    assert pusher_performance(FULL, other) == pusher_performance(FULL, params)
    assert hover_collective(other) > hover_collective(params)
    assert field(pusher_voltage_v=42.).Tmax < params.Tmax
    assert pusher_performance(replace(FULL, throttle=.5), field(servo3_max_us=1940)) == pusher_performance(FULL, params)
    assert load_aircraft_config("pt15").pusher_system.motor["kv_rpm_per_v"] == 380


def test_density_consistent(tmp_path):
    from scripts.build_mad_lift_curve import load_sheet, fit, write_curve
    data, sheet = load_sheet()
    path = tmp_path / "lift.csv"
    write_curve(path, fit(data, sheet), 1.14, .3)
    assert path.read_bytes() == (ROOT / "data/propulsion/mad_v8013_150_fluxer26_rho1140.csv").read_bytes()
    collectives = [hover_collective(field(rho=rho)) for rho in (1.021, 1.08, 1.14, 1.2)]
    assert collectives == sorted(collectives, reverse=True)
    with pytest.raises(ValueError, match="outside the lift model range"):
        field(rho=.4)


def test_tail_increment_origin_and_cg():
    alpha = np.deg2rad(2)
    velocity = 22*np.array([np.cos(alpha), 0., np.sin(alpha)])
    args = (velocity, np.zeros(3), replace(FULL, throttle=0.))
    df = np.array([-.00895, 0., 18.08289])
    for shift in (True, False):
        a = replace(field(), shift_adb_moments_to_cg=shift)
        b = replace(field(tail_delta=True), shift_adb_moments_to_cg=shift)
        delta = np.array(aero_loads(*args, b)) - np.array(aero_loads(*args, a))
        dm = np.array([0., 21.54688, 0.])
        if shift:
            dm -= np.cross(a.cg_body_xyz, df)
        np.testing.assert_allclose(delta, np.array([df, dm])*a.rho/a.aerodb_reference.rho, atol=1e-10)
        np.testing.assert_allclose(aero_loads(*args, b), aero_model(*args, b)[:2], atol=1e-10)


@pytest.mark.parametrize("mass", [22., 25.])
def test_log45_has_insufficient_predicted_thrust_at_22(mass):
    from spearhead.sitl.physics import full_trim
    p = replace(field(mass_kg=mass, tail_delta=True), control_deflection_policy="linear",
                control_surface_limits_deg=(30.,)*3)
    with pytest.raises(ValueError, match="No full six-axis trim"):
        full_trim(p, 22.)
    # Isolate required thrust with the endpoint constraint relaxed in simulation.
    free = replace(p, pusher_system=replace(p.pusher_system, output_limit=1.))
    x, c = full_trim(free, 22.)
    assert pusher_performance(c, free, x[3])["thrust_n"] > pusher_performance(FULL, p, x[3])["thrust_n"]


def test_replay_preserves_order_supply_and_moment():
    from spearhead.inonu import replay_frame
    from spearhead.propulsion import LiftLoads, lift_curve
    base = field(servo3_max_us=1940)
    p, c = replay_frame(base, 1495, [1600, 1700, 1800, 1900], [40, 41, 42, 43])
    assert c.lift_motor_throttles == (.6, .9, .7, .8)
    assert c.throttle == .5 and p.lift_voltages_v == (40, 43, 41, 42)
    assert pusher_performance(c, p) == pusher_performance(c, base)
    loads = LiftLoads.evaluate(c, p)
    curve = lift_curve(p)
    expected = [curve.lookup(v, u) for v, u in zip((40, 43, 41, 42), (.6, .9, .7, .8))]
    assert list(loads.samples) == expected
    force = np.array([[0, 0, -s["thrust_n"]] for s in expected])
    np.testing.assert_allclose(loads.force, force.sum(0))
    moment = np.cross(np.array(p.lift_system.positions_body_m)-p.cg_body_xyz, force).sum(0)
    moment[2] += np.dot(p.lift_system.reaction_torque_signs, [s["torque_nm"] for s in expected])
    np.testing.assert_allclose(loads.moment, moment)
    with pytest.raises(ValueError):
        loads.check(c, base)
    u = hover_collective(p)
    assert sum(curve.lookup(v, u)["thrust_n"] for v in p.lift_voltages_v) == pytest.approx(p.mass*p.g)


def test_replay_no_double_limit_or_missing_data():
    from spearhead.inonu import replay_frame
    from spearhead.propulsion import LiftLoads
    base = field()
    p, c = replay_frame(base, 1495, [1000]*4, [44.4]*4)
    assert c.throttle == 1 and p.pusher_system.duty(c.throttle, 44.4) == .5
    assert LiftLoads.evaluate(c, p).force == (0., 0., 0.)
    for v in ([44.]*3, [0.]*4, [float("nan")]*4, [51]*4):
        with pytest.raises(ValueError):
            replay_frame(base, 1495, [1000]*4, v)
    with pytest.raises(ValueError):
        replay_frame(base, 1940, [1000]*4, [44.4]*4)


def test_rpm_observation_filter():
    from spearhead.inonu import predict_raw_rpm, shaft_rpm
    assert predict_raw_rpm(3000, 0, .075) == pytest.approx(2000*(1-np.exp(-1)))
    assert predict_raw_rpm(3000, 0, .01, tau=0) == pytest.approx(2000)
    assert shaft_rpm(2000) == pytest.approx(3000)
    assert predict_raw_rpm(0, 2000, .075) == pytest.approx(2000/np.e)
    with pytest.raises(ValueError):
        predict_raw_rpm(1000, 0, -1.)


def test_telemetry_gap_is_not_filled():
    from scripts.replay_inonu import interpolate
    series = np.array([[0., 41.], [.5, 43.], [3., 42.]])
    assert interpolate(np.array([.25]), series, 1.)[0, 0] == 42.
    for t in (1., -1., 4.):
        with pytest.raises(ValueError):
            interpolate(np.array([t]), series, 1.)
