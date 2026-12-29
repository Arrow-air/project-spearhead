"""Lift and pusher moments against hand-written lever arms, and the budget against the production model.

Body axes: x forward, y right, z down. +Mx rolls right, +My pitches up, +Mz yaws right. Lift thrust
points up (-z). Rotor order front right, rear right, rear left, front left; PT1 CAD v35 puts the motor
axes at x +0.675 / -0.750 m and y +/-0.550 m from the wing main spar, which is the quarter chord.
"""
from dataclasses import replace

import numpy as np
import pytest

from spearhead.controls import Control
from spearhead.inonu import inonu_pt15
from spearhead.moment_budget import ROTORS, about, check, moment_budget
from spearhead.propulsion import lift_propulsion, pusher_propulsion

CG = np.array([-.040, 0., .065])
STATIONS = {0: (.675, .55), 1: (-.750, .55), 2: (-.750, -.55), 3: (.675, -.55)}


def model(**kwargs):
    return replace(inonu_pt15(servo3_max_us=1940, mass_kg=24, tail_delta=True), control_deflection_policy="linear",
                   control_surface_limits_deg=(30.,)*3, **kwargs)


def lift(params, *throttles):
    return lift_propulsion(Control(0., 0., 0., 0., lift_motor_throttles=throttles), params)


@pytest.mark.parametrize("rotor", range(4))
def test_isolated_rotor(rotor):
    params = model()
    force, moment, samples = lift(params, *(.6 if i == rotor else 0. for i in range(4)))
    thrust, torque = samples[rotor]["thrust_n"], samples[rotor]["torque_nm"]
    x, y = STATIONS[rotor]
    assert thrust > 40
    np.testing.assert_allclose(force, [0., 0., -thrust])
    # Right rotors roll left, front rotors pitch up; front right and rear left yaw right.
    np.testing.assert_allclose(moment, [-y*thrust, (x-CG[0])*thrust, (1 if rotor in (0, 2) else -1)*torque])
    assert np.sign(moment[0]) == (-1 if rotor in (0, 1) else 1)
    assert np.sign(moment[1]) == (1 if rotor in (0, 3) else -1)


def test_symmetric_thrust():
    params = model()
    _, moment, samples = lift(params, .6, .6, .6, .6)
    total = 4*samples[0]["thrust_n"]
    # The rotor centroid is 2.5 mm ahead of the design CG; roll and yaw cancel.
    np.testing.assert_allclose(moment, [0., (-.0375-CG[0])*total, 0.], atol=1e-9)
    # At 24 kg, 6 cm of CG travel is 14.1 N m of hover pitch moment.
    weight = params.mass*params.g
    aft = lift(replace(params, cg_body_xyz=CG-[.06, 0., 0.]), .6, .6, .6, .6)[1][1]
    assert (aft-moment[1])/total*weight == pytest.approx(.06*weight) == pytest.approx(14.12, abs=.01)


def test_asymmetric_thrust():
    params = model()
    _, moment, s = lift(params, .7, .6, .5, .4)
    t = [v["thrust_n"] for v in s]
    q = [v["torque_nm"] for v in s]
    np.testing.assert_allclose(moment, [.55*(t[2]+t[3]-t[0]-t[1]), .715*(t[0]+t[3])-.710*(t[1]+t[2]),
                                        q[0]-q[1]+q[2]-q[3]])


def test_pusher_line_and_voltage():
    params = model()
    force, moment = pusher_propulsion(Control(0., 0., 0., 1.), params)
    # The thrust line is 15 mm above the design CG: forward thrust pitches down slightly.
    np.testing.assert_allclose(moment, [0., (.050-.065)*force[0], 0.], atol=1e-12)
    assert force[0] > 100 and force[1] == force[2] == 0
    np.testing.assert_allclose(about((-.374, 0., .050), CG, force), moment)


@pytest.mark.parametrize("shift", [(0., 0., 0.), (-.06, .02, -.04)])
def test_budget_closes_on_the_production_model(shift):
    rng = np.random.default_rng(5)
    params = replace(model(), cg_body_xyz=CG+shift, lift_voltages_v=(44., 43., 42., 45.))
    for _ in range(40):
        speed, alpha, beta = rng.uniform(3, 28), rng.uniform(-.15, .2), rng.uniform(-.3, .3)
        velocity = speed*np.array([np.cos(alpha)*np.cos(beta), np.sin(beta), np.sin(alpha)*np.cos(beta)])
        state = np.r_[0., 0., -50., velocity, rng.uniform(-.4, .4, 3), rng.uniform(-.6, .6, 3)]
        control = Control(*rng.uniform(-.25, .25, 3), rng.uniform(0, 1), lift_motor_throttles=tuple(rng.uniform(.1, .9, 4)))
        assert check(params, state, control, rng.uniform(-4, 4, 3)) < 1e-9
    budget = moment_budget(params, state, control)
    assert list(budget)[:5] == [*ROTORS, "pusher"]


def test_surface_and_tail_signs():
    params = model()
    state = np.r_[0., 0., -50., 22., 0., .8, np.zeros(6)]
    budget = moment_budget(params, state, Control(np.radians(5), np.radians(5), np.radians(5), 0., lift_motor_throttles=(0.,)*4))
    assert budget["elevator"][1][1] < 0          # trailing edge down pitches down
    assert budget["aileron"][1][0] > 0           # right roll
    assert budget["rudder"][1][2] > 0            # yaw right
    assert budget["tail incidence increment"][1][1] > 15     # -2 deg tail pitches up
    assert budget["tail incidence increment"][0][2] > 0      # by pushing the tail down
