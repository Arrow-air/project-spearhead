"""The post-transition cruise command: FBWA stick mapping, when it starts and when it is withdrawn."""

import numpy as np
import pytest
import yaml

from spearhead.controls import Control
from spearhead.gui.flight_setup import FlightSetup
from spearhead.sitl.backend import CONFIG_ROOT, load_setup
from spearhead.sitl.fbwa_command import CRUISE_RAMP_S, PostTransition, cruise_target, pitch_pwm, throttle_pwm

PARAMETERS = {"PTCH_TRIM_DEG": 2., "PTCH_LIM_MAX_DEG": 20., "PTCH_LIM_MIN_DEG": -25., "AIRSPEED_MIN": 18.}
TARGET = {"rc2_us": 1520, "rc3_us": 1700}


def test_throttle_stick_covers_the_whole_channel_without_a_dead_zone():
    """``RC_Channel::get_control_in`` with ``no_deadzone``: 1900 us is 90 % of the pusher channel."""
    assert [throttle_pwm({}, x) for x in (0, .5, .9, 1)] == [1000, 1500, 1900, 2000]
    assert throttle_pwm({"RC3_MIN": 1100, "RC3_MAX": 1900}, .5) == 1500
    for bad in (-.01, 1.01):
        with pytest.raises(ValueError):
            throttle_pwm({}, bad)


def test_pitch_stick_is_relative_to_the_trim_and_uses_each_limit():
    assert pitch_pwm(PARAMETERS, 2.) == 1500 and pitch_pwm(PARAMETERS, 12.) == 1750 and pitch_pwm(PARAMETERS, -10.5) == 1250
    with pytest.raises(ValueError, match="pitch limits"):
        pitch_pwm(PARAMETERS, 23.)
    with pytest.raises(ValueError, match="KFF"):
        pitch_pwm({**PARAMETERS, "KFF_THR2PTCH": .1}, 2.)


def test_a_trim_too_slow_for_the_firmware_is_refused():
    state = np.zeros(12); state[7] = np.radians(2)
    assert cruise_target(PARAMETERS, state, Control(0., 0., 0., .7), 22.)["rc3_us"] == 1700
    with pytest.raises(ValueError, match="AIRSPEED_MIN"):
        cruise_target(PARAMETERS, state, Control(0., 0., 0., .7), 18.)


def test_nothing_changes_before_every_present_condition_holds():
    post = PostTransition(TARGET)
    for fbwa, idle in ((True, True), (False, True), (True, False)):
        assert post.sticks(20., 1900, fbwa, idle) == (1500, 1900, None)          # no "Transition done" yet
    post.firmware_message("Transition done")
    assert post.sticks(21., 1900, False, True)[2] is None and post.sticks(22., 1900, True, False)[2] is None
    assert post.sticks(23., 1900, True, True) == (1500, 1900, "cruise_command_started")


def test_the_move_is_a_ramp_without_a_step():
    post = PostTransition(TARGET); post.firmware_message("Transition done")
    out = [post.sticks(23+i*.05, 1900, True, True) for i in range(121)]
    rc3 = [o[1] for o in out]
    assert max(abs(np.diff(rc3))) <= 3 and rc3[0] == 1900 and rc3[-1] == 1700 and out[-1][0] == 1520
    assert [round(i*.05, 2) for i, o in enumerate(out) if o[2] == "cruise_command_reached"] == [CRUISE_RAMP_S]


@pytest.mark.parametrize("text", ["Transition airspeed wait", "Transition failed", "Transition started 12.0", "Transition failed: timed out"])
def test_a_renewed_or_failed_transition_withdraws_the_cruise(text):
    post = PostTransition(TARGET)
    assert not post.firmware_message(text)                                       # nothing to withdraw yet
    post.firmware_message("Transition done"); post.sticks(23., 1900, True, True)
    assert post.firmware_message(text)
    assert post.sticks(30., 1840, True, True) == (1500, 1840, None)              # the transition command again


def test_a_failed_transition_never_starts_it():
    post = PostTransition(TARGET)
    post.firmware_message("Transition failed, exceeded time limit")
    assert all(post.sticks(t, 1900, True, True)[2] is None for t in range(20, 60))


def test_flight_setup_selects_it_and_the_regression_does_not():
    transition = FlightSetup(initial_point="hover80", altitude_m=80, maneuver="transition", duration_s=60).config()
    assert transition["post_transition"] == "trim_cruise"
    assert "post_transition" not in FlightSetup(initial_point="hover20", maneuver="hold").config()
    config = yaml.safe_load((CONFIG_ROOT/"regression_transition_fixed_throttle.yaml").read_text())
    assert config["post_transition"] == "fixed_throttle"


def test_an_unknown_command_is_refused(tmp_path):
    config = yaml.safe_load((CONFIG_ROOT/"regression_transition_fixed_throttle.yaml").read_text())
    config["post_transition"] = "altitude_hold"
    (tmp_path/"c.yaml").write_text(yaml.safe_dump(config))
    with pytest.raises(ValueError, match="post_transition"):
        load_setup(tmp_path/"c.yaml")
