"""An airborne forward start in a steady wind: trimmed relative to the air, drifting with it."""

import math

import numpy as np
import pytest
import yaml

from spearhead.gui.flight_setup import FlightSetup
from spearhead.rotations import euler_body_to_ned
from spearhead.sitl.backend import CONFIG_ROOT, load_setup
from spearhead.sitl.physics import air_relative_velocity, ardupilot_pitot_airspeed, inertial_state
from spearhead.wind import WindField

WINDS = {"head": (10., 0.), "tail": (10., 180.), "cross": (10., 270.), "mixed": (13., 215.)}
HEADINGS = (0., 90., 217.)


def prepared(tmp_path, wind=None, **setup):
    config = FlightSetup(initial_point="trim24", maneuver="hold", speed_m_s=24, altitude_m=100, **setup).config()
    config.pop("wind", None)
    if wind is not None:
        config["wind"] = wind
    path = tmp_path/"setup.yaml"
    path.write_text(yaml.safe_dump(config))
    return load_setup(path)


@pytest.fixture(scope="module")
def calm(tmp_path_factory):
    return prepared(tmp_path_factory.mktemp("calm"))


def turned(state, heading_deg):
    state = state.copy()
    state[8] = math.radians(heading_deg)
    return state


@pytest.mark.parametrize("heading", HEADINGS)
@pytest.mark.parametrize("name", WINDS)
def test_ground_velocity_is_air_velocity_plus_wind_at_any_heading(calm, name, heading):
    trimmed, wind = turned(calm[0].state, heading), WindField(*WINDS[name]).steady()
    state = inertial_state(trimmed, wind)
    turn = euler_body_to_ned(*trimmed[6:9])
    np.testing.assert_allclose(turn @ state[3:6], turn @ trimmed[3:6]+wind, atol=1e-12)
    np.testing.assert_allclose(air_relative_velocity(state, wind), trimmed[3:6], atol=1e-12)
    np.testing.assert_array_equal(np.delete(state, [3, 4, 5]), np.delete(trimmed, [3, 4, 5]))    # heading, attitude, rates


def test_wind_directions_mean_what_they_say(calm):
    north = turned(calm[0].state, 0.)
    ground = lambda name: euler_body_to_ned(*north[6:9]) @ inertial_state(north, WindField(*WINDS[name]).steady())[3:6]
    assert ground("head")[0] == pytest.approx(14., abs=.05) and ground("tail")[0] == pytest.approx(34., abs=.05)
    assert ground("cross")[1] == pytest.approx(10.)                              # from the west: drifts east


@pytest.mark.parametrize("name", WINDS)
def test_the_start_is_an_equilibrium_without_an_impulse_at_release(tmp_path, name):
    speed, direction = WINDS[name]
    physics, _, manifest = prepared(tmp_path, {"speed_m_s": speed, "from_deg": direction, "onset": "air_start"})
    from spearhead.controls import Control
    control = Control(**manifest["trim_control"])
    # Before the air start the pitot is calibrated in still air; from then on the steady wind is there.
    assert physics.wind_ned(5.) is None
    physics.begin_air_start(physics.state)
    held = physics.derivative(0., physics.state, control)
    before = (physics.wind_ned(5.).copy(), physics.true_airspeed())
    physics.time, physics.hold, physics.release_time = 40., False, 40.
    np.testing.assert_array_equal(physics.wind_ned(40.), before[0])
    assert physics.true_airspeed() == before[1] == pytest.approx(24., abs=1e-9)
    released = physics.derivative(40., physics.state, control)
    np.testing.assert_array_equal(released, held)
    np.testing.assert_allclose(released[[3, 4, 5, 9, 10, 11]], 0, atol=1e-6)
    beta = air_relative_velocity(physics.state, before[0])[1]
    assert abs(beta) < 1e-9
    assert manifest["wind"]["onset"] == "air_start" and "heading unchanged" in manifest["wind"]["initialization"]
    np.testing.assert_allclose(manifest["initial_air_relative_velocity_m_s"], physics.trimmed_state[3:6])


def test_firmware_sees_the_trimmed_airspeed(tmp_path, calm):
    physics, _, _ = prepared(tmp_path, {"speed_m_s": 10, "from_deg": 215, "onset": "air_start"})
    physics.begin_air_start(physics.state)
    assert ardupilot_pitot_airspeed(physics.state, physics.params, physics.wind_ned(0)) == pytest.approx(
        ardupilot_pitot_airspeed(calm[0].state, calm[0].params), abs=1e-9)


def test_calm_air_starts_exactly_as_before(tmp_path, calm):
    physics, _, manifest = prepared(tmp_path, {"speed_m_s": 0, "from_deg": 90, "onset": "air_start"})
    np.testing.assert_array_equal(physics.state, calm[0].state)
    physics.begin_air_start(physics.state)
    assert physics.wind_ned(0) is None and manifest["wind"] is None


def test_a_gust_is_never_part_of_the_start(tmp_path, calm):
    gust = {"start_s": 0., "duration_s": 3., "speed_m_s": 5., "from_deg": 90., "vertical_m_s": 1.}
    physics, _, _ = prepared(tmp_path, {"speed_m_s": 0, "from_deg": 0, "gusts": [gust], "onset": "air_start"})
    np.testing.assert_array_equal(physics.state, calm[0].state)
    both, _, _ = prepared(tmp_path, {"speed_m_s": 8, "from_deg": 0, "gusts": [gust], "onset": "air_start"})
    np.testing.assert_allclose(both.state, inertial_state(calm[0].state, WindField(8., 0.).steady()))
    both.begin_air_start(both.state)
    np.testing.assert_allclose(both.wind_ned(1.5), [-8, 0, 0], atol=1e-12)       # held: steady part alone
    both.release_time = 40.
    np.testing.assert_allclose(both.wind_ned(41.5), [-8, -5, 1], atol=1e-12)     # gust clock from release


def test_a_configuration_without_onset_is_the_wind_step_at_release(tmp_path, calm):
    physics, _, manifest = prepared(tmp_path, {"speed_m_s": 10, "from_deg": 0})
    np.testing.assert_array_equal(physics.state, calm[0].state)
    physics.begin_air_start(physics.state)
    assert physics.wind_ned(0.) is None
    assert manifest["wind"]["onset"] == "release" and manifest["wind"]["initialization"].startswith("step")
    physics.release_time = 0.
    assert physics.true_airspeed() == pytest.approx(34., abs=.05)                # the step the older flights saw


def test_flight_setup_chooses_the_onset_by_the_start():
    forward = FlightSetup(initial_point="trim24", maneuver="hold", speed_m_s=24, altitude_m=100, wind_speed_m_s=5)
    for maneuver in ("hold", "interactive", "back_transition", "pitch_doublet"):
        assert FlightSetup(**{**forward.as_dict(), "maneuver": maneuver, "duration_s": 60}).config()["wind"]["onset"] == "air_start"
    for point, maneuver in (("hover20", "hold"), ("ground", "takeoff_hover_land")):
        assert FlightSetup(initial_point=point, maneuver=maneuver, wind_speed_m_s=5).config()["wind"]["onset"] == "release"


def test_an_ambient_start_is_refused_for_hover(tmp_path):
    config = FlightSetup(initial_point="hover20", maneuver="hold", wind_speed_m_s=5).config()
    config["wind"]["onset"] = "air_start"
    (tmp_path/"h.yaml").write_text(yaml.safe_dump(config))
    with pytest.raises(ValueError, match="airborne forward start"):
        load_setup(tmp_path/"h.yaml")


def test_the_bundled_regression_keeps_the_wind_step():
    config = yaml.safe_load((CONFIG_ROOT/"regression_wind_step_at_release.yaml").read_text())
    assert config["wind"]["onset"] == "release" and config["wind"]["speed_m_s"] > 0
