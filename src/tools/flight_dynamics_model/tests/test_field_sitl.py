"""The opt-in closed-loop field profile stays isolated from presets and runners. No firmware is started."""
import math
from types import SimpleNamespace

import pytest
import yaml

from spearhead.aircraft import load_aircraft_config
from spearhead.sitl import field_test
from spearhead.sitl.backend import CONFIG_ROOT, load_setup


def test_field_profile_is_isolated():
    path = CONFIG_ROOT/"field_test_log54.yaml"
    with pytest.raises(ValueError):
        load_setup(path)
    params, mapping, wind, config, recorded = field_test.load_field_setup()
    assert params.aircraft_id == "pt15_inonu" and params.lift_voltages_v == (44.,)*4
    assert wind.calm and mapping.pusher.maximum == config["servo3_max_us"] == 1940
    values = field_test.firmware_parameters(config, recorded)
    assert values["Q_A_RAT_RLL_P"] == .25 and values["ARSPD_USE"] == 0 and values["Q_M_PWM_MAX"] == 2000
    private = ("ARSPD_DEVID", "COMPASS", "FENCE", "AHRS_ORIGIN", "SERIAL", "SYSID", "INS_ACC_ID", "INS_GYR_ID", "INS_ACCOFFS", "INS_GYROFFS")
    assert not [k for k in recorded if k.startswith(private)]
    with pytest.raises(FileNotFoundError):
        load_aircraft_config("pt15_inonu")


def test_field_pilot_sequence():
    assert field_test.pilot(1., 16.) == (field_test.QSTABILIZE, None)
    assert field_test.pilot(5., 16.) == (field_test.QHOVER, 1500)
    assert field_test.pilot(10.5, 16.) == (field_test.FBWA, 1500)
    assert field_test.pilot(12., 16.) == (field_test.FBWA, 2000)
    assert field_test.pilot(26., 16.) == (field_test.QHOVER, 1500)


def test_only_known_settings_are_accepted(tmp_path):
    text = (CONFIG_ROOT/"field_test_log54.yaml").read_text()
    names = CONFIG_ROOT/"field_test_log54_parameters.json"
    for old, new in (("mass_kg: 24", "mass_kg: 24\nextra: 1"), ("lift_voltage_v: 44.0", "lift_voltage_v: 60"),
                     ("servo3_max_us: 1940", "servo3_max_us: 2000"), ("altitude_m: 80", "altitude_m: 5")):
        assert old in text
        path = tmp_path/"case.yaml"
        path.write_text(text.replace(old, new).replace("field_test_log54_parameters.json", str(names)))
        with pytest.raises(ValueError):
            field_test.load_field_setup(path)


def variant(tmp_path, **change):
    config = yaml.safe_load((CONFIG_ROOT/"field_test_log54.yaml").read_text())
    config.update(change, parameters=str(CONFIG_ROOT/config["parameters"]))
    path = tmp_path/"variant.yaml"
    path.write_text(yaml.safe_dump(config))
    return path


def test_recorded_aileron_reversal_only_flips_the_ailerons(tmp_path):
    pwm = [1700, 1600, 1500, 1550, 1500, 1500, 1500, 1500]
    correct = field_test.load_field_setup()[1].control(pwm)
    reversed_ = field_test.load_field_setup(variant(tmp_path, aileron_reversed=True))[1].control(pwm)
    assert correct.da > 0 and reversed_.da == -correct.da
    assert (reversed_.de, reversed_.dr, reversed_.throttle) == (correct.de, correct.dr, correct.throttle)


def test_mission_is_relative_and_validated(tmp_path):
    mission = {"forward_m": 300, "right_m": 310, "radius_m": 200, "altitude_m": 60}
    settings = field_test.load_field_setup(variant(tmp_path, mission=mission))[3]
    upload = field_test.LoiterMission(settings["mission"])
    command, _, radius, latitude, longitude, altitude = upload.items[2]
    home = field_test.SITL_HOME
    assert (command, radius, altitude) == (18, 200, 60)
    assert math.radians(latitude-home[0])*6378137 == pytest.approx(300)
    assert math.radians(longitude-home[1])*6378137*math.cos(math.radians(home[0])) == pytest.approx(310)
    sent = []
    link = SimpleNamespace(target_system=1, target_component=1, mav=SimpleNamespace(
        mission_count_send=lambda *a: sent.append(("count", a[2])), mission_item_int_send=lambda *a: sent.append(("item", a[2]))))
    upload.update(link, SimpleNamespace(get_type=lambda: "MISSION_REQUEST_INT", seq=2), 30.)
    assert sent == [("count", 3), ("item", 2)] and not upload.accepted
    with pytest.raises(RuntimeError):
        upload.update(link, SimpleNamespace(get_type=lambda: "MISSION_ACK", type=1), 31.)
    upload.update(link, SimpleNamespace(get_type=lambda: "MISSION_ACK", type=0), 31.)
    assert upload.accepted
    for bad in ({**mission, "radius_m": 0}, {**mission, "altitude_m": 500}, {"forward_m": 1}):
        with pytest.raises(ValueError):
            field_test.load_field_setup(variant(tmp_path, mission=bad))


def test_roll_stick_is_validated(tmp_path):
    stick = {"start_s": 58.8, "end_s": 64.3, "pwm_us": 2000}
    assert field_test.load_field_setup(variant(tmp_path, roll_stick=stick))[3]["roll_stick"] == stick
    for bad in ({**stick, "end_s": 1.}, {**stick, "pwm_us": 2500}, {"start_s": 1.}):
        with pytest.raises(ValueError):
            field_test.load_field_setup(variant(tmp_path, roll_stick=bad))
