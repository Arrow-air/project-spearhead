"""The PT1.5 profile the Flight Deck flies, and the November profile kept for earlier setups."""

import hashlib
from dataclasses import replace

import numpy as np
import pytest
import yaml

from spearhead.aero import aero_model
from spearhead.aircraft import (AIRCRAFT_CONFIGS, DEFAULT_AIRCRAFT, PT15_PROFILES, aircraft_summary, load_aircraft_config,
                                pusher_options)
from spearhead.controls import Control
from spearhead.gui.flight_setup import AIRCRAFT, FlightSetup
from spearhead.pusher import estimate_pusher
from spearhead.sitl.backend import load_setup

# aircraft_configs/pt15.yaml as merged in November 2026. Recordings and setups refer to it.
NOVEMBER_SHA256 = "0174f2499c12ccb849f2675438dee709ee5a03ef7dc046f240167821b6b93f7b"


def _load(setup, tmp_path):
    path = tmp_path / "setup.yaml"
    path.write_text(yaml.safe_dump(setup.config()))
    return load_setup(path)


def test_default_aircraft_is_the_december_configuration():
    params = load_aircraft_config(DEFAULT_AIRCRAFT)
    assert list(AIRCRAFT) == [DEFAULT_AIRCRAFT] == ["pt15_190kv"] and FlightSetup().aircraft == DEFAULT_AIRCRAFT
    lift, pusher = params.lift_system, params.pusher_system
    assert lift.motor["model"] == "MAD V8013 PRO 150KV" and lift.esc["model"].startswith("MAD AMPX 80A V2.0")
    assert lift.propeller["model"].startswith("MAD FLUXER PRO 26x7.8")
    assert pusher.motor["model"] == "HOBBYWING PLATINUM 5230SL 190KV" and pusher.motor["kv_rpm_per_v"] == 190
    assert "proxy" in pusher.propeller["model"] and pusher.performance_path.name == "PER3_20x12.dat"
    assert params.pusher_voltage_v == 44.4   # its own pack, not the lift battery
    assert params.mass == 24.0 and params.tail_increment is not None
    np.testing.assert_array_equal(params.cg_body_xyz, [-.04, 0, .065])
    np.testing.assert_array_equal(params.inertia, load_aircraft_config("pt15").inertia)
    summary = aircraft_summary(params)
    assert summary["tail_incidence_deg"] == -2 and summary["pusher_voltage_v"] == 44.4
    assert "estimate" in summary["description"] and "Not validated" in summary["description"]


def test_no_380kv_assumption_is_left_in_the_default_aircraft():
    text = (AIRCRAFT_CONFIGS / "pt15_190kv.yaml").read_text()
    assert "380" not in text and "0.4494" not in text
    assert set(pusher_options()) == {"hobbywing190"}


def test_pusher_envelope_keeps_a_full_pack_within_the_esc_rating():
    """Output limit: 80 A at 50.4 V in sea-level standard air, at every airspeed, without the model's current clamp."""
    system = load_aircraft_config(DEFAULT_AIRCRAFT).pusher_system
    free = replace(system, max_current_a=300., max_input_power_w=2e4, esc={**system.esc, "continuous_current_a": 300})

    def peak(limit):
        return max(estimate_pusher(replace(free, output_limit=limit), 50.4, 1, speed, 1.225)["current_a"]
                   for speed in np.arange(0, 30.5, .5))
    assert 78 < peak(system.output_limit) <= system.esc["continuous_current_a"] < peak(system.output_limit+.01)
    # Denser air is still bounded by the model's current limit, and says so.
    dense = estimate_pusher(system, 50.4, 1, 15, 1.39)
    assert dense["limited"] and dense["current_a"] == pytest.approx(80)
    assert max(estimate_pusher(system, 50.4, 1, speed, .7)["rpm"] for speed in (0, 15, 30)) < system.propeller["max_rpm"]


@pytest.mark.parametrize("aircraft,endpoint", [("pt15_190kv", 1851), ("pt15", 1450)])
def test_servo_endpoint_applies_the_output_limit_once(aircraft, endpoint, tmp_path):
    physics, mapping, manifest = _load(FlightSetup(aircraft, "hover20", "hold"), tmp_path)
    assert (mapping.pusher.minimum, mapping.pusher.maximum) == (1050, endpoint)
    system = physics.params.pusher_system
    pwm = [1500]*16
    for command in (1050, (1050+endpoint)//2, endpoint):
        pwm[2] = command
        duty = system.duty(mapping.control(pwm).throttle, 44.4)
        assert duty == pytest.approx((command-1050)/890, abs=1e-3)
    assert manifest["aircraft"]["id"] == aircraft


def test_november_profile_is_unchanged_and_never_substituted(tmp_path):
    assert hashlib.sha256((AIRCRAFT_CONFIGS / "pt15.yaml").read_bytes()).hexdigest() == NOVEMBER_SHA256
    assert "pt15" in PT15_PROFILES
    physics, _, manifest = _load(FlightSetup("pt15", "hover20", "hold"), tmp_path)
    assert physics.params.mass == 22 and physics.params.tail_increment is None
    assert manifest["aircraft"]["pusher_estimate"]["motor"]["kv_rpm_per_v"] == 380
    with pytest.raises(ValueError, match="pusher"):
        FlightSetup("pt15", pusher="hobbywing190").validate()


def test_tail_incidence_needs_its_database():
    with pytest.raises(ValueError, match="tail increments"):
        load_aircraft_config(DEFAULT_AIRCRAFT, aerodynamics="adb_v1_1")


def test_tail_increment_enters_the_aerodynamics_once():
    params = load_aircraft_config(DEFAULT_AIRCRAFT)
    v = np.array([22*np.cos(np.deg2rad(2)), 0, 22*np.sin(np.deg2rad(2))])
    args = (v, np.zeros(3), Control(0, 0, 0, 0))
    force, _, info = aero_model(*args, params)
    base, _, _ = aero_model(*args, replace(params, tail_increment=None))
    dcz = params.tail_increment.at(22., 2.)[0][1]
    assert force[2]-base[2] == pytest.approx(info["qbar"]*1.805*dcz, rel=1e-12)
