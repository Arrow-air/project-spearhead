"""The selected atmosphere through a SITL setup: configuration, FDM, records and isolation."""

import json

import numpy as np
import pytest
import yaml

from spearhead.atmosphere import MODEL_VERSION, Atmosphere
from spearhead.gui.flight_setup import ATMOSPHERES, FlightSetup
from spearhead.sitl.backend import SITE_RHO, Session, load_setup
from spearhead.sitl.warmup import _packet, _pwm


def _load(tmp_path, **setup):
    path = tmp_path/f"{len(list(tmp_path.iterdir()))}.yaml"
    path.write_text(yaml.safe_dump(FlightSetup(**{"initial_point": "hover20", "maneuver": "hold", **setup}).config()))
    return load_setup(path)


def _fly(session, frames=60):
    session.release()
    rows = []
    for frame in range(frames):
        session.process(_packet(frame, _pwm(session.mapping, frame)), ("127.0.0.1", 9002))
        rows.append(json.loads(json.dumps(session.last_record, allow_nan=False)))
    return rows


@pytest.mark.parametrize("name", [key for key in ATMOSPHERES if key != "custom"])
def test_preset_reaches_physics_and_manifest(name, tmp_path):
    setup = FlightSetup(initial_point="hover80", maneuver="hold", altitude_m=80, atmosphere=name)
    physics, _, manifest = _load(tmp_path, initial_point="hover80", altitude_m=80, atmosphere=name)
    assert physics.params.atmosphere == setup.air
    record = manifest["atmosphere"]
    assert record["model_version"] == MODEL_VERSION and record["elevation_m"] == setup.elevation_m
    assert record["home_lat_lon_elevation_m"][2] == setup.elevation_m
    assert record["initial"]["altitude_amsl_m"] == setup.elevation_m+80
    assert record["initial"]["density_kg_m3"] == setup.air.density(80.)
    aircraft = manifest["aircraft"]
    assert aircraft["id"] == "pt15_190kv" and aircraft["mass_kg"] == 24 and aircraft["tail_incidence_deg"] == -2
    assert aircraft["pusher_estimate"]["output_limit"] == .9 and aircraft["aero_reference_rho_kg_m3"] == 1.092
    # Balanced where the flight starts, not at a fixed site density.
    from spearhead.controls import Control
    from spearhead.dynamics import dynamics
    trim = Control(**manifest["trim_control"])
    np.testing.assert_allclose(dynamics(0, physics.state, physics.params, trim)[3:], 0, atol=1e-6)


def test_ground_start_uses_the_airfield_not_the_takeoff_target(tmp_path):
    physics, _, manifest = _load(tmp_path, initial_point="ground", maneuver="takeoff_hover_land", altitude_m=20, atmosphere="high_altitude")
    record = manifest["atmosphere"]
    assert record["requested_height_agl_m"] == 20 and 0 < record["initial_height_agl_m"] < 1
    assert record["initial"]["altitude_amsl_m"] == pytest.approx(2000+record["initial_height_agl_m"])


def test_density_is_recorded_and_follows_the_height(tmp_path):
    physics, mapping, _ = _load(tmp_path, atmosphere="ankara_hot")
    rows = _fly(Session(physics, mapping), 200)
    air = Atmosphere(1125., 35.)
    for row in rows:
        assert row["air_density_kg_m3"] == air.density(-row["state"][2])
        assert row["equivalent_airspeed_m_s"] == pytest.approx(row["true_airspeed_m_s"]*(row["air_density_kg_m3"]/1.225)**.5)
        assert row["tail_increment_coverage"][0] in ("held", "matched", "interpolated")
    assert len({row["air_density_kg_m3"] for row in rows}) > 100
    assert {"rpm", "duty", "limited"} <= set(rows[-1]["pusher"])


def test_simultaneous_flights_in_different_air_are_isolated(tmp_path):
    def session(name):
        physics, mapping, _ = _load(tmp_path, atmosphere=name)
        return Session(physics, mapping)
    alone = {name: _fly(session(name), 80) for name in ("sea_level", "high_altitude")}
    pair = {name: session(name) for name in alone}
    for s in pair.values():
        s.release()
    for frame in range(80):
        for name, s in pair.items():
            s.process(_packet(frame, _pwm(s.mapping, frame)), ("127.0.0.1", 9002))
            assert s.last_record["state"] == alone[name][frame]["state"]
    assert alone["sea_level"][-1]["state"] != alone["high_altitude"][-1]["state"]


def test_setup_without_a_named_atmosphere_records_the_profile_default(tmp_path):
    config = FlightSetup(maneuver="hold").config()
    del config["atmosphere"]
    path = tmp_path/"setup.yaml"
    path.write_text(yaml.safe_dump(config))
    _, _, manifest = load_setup(path)
    assert manifest["config"]["atmosphere"] == {"elevation_m": 1125., "temperature_c": "isa"}


def test_earlier_aircraft_keeps_one_density_and_refuses_an_atmosphere(tmp_path):
    physics, _, manifest = _load(tmp_path, aircraft="pt15")
    assert physics.params.atmosphere is None and physics.params.rho == SITE_RHO == 1.021
    assert "atmosphere" not in manifest and "atmosphere" not in manifest["config"] and "atmosphere" not in manifest["aircraft"]
    config = FlightSetup("pt15", "hover20", "hold").config()
    config["atmosphere"] = {"elevation_m": 0., "temperature_c": "isa"}
    path = tmp_path/"bad.yaml"
    path.write_text(yaml.safe_dump(config))
    with pytest.raises(ValueError, match="one air density only"):
        load_setup(path)
    with pytest.raises(ValueError, match="no selectable atmosphere"):
        FlightSetup("pt15", atmosphere="sea_level").validate()


@pytest.mark.parametrize("changes,message", [
    ({"atmosphere": "mars"}, "supported atmosphere"), ({"atmosphere": "custom"}, "elevation"),
    ({"atmosphere": "custom", "elevation_m": 3500.}, "0–3000"), ({"atmosphere": "custom", "elevation_m": 100., "airfield_temperature_c": 60.}, "−20 to 45"),
    ({"atmosphere": "custom", "elevation_m": float("nan")}, "elevation"), ({"atmosphere": "ankara", "elevation_m": 900.}, "Select Custom"),
    ({"atmosphere": "ankara_hot", "elevation_m": 1125.}, "Select Custom")])
def test_unsupported_air_is_refused_with_its_reason(changes, message):
    with pytest.raises(ValueError, match=message):
        FlightSetup(**changes).validate()


def test_setup_round_trips_and_is_immutable():
    from dataclasses import FrozenInstanceError
    setup = FlightSetup(atmosphere="custom", elevation_m=640., airfield_temperature_c=-5.)
    assert FlightSetup(**json.loads(json.dumps(setup.as_dict()))) == setup
    with pytest.raises(FrozenInstanceError):
        setup.elevation_m = 0.
    assert FlightSetup().atmosphere == "ankara" and FlightSetup().elevation_m == 1125


@pytest.mark.parametrize("saved,kept", [
    ({"aircraft": "pt15_190kv", "initial_point": "hover20", "maneuver": "hold", "altitude_m": 20}, False),   # no atmosphere recorded
    ({"aircraft": "pt15", "initial_point": "hover20", "maneuver": "hold", "altitude_m": 20, "pusher": "hobbywing"}, True)])
def test_missing_atmosphere_is_never_filled_in(saved, kept, tmp_path):
    from spearhead.gui.sitl_session import RunObserver
    from spearhead.recording_analysis import _recording_info
    run = tmp_path/"run"
    run.mkdir()
    (run/"manifest.json").write_text(json.dumps({"config": {}, "aircraft": {"id": saved["aircraft"]}}))
    (tmp_path/"run.session.json").write_text(json.dumps({"flight_setup": saved}))
    observer = RunObserver(run)
    observer.poll()
    assert (observer.flight_setup is not None) == kept
    assert not kept or observer.flight_setup["atmosphere"] is None and observer.flight_setup["elevation_m"] is None
    assert _recording_info(run, {})["air"] is None


def test_new_altitudes_and_temperatures_compile_nothing(tmp_path):
    from spearhead import _jit
    if _jit.MODE != "compiled":
        pytest.skip("interpreted kernels")

    def total():
        return sum(entry["compiled"]+entry["cache_hits"] for entry in _jit.compilation_report().values())
    for setup in ({}, {"initial_point": "trim22", "speed_m_s": 22, "altitude_m": 100}):
        physics, mapping, _ = _load(tmp_path, **setup)
        _fly(Session(physics, mapping), 210)
    before = total()
    for elevation, temperature in ((0., -20.), (1700., 12.5), (3000., 45.)):
        for setup in ({}, {"initial_point": "trim22", "speed_m_s": 22, "altitude_m": 100}):
            physics, mapping, _ = _load(tmp_path, atmosphere="custom", elevation_m=elevation, airfield_temperature_c=temperature, **setup)
            _fly(Session(physics, mapping), 210)
    assert total() == before


def test_static_margin_labels_match_the_model():
    from spearhead.cg_card import cg_card
    from spearhead.gui.flight_setup import TRANSITION_CG_X, TRANSITION_CG_Z
    from spearhead.gui.plan_view import cg_case
    for key, x in TRANSITION_CG_X.items():
        margin = 100*cg_card("pt15_190kv", x, TRANSITION_CG_Z)["static_margin_22"]
        assert cg_case(key)["static_margin_pct"] == pytest.approx(margin, abs=.5)
