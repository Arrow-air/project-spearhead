"""Flight Deck shows recorded air-relative values (wind removed), never inertial speed as TAS."""

import json
import math

import numpy as np
import pytest

from spearhead.gui.flight_values import air_value, flight_alerts, numeric_flight_values
from spearhead.gui.sitl_page import sitl_figures
from spearhead.gui.sitl_session import RunObserver
from spearhead.rotations import euler_body_to_ned


def recorded_row(t, body_velocity, wind_ned, attitude=(0., 0., 0.)):
    """A truth row as the SITL backend writes it: inertial body velocity plus air-relative fields."""
    state = [0., 0., -50., *body_velocity, *attitude, 0., 0., 0.]
    v_air = np.asarray(body_velocity, float)
    if wind_ned is not None:
        v_air = v_air - euler_body_to_ned(*attitude).T @ np.asarray(wind_ned, float)
    speed = float(np.linalg.norm(v_air))
    return {"time_s": t, "hold": False, "state": state, "pwm": [1500]*8,
            "control": {"de": 0., "da": 0., "dr": 0., "throttle": .5},
            "true_airspeed_m_s": speed,
            "alpha_deg": float(np.degrees(np.arctan2(v_air[2], v_air[0]))),
            "beta_deg": float(np.degrees(np.arcsin(np.clip(v_air[1]/max(speed, 1e-12), -1, 1)))),
            "wind_ned_m_s": None if wind_ned is None else list(wind_ned)}


CASES = {
    # name: (inertial body velocity, wind NED (blowing toward), expected TAS)
    "zero wind": ((22., 0., 1.), None, math.hypot(22, 1)),
    "headwind": ((17., 0., 0.), (-5., 0., 0.), 22.),
    "tailwind": ((27., 0., 0.), (5., 0., 0.), 22.),
    "crosswind": ((22., 0., 0.), (0., 4., 0.), math.hypot(22, 4)),
    "stationary in wind": ((0., 0., 0.), (-6., 0., 0.), 6.),
}


@pytest.mark.parametrize("name", CASES)
def test_instruments_and_plots_use_recorded_air_relative_values(name):
    velocity, wind, expected_tas = CASES[name]
    row = recorded_row(1., velocity, wind)
    assert row["true_airspeed_m_s"] == pytest.approx(expected_tas)
    values = numeric_flight_values({"truth": row})
    assert float(values["airspeed"]) == pytest.approx(expected_tas, abs=.006)
    figures = sitl_figures({"history": [row], "manifest": {"trim_control": {"de": 0}}})
    tas_trace = figures["Energy"].data[0]
    assert tas_trace.name == "True airspeed · m/s" and tas_trace.y[0] == pytest.approx(expected_tas)
    assert figures["Alpha"].data[0].y[0] == pytest.approx(row["alpha_deg"])
    assert figures["Yaw / sideslip"].data[1].y[0] == pytest.approx(row["beta_deg"])
    inertial = math.sqrt(sum(v*v for v in velocity))
    if wind is not None and abs(inertial - expected_tas) > .1:
        assert tas_trace.y[0] != pytest.approx(inertial)


def test_stationary_aircraft_in_wind_has_airspeed_alpha_and_sideslip():
    # Nose north, wind from the east (blowing west): the air arrives from the right.
    row = recorded_row(1., (0., 0., 0.), (0., -6., 0.))
    assert row["true_airspeed_m_s"] == pytest.approx(6.)
    assert row["beta_deg"] == pytest.approx(90.)
    figures = sitl_figures({"history": [row], "manifest": {"trim_control": {"de": 0}}})
    assert figures["Energy"].data[0].y[0] == pytest.approx(6.)
    assert figures["Yaw / sideslip"].data[1].y[0] == pytest.approx(90.)


def test_zero_airspeed_is_a_value_and_hides_alpha_below_one_metre_per_second():
    row = recorded_row(1., (0., 0., 0.), None)
    assert row["true_airspeed_m_s"] == 0.
    assert numeric_flight_values({"truth": row})["airspeed"] == "0.00"
    figures = sitl_figures({"history": [row], "manifest": {"trim_control": {"de": 0}}})
    assert figures["Energy"].data[0].y[0] == 0.
    assert figures["Alpha"].data[0].y[0] is None
    # The low-speed policy uses true airspeed: 0.5 m/s of TAS hides alpha even at 5 m/s groundspeed.
    slow_air = recorded_row(1., (5., 0., 0.), (4.5, 0., 0.))
    figures = sitl_figures({"history": [slow_air], "manifest": {"trim_control": {"de": 0}}})
    assert figures["Alpha"].data[0].y[0] is None


def test_missing_air_values_leave_gaps_and_dashes():
    no_tas = recorded_row(1., (22., 0., 0.), None)
    del no_tas["true_airspeed_m_s"]
    no_alpha = recorded_row(2., (22., 0., 0.), None)
    no_alpha["alpha_deg"] = None
    figures = sitl_figures({"history": [no_tas, no_alpha], "manifest": {"trim_control": {"de": 0}}})
    assert figures["Energy"].data[0].y == (None, pytest.approx(22.))
    assert figures["Alpha"].data[0].y == (None, None)
    assert numeric_flight_values({"truth": no_tas})["airspeed"] == "—"
    assert air_value({"air": (float("nan"), None, 1.)}, 0) is None
    assert air_value({"air": (float("nan"), None, 1.)}, 2) == 1.


def test_old_recordings_without_air_values_show_gaps_not_inertial_speed(tmp_path):
    old = recorded_row(1., (22., 0., 3.), None)
    for key in ("true_airspeed_m_s", "alpha_deg", "beta_deg", "wind_ned_m_s"):
        del old[key]
    run = tmp_path / "old"
    run.mkdir()
    (run / "truth.jsonl").write_text(json.dumps(old) + "\n")
    observer = RunObserver(run)
    observer.poll()
    view = observer.snapshot()
    assert view["history"][0]["air"] == (None, None, None)
    figures = sitl_figures({**view, "manifest": {"trim_control": {"de": 0}}})
    assert figures["Energy"].data[0].y == (None,)
    assert figures["Alpha"].data[0].y == (None,)
    assert figures["Yaw / sideslip"].data[1].y == (None,)
    assert numeric_flight_values(view)["airspeed"] == "—"


def test_display_history_keeps_recorded_air_values(tmp_path):
    rows = [recorded_row(t, (17., 0., 0.), (-5., 0., 0.)) for t in (1., 1.1)]
    run = tmp_path / "run"
    run.mkdir()
    (run / "truth.jsonl").write_text("".join(json.dumps(r) + "\n" for r in rows))
    observer = RunObserver(run)
    observer.poll()
    history = observer.snapshot()["history"]
    assert [r["air"][0] for r in history] == pytest.approx([22., 22.])


def test_alerts_merge_overlapping_model_notes_but_keep_every_message():
    row = recorded_row(1., (15., 0., 0.), None)
    row.update(control={"de": math.radians(-18), "throttle": .9}, control_coverage_exceeded=True,
               control_coverage={"extrapolated_surfaces": ["elevator"]},
               pusher={"above_sustainable_current": True, "sustainable_current_a": 24}, failure_active=True)
    alerts = flight_alerts({"truth": row, "active": True, "stale_truth": True, "run_id": "r"})
    assert alerts["critical"] == ["FDM connection stale"]
    assert alerts["operational"] == ["Failure injected", "Pusher above 24 A sustainable current"]
    assert alerts["model"] == ["Elevator beyond measured ±15° CFD data",
                               "Below 20 m/s: wing-body aero from 25 m/s data; 10–15 m/s CFD shows less lift",
                               "Model uses estimates outside measured aerodynamic data",
                               "Control deflection extrapolated: elevator"]
    assert alerts["model_summary"] == ("Elevator beyond measured ±15° CFD data · extrapolated · "
                                       "Below 20 m/s: aerodynamics from 25 m/s data")
    recorded = flight_alerts({"truth": row, "active": False, "run_id": "r"})
    assert recorded["critical"] == [] and recorded["recorded"]
    quiet = flight_alerts({"truth": recorded_row(1., (22., 0., 0.), None), "active": True, "run_id": "r"})
    assert quiet == {"critical": [], "operational": [], "model": [], "model_summary": "", "recorded": False}
    starting = flight_alerts({"truth": None, "active": True, "stale_truth": True, "stale_mavlink": True, "run_id": "r"})
    assert starting["critical"] == []
