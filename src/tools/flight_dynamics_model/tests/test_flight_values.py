import math

import numpy as np
import pytest

from spearhead.gui.flight_values import VALUE_LABELS, numeric_flight_values, flight_values_status


def test_numeric_values_transform_body_velocity_and_preserve_motor_order():
    view = {'truth': {'state': [0, 0, -80, 10, 0, 0, 0, math.pi/6, -math.pi/2, .1, -.2, .3],
                      'true_airspeed_m_s': 10., 'control': {'throttle': .42}, 'pwm': [1500]*4+[1601, 1602, 1603, 1604]}}
    values = numeric_flight_values(view)
    assert values['airspeed'] == '10.00' and values['altitude'] == '80.00'
    assert values['climb'] == '5.00'  # positive upward; body w=0 is not earth-vertical speed
    assert values['heading'] == '270.0'
    view['truth']['state'][8] = math.radians(-.03)
    assert numeric_flight_values(view)['heading'] == '0.0'
    assert float(values['roll_rate']) == pytest.approx(5.7)
    assert float(values['pitch_rate']) == pytest.approx(-11.5)
    assert values['pusher'] == '42.0'
    assert [values[key] for key in ('lift_fr','lift_rr','lift_rl','lift_fl')] == ['1601','1604','1602','1603']


def test_missing_and_zero_signal_values_are_not_invented_measurements():
    assert set(numeric_flight_values({}).values()) == {'—'}
    assert list(numeric_flight_values({})) == list(VALUE_LABELS)
    row = {'state': [0]*12, 'control': {'throttle': 0}, 'pwm': [0]*8, 'true_airspeed_m_s': 0.}
    values = numeric_flight_values({'truth': row})
    assert values['pusher'] == '0.0' and values['airspeed'] == '0.00'
    assert values['lift_fr'] == '—'
    row['true_airspeed_m_s'] = float('nan')
    assert numeric_flight_values({'truth': row})['airspeed'] == '—'


def test_true_airspeed_is_never_replaced_by_groundspeed():
    # Older rows without the air-relative speed show a dash, not inertial speed.
    row = {'state': [0, 0, -50, 22, 1, 0, 0, 0, 0, 0, 0, 0], 'control': {}, 'pwm': []}
    assert numeric_flight_values({'truth': row})['airspeed'] == '—'
    row['true_airspeed_m_s'] = 18.25  # headwind: air-relative speed differs from groundspeed
    assert numeric_flight_values({'truth': row})['airspeed'] == '18.25'


def test_live_bootstrap_saved_and_stale_readings_have_distinct_status():
    assert flight_values_status({}) == ('WAITING FOR FLIGHT DATA', False)
    view = {'truth': {'hold': True}, 'active': True}
    assert flight_values_status(view) == ('STARTUP · AIRCRAFT HELD', False)
    view['truth']['hold'] = False
    assert flight_values_status(view) == ('LIVE', False)
    assert flight_values_status(dict(view, stale_truth=True))[1] is True
    assert flight_values_status(dict(view, stale_mavlink=True))[1] is True
    assert flight_values_status(dict(view, active=False)) == ('RECORDED · LAST SAMPLE', False)
    assert flight_values_status(dict(view, active=False, frozen=True)) == ('RECORDED · SELECTED SAMPLE', False)


def test_live_alerts_cover_coverage_pusher_battery_and_failure():
    import math
    from spearhead.gui.flight_values import live_alerts
    base = {"hold": False, "control": {"de": math.radians(-10)}, "control_coverage_exceeded": False}
    assert live_alerts(base) == [] and live_alerts(None) == [] and live_alerts({**base, "hold": True, "failure_active": True}) == []
    alerts = live_alerts({**base, "control": {"de": math.radians(-18)}, "failure_active": True,
                          "pusher": {"above_sustainable_current": True, "sustainable_current_a": 24},
                          "sensor": {"battery": {"voltage": 41.0, "current": 90}}})
    assert alerts == ["Failure injected", "Elevator beyond measured ±15° CFD data",
                      "Pusher above 24 A sustainable current", "Lift pack below 3.5 V/cell"]
    assert live_alerts({**base, "control_coverage_exceeded": True}) == ["Outside measured aerodynamic data"]


def test_new_values_use_air_relative_speed_battery_and_pusher_current():
    from spearhead.gui.flight_values import numeric_flight_values
    row = {"state": [0, 0, -20, 3, 0, 0, 0, 0, 0, 0, 0, 0], "true_airspeed_m_s": 8.0,
           "control": {"de": 0.1, "throttle": .5}, "pusher": {"current_a": 18.04},
           "sensor": {"battery": {"voltage": 46.53, "current": 83.2}}, "battery_consumed_mah": 1234.4,
           "wind_ned_m_s": [-3., -4., 0.], "pwm": []}
    values = numeric_flight_values({"truth": row})
    assert values["airspeed"] == "8.00" and values["pusher_current"] == "18.0"
    assert values["battery"] == "46.5 / 83" and values["battery_used"] == "1234" and values["wind"] == "5.0"
    assert values["elevator"] == "5.7"


def test_low_speed_forward_flight_flags_25_m_s_base_data():
    from spearhead.gui.flight_values import live_alerts
    row = {"hold": False, "control": {"de": 0.}, "true_airspeed_m_s": 14.}
    assert live_alerts(row) == ["Below 20 m/s: wing-body aero from 25 m/s data; 10–15 m/s CFD shows less lift"]
    assert live_alerts({**row, "true_airspeed_m_s": 1.}) == [] and live_alerts({**row, "true_airspeed_m_s": 22.}) == []


def test_pusher_current_alert_uses_the_configured_limit_only():
    from spearhead.gui.flight_values import live_alerts
    base = {"hold": False, "control": {}}
    assert live_alerts({**base, "pusher": {"above_sustainable_current": True, "sustainable_current_a": 80,
                                           "current_limit_label": "AMPX continuous rating (needs cooling)"}}) == [
        "Pusher above 80 A AMPX continuous rating (needs cooling)"]
    # No configured number in the row: no historical default is invented.
    assert live_alerts({**base, "pusher": {"above_sustainable_current": True}}) == ["Pusher above its sustainable current"]


def _speed_row(u, v, w, roll, pitch, yaw, tas=None):
    row = {"state": [0, 0, -50, u, v, w, math.radians(roll), math.radians(pitch), math.radians(yaw), 0, 0, 0]}
    if tas is not None:
        row["true_airspeed_m_s"] = tas
    return row


@pytest.mark.parametrize("case, row, expected", [
    # Zero wind, level, 22 m/s forward: all three agree.
    ("level", _speed_row(22, 0, 0, 0, 0, 0, tas=22), (22, 22, 22)),
    # Hovering in position in a 5 m/s wind: TAS 5, but ground and inertial speed zero (hover passes).
    ("hover in wind", _speed_row(0, 0, 0, 0, 0, 90, tas=5), (5, 0, 0)),
    # Climbing at 3 m/s while drifting 4 m/s north in a calm: groundspeed 4, inertial 5.
    ("climb", _speed_row(4, 0, -3, 0, 0, 0, tas=5), (5, 4, 5)),
    # Pitched 10° nose up with body w: the 3-D norm is not horizontal groundspeed.
    ("pitched", _speed_row(20, 0, 2, 0, 10, 45, tas=18), (18, None, None)),
    # Headwind and tailwind: same groundspeed, different TAS.
    ("headwind", _speed_row(17, 0, 0, 0, 0, 0, tas=22), (22, 17, 17)),
    ("tailwind", _speed_row(27, 0, 0, 0, 0, 180, tas=22), (22, 27, 27)),
    # Crosswind crab: groundspeed has both body components.
    ("crosswind", _speed_row(22, 3, 0, 0, 0, 0, tas=22), (22, math.hypot(22, 3), math.hypot(22, 3))),
    # Missing TAS stays missing; it is never filled with groundspeed.
    ("old recording", _speed_row(22, 0, 0, 0, 0, 0), (None, 22, 22)),
])
def test_speeds_are_named_for_what_they_measure(case, row, expected):
    from spearhead.gui.flight_values import earth_velocity, speed_values
    from spearhead.rotations import euler_body_to_ned
    values = speed_values(row)
    tas, ground, inertial = expected
    assert values["true_airspeed"] == (None if tas is None else pytest.approx(tas))
    ned = euler_body_to_ned(*row["state"][6:9]) @ np.array(row["state"][3:6])
    assert earth_velocity(row["state"]) == pytest.approx(tuple(ned), abs=1e-12)
    assert values["groundspeed"] == pytest.approx(math.hypot(ned[0], ned[1]) if ground is None else ground)
    assert values["inertial_speed"] == pytest.approx(np.linalg.norm(row["state"][3:6]) if inertial is None else inertial)
    if case == "pitched":
        assert values["groundspeed"] < values["inertial_speed"]       # w and pitch move speed out of the horizontal


def test_speeds_without_state_are_unavailable():
    from spearhead.gui.flight_values import speed_values
    assert speed_values(None) == {"true_airspeed": None, "groundspeed": None, "inertial_speed": None}
    assert speed_values({"state": [0]*6 + [float("nan")]*6, "true_airspeed_m_s": 0.})["true_airspeed"] == 0.


RUNNING = {"active": True, "status": "FREE FLIGHT", "run_id": "r", "mode": 5, "error": None,
           "truth": {"hold": False, "state": [0.]*12, "control": {}},
           "flight_setup": {"duration_s": 60.}, "stale_truth": True, "stale_mavlink": True}


def ended(age_s, **marker):
    return {"reason": "duration", "time_s": 101.2, "release_at_s": 41.2, "duration_s": 60., **marker, "age_s": age_s}


def lifecycle(view):
    from spearhead.gui.flight_values import flight_alerts, settle_view
    from spearhead.gui.fly_view import motion_state
    from spearhead.gui.sitl_page import session_state
    settled = settle_view(view)
    return session_state(settled), flight_alerts(settled)["critical"], motion_state(settled)


@pytest.mark.parametrize("flight_time", [59.94, 59.96, 59.98, 60.00, 60.3])
def test_elapsed_time_alone_never_excuses_a_silent_stream(flight_time):
    # The reviewer's case: active, 60 s planned, both streams silent near the end. Without the
    # runner's marker this is an outage, whatever the flight clock says.
    state, critical, motion = lifecycle({**RUNNING, "free_time_s": flight_time})
    assert state == ("STALE", "critical") and motion == "stale"
    assert critical == ["FDM connection stale", "MAVLink connection stale"]


@pytest.mark.parametrize("flight_time", [59.94, 59.96, 59.98, 60.00])
def test_runner_marker_is_the_evidence_of_a_planned_end(flight_time):
    from spearhead.gui.flight_values import flight_finishing, flight_values_status, settle_view
    view = {**RUNNING, "free_time_s": flight_time, "simulation_ended": ended(1.5)}
    settled = settle_view(view)
    assert flight_finishing(view) and settled["finishing"] and view["stale_truth"]   # snapshot untouched
    assert lifecycle(view) == (("FINISHING", "warn"), [], "recorded")
    assert flight_values_status(settled) == ("FLIGHT COMPLETE · SAVING", False)


def test_normal_planned_completion_goes_finishing_then_finished():
    from spearhead.gui.sitl_page import session_state
    from spearhead.gui.flight_values import settle_view
    # Streams still flowing when the marker appears: finishing at once, no stale interval.
    assert lifecycle({**RUNNING, "stale_truth": False, "stale_mavlink": False, "free_time_s": 60.,
                      "simulation_ended": ended(0.)})[0] == ("FINISHING", "warn")
    assert lifecycle({**RUNNING, "free_time_s": 60., "simulation_ended": ended(4.)})[:2] == (("FINISHING", "warn"), [])
    finished = {**RUNNING, "active": False, "status": "PASSED", "stale_truth": False, "stale_mavlink": False,
                "simulation_ended": ended(5.)}
    assert session_state(settle_view(finished), seen_active=True) == ("FINISHED · PASSED", "idle")


def test_extended_finalization_is_exposed_after_the_limit():
    from spearhead.gui.flight_values import FINALIZING_LIMIT_S
    within = lifecycle({**RUNNING, "free_time_s": 60., "simulation_ended": ended(FINALIZING_LIMIT_S)})
    assert within[:2] == (("FINISHING", "warn"), [])
    state, critical, motion = lifecycle({**RUNNING, "free_time_s": 60., "simulation_ended": ended(FINALIZING_LIMIT_S+1)})
    assert state == ("STALE", "critical") and motion == "stale"
    assert critical == ["FDM connection stale", "MAVLink connection stale", "Recording not finished 31 s after the planned end"]


def test_runner_failure_during_finalization_is_shown_as_failed():
    from spearhead.gui.flight_values import flight_finishing
    # The runner exits with an error after its marker: the error wins, while active or not.
    failing = {**RUNNING, "error": "RuntimeError('Physics log did not close cleanly')", "status": "ERROR",
               "free_time_s": 60., "simulation_ended": ended(2.)}
    assert not flight_finishing(failing) and lifecycle(failing)[0] == ("FAILED", "critical")
    assert lifecycle({**failing, "active": False})[0] == ("FAILED", "critical")
    # A report that failed without an exception is a finished, not-passed flight.
    from spearhead.gui.sitl_page import session_state
    assert session_state({**RUNNING, "active": False, "status": "FAILED", "simulation_ended": ended(3.)},
                         seen_active=True) == ("FINISHED · NOT PASSED", "idle")


def test_user_stop_keeps_its_own_state():
    from spearhead.gui.flight_values import flight_finishing, settle_view
    from spearhead.gui.sitl_page import session_state
    stopping = {**RUNNING, "status": "STOPPED", "free_time_s": 15.}
    assert session_state(settle_view(stopping)) == ("STOPPING", "warn")
    # A Stop pressed at the very end, even with a marker, is still a stop.
    assert not flight_finishing({**stopping, "free_time_s": 60., "simulation_ended": ended(1.)})
    assert session_state(settle_view({**stopping, "simulation_ended": ended(1.)})) == ("STOPPING", "warn")
    assert session_state({**stopping, "active": False}, seen_active=True) == ("FINISHED · STOPPED", "idle")


def test_genuine_outage_near_the_planned_end_is_not_masked():
    # The FDM stops at 59.99 s; the runner never reaches its break, so it writes no marker
    # and eventually fails on its wall-clock deadline, which the page then shows.
    assert lifecycle({**RUNNING, "free_time_s": 59.99, "stale_mavlink": False})[:2] == (
        ("STALE", "critical"), ["FDM connection stale"])
    assert lifecycle({**RUNNING, "free_time_s": 59.99, "status": "ERROR",
                      "error": "TimeoutError('Quad hover wall-clock deadline exceeded')"})[0] == ("FAILED", "critical")


def test_mid_flight_stale_is_unchanged():
    assert lifecycle({**RUNNING, "free_time_s": 30.})[:2] == (
        ("STALE", "critical"), ["FDM connection stale", "MAVLink connection stale"])


def test_observer_reads_the_runner_marker(tmp_path):
    import json
    from spearhead.gui.sitl_session import RunObserver
    from spearhead.sitl.lifecycle import SIMULATION_ENDED, mark_simulation_ended
    observer = RunObserver(tmp_path)
    observer.poll()
    assert observer.snapshot(active=True)["simulation_ended"] is None
    (tmp_path / SIMULATION_ENDED).write_text("{")          # a partial write is ignored and retried
    observer.poll()
    assert observer.snapshot(active=True)["simulation_ended"] is None
    mark_simulation_ended(tmp_path, reason="duration", time_s=101.2, release_at_s=41.2, duration_s=60.)
    assert not (tmp_path / (SIMULATION_ENDED + ".tmp")).exists()
    assert json.loads((tmp_path / SIMULATION_ENDED).read_text())["reason"] == "duration"
    observer.poll()
    marker = observer.snapshot(active=True)["simulation_ended"]
    assert marker["reason"] == "duration" and marker["duration_s"] == 60. and 0 <= marker["age_s"] < 5


def test_every_runner_marks_its_planned_end_once_before_closing_the_log():
    import inspect
    from spearhead.sitl import flight, ground_flight, quad
    for module in (flight, quad, ground_flight):
        source = inspect.getsource(module.run)
        assert source.count("mark_simulation_ended(") == 1, module.__name__
        # Directly after the flight loop's normal exit, before the physics log is closed.
        before, after = source.split("mark_simulation_ended(")
        assert before.rstrip().splitlines()[-1].strip().startswith("raise TimeoutError")
        assert "stop.set()" in "\n".join(after.splitlines()[:3])


def test_startup_before_the_first_heartbeat_is_starting_not_stale():
    from spearhead.gui.flight_values import flight_alerts, settle_view
    from spearhead.gui.sitl_page import session_state
    held = {"active": True, "status": "BOOTSTRAP HOLD", "run_id": "r", "truth": {"hold": True, "state": [0.]*12},
            "mode": None, "stale_truth": False, "stale_mavlink": True, "free_time_s": None}
    settled = settle_view(held)
    assert settled["awaiting_firmware"] and flight_alerts(settled)["critical"] == []
    assert session_state(settled) == ("HELD", "warn")
    # Once the firmware has spoken, its silence is reported again.
    spoken = settle_view({**held, "mode": 17})
    assert flight_alerts(spoken)["critical"] == ["MAVLink connection stale"] and session_state(spoken) == ("STALE", "critical")
    # The FDM stream is never excused during startup.
    assert flight_alerts(settle_view({**held, "stale_truth": True}))["critical"] == ["FDM connection stale"]
