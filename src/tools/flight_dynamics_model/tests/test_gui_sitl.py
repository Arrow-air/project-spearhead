"""SITL display isolation, incremental logs and owned process lifecycle."""

import json
import math
from pathlib import Path

import pytest
import numpy as np

from spearhead.gui import sitl_session
from spearhead.gui.sitl_page import (sitl_figures, control_coverage_text, transition_result_text,
                                     arming_badge, startup_activity, flight_story, SimulationPace, transition_metrics)
from spearhead.gui.sitl_session import JsonlTail, RunObserver, SITLManager, body_attitude


def truth(t=1, hold=False):
    return {"time_s": t, "state": [0, 0, -100, 28, 0, 0, .01, -.02, 0, 0, 0, 0],
            "control": {"de": math.radians(-3), "da": 0., "dr": 0., "throttle": .3},
            "hold": hold, "pwm": [1500, 1801, 1254, 1495], "physics_rate_hz": 200,
            "alpha_deg": -.1, "beta_deg": 0, "control_coverage_exceeded": False}


def append(path, row):
    with path.open("a") as stream:
        stream.write(json.dumps(row)+"\n")


def test_tail_preserves_partial_utf8_records_and_rejects_truncation(tmp_path):
    path = tmp_path / "stream.jsonl"
    tail = JsonlTail(path)
    assert tail.read() == []
    encoded = '{"text":"β"}\n'.encode()
    split = encoded.index("β".encode())+1
    path.write_bytes(encoded[:split])
    assert tail.read() == []
    with path.open("ab") as stream:
        stream.write(encoded[split:])
    assert tail.read() == [{"text": "β"}]
    assert tail.read() == []
    path.write_bytes(b"")
    with pytest.raises(ValueError, match="truncated"):
        tail.read()


def test_observer_is_passive_bounded_and_snapshot_cannot_mutate_backend(tmp_path):
    for i in range(20):
        append(tmp_path / "truth.jsonl", truth(i*.05, hold=i < 5))
    observer = RunObserver(tmp_path, history_limit=3)
    observer.poll()
    before = (tmp_path / "truth.jsonl").read_bytes()
    one = observer.snapshot(active=True)
    assert len(one["history"]) == 3 and one["rows_seen"] == 20
    assert one["free_time_s"] == pytest.approx(.7)
    one["truth"]["state"][0] = 999
    for _ in range(5):
        observer.snapshot()
        observer.poll()
    assert observer.latest["state"][0] == 0
    assert observer.rows_seen == 20
    assert (tmp_path / "truth.jsonl").read_bytes() == before


def test_observer_distinguishes_telemetry_trim_stale_estimate_and_hold(tmp_path, monkeypatch):
    (tmp_path / "manifest.json").write_text(json.dumps({"parameter_overlay": {"PTCH_TRIM_DEG": -3}}))
    append(tmp_path / "truth.jsonl", truth(1, hold=True))
    append(tmp_path / "telemetry.jsonl", {"fdm_time_s": 1, "message": {
        "mavpackettype": "ATTITUDE", "roll": .1, "pitch": .2, "yaw": .3}})
    append(tmp_path / "telemetry.jsonl", {"fdm_time_s": 1, "message": {
        "mavpackettype": "HEARTBEAT", "base_mode": 128, "custom_mode": 5}})
    observer = RunObserver(tmp_path)
    observer.poll()
    snapshot = observer.snapshot(active=True)
    assert snapshot["status"] == "BOOTSTRAP HOLD" and snapshot["armed"]
    assert snapshot["estimate"]["pitch_deg"] == pytest.approx(math.degrees(.2)-3)
    append(tmp_path / "truth.jsonl", truth(4))
    observer.poll()
    snapshot = observer.snapshot(active=True)
    assert snapshot["status"] == "FREE FLIGHT" and snapshot["estimate"] is None
    assert snapshot["stale_mavlink"]
    monkeypatch.setattr(sitl_session.time, "monotonic", lambda: observer.last_truth_wall+3)
    assert observer.snapshot(active=True)["stale_truth"]


def test_finished_report_and_cancelled_run_are_distinct(tmp_path):
    append(tmp_path / "truth.jsonl", truth())
    (tmp_path / "report.json").write_text('{"passed":true}')
    observer = RunObserver(tmp_path)
    observer.poll()
    assert observer.snapshot()["status"] == "PASSED"
    assert observer.snapshot(stopped=True)["status"] == "STOPPED"
    observer.report["passed"] = False
    assert observer.snapshot()["status"] == "FAILED"


def test_wall_time_is_live_only_and_independent_of_simulation_clock(tmp_path, monkeypatch):
    monkeypatch.setattr(sitl_session.time, "monotonic", lambda: 100)
    observer = RunObserver(tmp_path)
    monkeypatch.setattr(sitl_session.time, "monotonic", lambda: 120)
    append(tmp_path / "truth.jsonl", truth(1, hold=True))
    observer.poll()
    live = observer.snapshot(active=True)
    assert live["wall_elapsed_s"] == 20 and live["time_s"] == 1
    assert live["truth_age_s"] == 0
    assert observer.snapshot()["wall_elapsed_s"] is None


@pytest.mark.parametrize("changes,title", [
    ({"truth": None}, "Preparing aircraft model"),
    ({"truth": None, "manifest": {"config": {}}}, "Starting flight engine"),
    ({"health": {"gps_fix": 1}}, "Acquiring GPS"),
    ({"health": {"gps_fix": 3, "ekf_ok": False}}, "Aligning navigation"),
    ({"health": {"gps_fix": 3, "ekf_ok": True}}, "Pre-arm checks"),
    ({"armed": True, "manifest": {"config": {"flight_regime": "hover"}}}, "Spooling lift motors"),
    ({"stale_truth": True}, "Waiting for simulator updates"),
])
def test_startup_feedback_follows_observed_state(changes, title):
    view = {"active": True, "truth": truth(20, hold=True), "wall_elapsed_s": 50,
            "free_time_s": None, "armed": False, **changes}
    activity = startup_activity(view)
    assert activity["title"] == title
    assert activity["elapsed_s"] == 50 and "estimate" in activity


@pytest.mark.parametrize("changes", [{"active": False}, {"free_time_s": 0}, {"error": "Failed"}])
def test_startup_feedback_stops_at_release_completion_or_failure(changes):
    assert startup_activity({"active": True, "free_time_s": None, **changes}) is None


def test_overdue_startup_does_not_show_a_zero_countdown():
    activity = startup_activity({"active": True, "truth": truth(60, hold=True), "wall_elapsed_s": 140})
    assert "Taking longer" in activity["estimate"]


def test_arming_badge_preserves_unknown_stale_and_recorded_states():
    assert arming_badge({}) == ("ARMING UNKNOWN", "unknown")
    assert arming_badge({"active": True, "armed": False}) == ("DISARMED", "disarmed")
    assert arming_badge({"active": True, "armed": True}) == ("ARMED", "armed")
    assert arming_badge({"active": True, "armed": True, "stale_mavlink": True}) == ("ARMED · STALE", "unknown")
    assert arming_badge({"armed": True, "run_id": "saved"}) == ("RECORDED · ARMED", "armed")


def test_flight_story_never_treats_handover_or_stopped_run_as_a_pass():
    view = {"active": True, "free_time_s": 20, "mode": 5, "truth": {"pwm": [1500]*8},
            "manifest": {"test_kind": "quad_transition", "parameter_overlay": {
                "Q_M_PWM_MIN": 1100, "Q_M_PWM_MAX": 1940, "Q_M_SPIN_ARM": .1}}}
    assert flight_story(view)[0] == "Transitioning to forward flight"
    view["truth"]["pwm"][4:] = [1184]*4
    title, detail, tone, step = flight_story(view)
    assert "lift motors at idle" in title
    assert "does not mean" in detail and tone == "neutral" and step == 1
    view.update(active=False, status="STOPPED", report={"passed": True})
    assert flight_story(view)[0] == "Flight stopped"


def test_flight_story_needs_measured_idle_parameters_and_fresh_telemetry():
    view = {"active": True, "free_time_s": 20, "mode": 5, "truth": {"pwm": [1100]*8},
            "manifest": {"test_kind": "quad_transition"}}
    assert flight_story(view)[0] == "Transitioning to forward flight"
    view["stale_mavlink"] = True
    assert flight_story(view)[0] == "Waiting for fresh flight data"
    view["error"] = "Firmware exited"
    assert flight_story(view)[0] == "Flight needs attention"


def test_recorded_interactive_completion_is_distinct_from_test_acceptance():
    view = {"active": False, "report": {"test_kind": "interactive_session", "passed": True}}
    assert flight_story(view)[0] == "Flight complete"
    view["report"] = {"test_kind": "quad_transition", "passed": False, "firmware_transition_done": True}
    assert flight_story(view)[0] == "Simulation checks failed"
    view["report"].update(passed=True, free_duration_s=60, longest_forward_without_lift_s=33.5)
    title, detail, tone, step = flight_story(view)
    assert title == "Simulation checks passed" and "33.5 s" in detail
    assert tone == "success" and step == 2


def test_simulation_pace_measures_wall_time_and_resets_between_runs():
    pace = SimulationPace()
    view = {"active": True, "run_id": "a", "time_s": 10}
    assert pace.update(view, 100) is None
    assert pace.update({**view, "time_s": 10.5}, 102) == .25
    assert pace.update({**view, "run_id": "b", "time_s": 0}, 103) is None
    assert pace.update({**view, "active": False}, 104) is None


def test_simulation_pace_reports_a_stalled_clock_without_guessing_progress():
    pace = SimulationPace()
    view = {"active": True, "run_id": "a", "time_s": 10}
    pace.update(view, 100)
    assert pace.update(view, 102) == 0
    assert pace.update({**view, "time_s": 12}, 103) == pytest.approx(2/3)


def test_plot_shows_only_fdm_attitude_and_actual_pwm():
    pytest.importorskip("plotly")
    estimate = body_attitude({"roll": .01, "pitch": .02, "yaw": 0}, -3)
    figures = sitl_figures({"history": [truth()], "estimates": [{"time_s": 1, **estimate}]})
    assert len(figures["Pitch"].data) == len(figures["Roll"].data) == 1
    assert figures["Pitch"].data[0].y[0] == pytest.approx(math.degrees(-.02))
    assert figures["PWM"].data[1].y[0] == 1801


def test_transition_plot_uses_forward_trim_instead_of_hover_neutral():
    pytest.importorskip("plotly")
    figures = sitl_figures({"history": [truth()], "manifest": {
        "trim_control": {"de": 0}, "forward_trim": {"control": {"de": math.radians(-8.2)}}}})
    assert figures["Elevator"].layout.shapes[0].y0 == pytest.approx(-8.2)


FREE_ROW = {"hold": False, "state": [0.]*3 + [21., 0., 0.] + [0.]*6, "true_airspeed_m_s": 19.}


def test_transition_summary_does_not_equate_firmware_handover_with_pass():
    text = transition_result_text({"passed": False, "firmware_transition_done": True,
                                  "longest_forward_without_lift_s": .135, "free_duration_s": 29.045,
                                  "final_true_airspeed_m_s": 19}, FREE_ROW)
    assert "FAILED" in text and "handover: yes" in text and "requires 10 s" in text
    assert "29.0 s" in text and "Final true airspeed: 19.00 m/s" in text
    old = transition_result_text({"passed": True, "final_true_airspeed_m_s": 21}, {**FREE_ROW, "true_airspeed_m_s": None})
    assert "Final inertial speed (true airspeed not recorded): 21.00 m/s" in old and "true airspeed:" not in old


@pytest.mark.parametrize("row, label", [
    (FREE_ROW, "Final true airspeed"),
    ({**FREE_ROW, "true_airspeed_m_s": 0.}, "Final true airspeed"),          # a recorded zero is a value
    ({**FREE_ROW, "true_airspeed_m_s": None}, "Final inertial speed (true airspeed not recorded)"),   # key present, no value
    ({k: v for k, v in FREE_ROW.items() if k != "true_airspeed_m_s"}, "Final inertial speed (true airspeed not recorded)"),
    ({**FREE_ROW, "hold": True}, "Final speed"),          # a held row was not analysed
    ({k: v for k, v in FREE_ROW.items() if k != "hold"}, "Final speed"),
    (None, "Final speed"),                                # incomplete recording: no final row
    ("not a row", "Final speed"),
])
def test_forward_transition_speed_is_named_by_the_quantity_the_analysis_used(row, label):
    from spearhead.gui.sitl_page import final_speed_label
    assert final_speed_label({"test_kind": "quad_transition"}, row) == label
    # The forward-to-hover analysis always uses inertial speed.
    assert final_speed_label({"test_kind": "back_transition"}, row) == "Final inertial speed"


@pytest.mark.parametrize("value", [None, float("nan"), float("inf"), "21", True])
def test_missing_report_values_are_unavailable_not_zero(value):
    forward = {"test_kind": "quad_transition", "passed": False, "final_true_airspeed_m_s": value,
               "free_duration_s": value, "longest_forward_without_lift_s": value}
    text = transition_result_text(forward, FREE_ROW)
    assert "Final true airspeed: unavailable" in text and "Free flight: unavailable" in text
    assert "without lift: unavailable (requires 10 s)" in text and "0.00" not in text and "0.0 s" not in text
    back = transition_result_text({"test_kind": "back_transition", "passed": False, "final_true_airspeed_m_s": value,
                                   "longest_hover_s": value, "final_pusher_fraction": value}, FREE_ROW)
    assert "Final inertial speed unavailable" in back and "Accepted hover: unavailable" in back and "Pusher unavailable" in back
    # Missing keys altogether, as in the analysis's "no released frames" report.
    empty = transition_result_text({"test_kind": "quad_transition", "passed": False, "reason": "No released physics frames"}, None)
    assert "Final speed: unavailable" in empty and empty.endswith("No released physics frames") and "0.0" not in empty


def test_measured_zero_report_values_stay_zero():
    text = transition_result_text({"test_kind": "back_transition", "passed": True, "longest_hover_s": 0,
                                   "final_true_airspeed_m_s": 0., "final_pusher_fraction": 0.}, FREE_ROW)
    assert "Accepted hover: 0.0 s" in text and "Final inertial speed 0.00 m/s" in text and "Pusher 0.0%" in text
    forward = transition_result_text({"passed": False, "final_true_airspeed_m_s": 0., "free_duration_s": 0.,
                                      "longest_forward_without_lift_s": 0.}, {**FREE_ROW, "true_airspeed_m_s": 0.})
    assert "Final true airspeed: 0.00 m/s" in forward and "Free flight: 0.0 s" in forward


def test_forward_to_hover_reports_inertial_speed_not_true_airspeed():
    from spearhead.gui.sitl_page import BACK_TRANSITION_ACCEPTANCE, FORWARD_TRANSITION_ACCEPTANCE
    # The report's historical key holds the inertial speed the analysis computed.
    text = transition_result_text({"test_kind": "back_transition", "passed": True, "longest_hover_s": 31.2,
                                   "final_true_airspeed_m_s": .4, "final_pusher_fraction": 0})
    assert "Final inertial speed 0.40 m/s" in text and "TAS" not in text and "airspeed" not in text
    assert "inertial speed ≤2 m/s" in BACK_TRANSITION_ACCEPTANCE and "TAS" not in BACK_TRANSITION_ACCEPTANCE
    assert "groundspeed" not in BACK_TRANSITION_ACCEPTANCE.lower()
    assert "20–30 m/s true airspeed" in FORWARD_TRANSITION_ACCEPTANCE


def test_back_transition_acceptance_math_uses_inertial_speed_in_wind(tmp_path):
    """Holding position in a 5 m/s wind passes the speed check; the TAS field is not consulted."""
    import json
    from spearhead.sitl import back_transition
    rows = []
    for i in range(0, 1301):
        t = i*.05
        rows.append({"time_s": t, "hold": False, "release_applied": True, "pwm": [1500, 1500, 1050, 1500, 1500, 1500, 1500, 1500],
                     "control": {"throttle": 0.}, "state": [0, 0, -50, 0, 0, .2, 0, 0, 0, 0, 0, 0],
                     "true_airspeed_m_s": 5.})
    path = tmp_path / "truth.jsonl"
    path.write_text("\n".join(json.dumps(r) for r in rows))
    result = back_transition.analyse_back_transition(path, 0., 60., 50., 19)
    speed_ok = result["final_inertial_speed_m_s"]
    assert speed_ok == pytest.approx(.2)                       # 3-D inertial magnitude, not the 5 m/s TAS


def test_coverage_readout_uses_recorded_surface_bounds_and_velocities():
    text = control_coverage_text({"control_data": {"beta_deg": 0, "coverage": {
        "elevator": {"deflection_deg": [-15, 15], "measured_velocities_m_s": [10, 15, 25]},
        "aileron": {"deflection_deg": [-30, 30], "measured_velocities_m_s": [25]}}}})
    assert "elevator -15…15° at 10/15/25 m/s" in text
    assert "aileron -30…30° at 25 m/s" in text and "depends on α and speed" in text


def test_recording_symlink_cannot_escape_root(tmp_path):
    root = tmp_path / "runs"
    root.mkdir()
    outside = tmp_path / "outside"
    outside.mkdir()
    (outside / "report.json").write_text('{"passed":true}')
    (root / "linked").symlink_to(outside, target_is_directory=True)
    manager = SITLManager(root=root)
    assert manager.completed_runs() == {}
    with pytest.raises(ValueError, match="Unknown"):
        manager.load_completed("linked")


def test_manager_rejects_unknown_scenario_and_wrong_firmware(tmp_path):
    manager = SITLManager(binary=tmp_path / "dev", root=tmp_path / "runs")
    with pytest.raises(ValueError, match="supported"):
        manager.start("shell command")
    manager.binary.write_bytes(b"ArduPlane V4.8.0-dev (a4d4ec06)\x00")
    with pytest.raises(ValueError, match="4.7.3"):
        manager.start("fbwa")
    assert manager.process is None
    assert not manager.root.exists()


def test_manager_owns_process_group_and_cannot_start_a_second_run(tmp_path, monkeypatch):
    calls = []
    class Process:
        pid = 987654
        returncode = None
        def poll(self):
            return self.returncode
        def wait(self, timeout):
            self.returncode = 130
            return self.returncode
    process = Process()
    def popen(command, **kwargs):
        calls.append((command, kwargs))
        return process
    signals = []
    monkeypatch.setattr(sitl_session, "verify_firmware", lambda path: {})
    monkeypatch.setattr(sitl_session.subprocess, "Popen", popen)
    monkeypatch.setattr(sitl_session.os, "killpg", lambda pid, sig: signals.append((pid, sig)))
    manager = SITLManager(root=tmp_path / "runs")
    directory = manager.start("plus")
    try:
        with pytest.raises(RuntimeError, match="already active"):
            manager.start("fbwa")
        command, kwargs = calls[0]
        assert command[1:4] == ["-m", "spearhead.sitl.flight", "fbwa"]
        assert command[-4:] == ["--perturb-roll", ".5", "--perturb-pitch", ".5"]
        assert kwargs["start_new_session"] is True and "shell" not in kwargs
        assert directory.parent == manager.root
    finally:
        # A corrupted optional recording label must not strand firmware.
        (manager.root / (directory.name+".session.json")).write_text("{")
        manager.stop()
    assert signals[0] == (process.pid, sitl_session.signal.SIGINT)
    assert not manager.worker.is_alive()
    assert manager.snapshot()["status"] == "STOPPED"


def test_recording_load_is_read_only_and_cannot_escape_log_root(tmp_path):
    directory = tmp_path / "saved"
    directory.mkdir()
    append(directory / "truth.jsonl", truth())
    (directory / "manifest.json").write_text(json.dumps({
        "config": {"firmware": "Plane-4.7.1", "aerodynamics": "tail_update_2026_10_07"},
        "parameter_overlay": {"PTCH_TRIM_DEG": 0}}))
    (directory / "report.json").write_text('{"passed":true}')
    manager = SITLManager(root=tmp_path)
    before = (directory / "truth.jsonl").read_bytes()
    manager.load_completed("saved")
    assert manager.snapshot()["status"] == "PASSED"
    assert manager.process is None
    assert (directory / "truth.jsonl").read_bytes() == before
    with pytest.raises(ValueError, match="Unknown"):
        manager.load_completed("../saved")
    (tmp_path / "saved.session.json").write_text('{"cancelled":true}')
    manager.load_completed("saved")
    assert manager.snapshot()["status"] == "STOPPED"


def test_quad_interactive_preset_uses_owned_quad_runner(tmp_path, monkeypatch):
    from types import SimpleNamespace
    calls = []
    process = SimpleNamespace(pid=987654, returncode=None, poll=lambda: None)
    monkeypatch.setattr(sitl_session, "verify_firmware", lambda path: {})
    monkeypatch.setattr(sitl_session.subprocess, "Popen", lambda command, **kwargs: calls.append((command, kwargs)) or process)
    monkeypatch.setattr(sitl_session.threading.Thread, "start", lambda self: None)
    manager = SITLManager(root=tmp_path / "runs")
    manager.start("quad_interactive")
    command, kwargs = calls[0]
    assert command[1:4] == ["-m", "spearhead.sitl.quad", "--binary"]
    assert command[-3:] == ["--interactive", "--duration", "600"]
    assert kwargs["start_new_session"] is True


def test_quad_controls_ready_and_interactive_completion_are_distinct_from_validation(tmp_path):
    append(tmp_path / "truth.jsonl", truth())
    (tmp_path / "manifest.json").write_text(json.dumps({"interactive": True, "requires_controls_ready": True}))
    observer = RunObserver(tmp_path); observer.poll()
    assert not observer.snapshot(active=True)["mode_controls_ready"]
    (tmp_path / "controls-ready.json").write_text('{"time_s": 1}')
    assert observer.snapshot(active=True)["mode_controls_ready"]
    (tmp_path / "report.json").write_text('{"passed":true,"test_kind":"interactive_session","validation_run":false}')
    observer.poll()
    assert observer.snapshot()["status"] == "COMPLETED"


def test_transition_extremes_survive_bounded_display_history(tmp_path):
    manifest = {'test_kind':'quad_transition','initial_state':[0,0,-80], 'parameter_overlay':{}}
    (tmp_path/'manifest.json').write_text(json.dumps(manifest))
    rows = []
    for t, pitch, altitude in [(1,18,80),(2,5,79),(12,-24,65),(30,1,80)]:
        row = truth(t)
        row['state'][7] = math.radians(pitch)
        row['state'][2] = -altitude
        rows.append(row)
    (tmp_path/'truth.jsonl').write_text(''.join(json.dumps(r)+'\n' for r in rows))
    observer = RunObserver(tmp_path,history_limit=1)
    observer.poll()
    view = observer.snapshot()
    assert len(view['history']) == 1
    metrics = transition_metrics(view)
    assert metrics['peak_abs_pitch_deg'] == pytest.approx(24)
    assert metrics['altitude_loss_m'] == 15
    assert metrics['hover_peak_abs_pitch_deg'] == pytest.approx(18)
    assert metrics['longest_forward_without_lift_s'] is None
    view['transient_metrics']['altitude_loss_m'] = 999
    assert observer.snapshot()['transient_metrics']['altitude_loss_m'] == 15


def test_diagnostic_plots_use_physical_units_and_hide_low_speed_alpha():
    row = truth()
    row['state'][3:6] = [20,0,2]
    row.update(true_airspeed_m_s=math.hypot(20, 2), alpha_deg=math.degrees(math.atan2(2,20)), beta_deg=0.)
    row['state'][10] = math.radians(-12)
    low = truth(2)
    low['state'][3:6] = [0,0,0]
    low.update(true_airspeed_m_s=0., alpha_deg=0., beta_deg=0.)
    figures = sitl_figures({'history':[row,low], 'manifest':{'trim_control':{'de':0},
        'control_model':{'assumed_travel_deg':{'elevator':20,'aileron':20,'rudder':20}}}})
    assert figures['Alpha'].data[0].y == pytest.approx([math.degrees(math.atan2(2,20)),None])
    assert figures['Pitch rate'].data[0].y[0] == pytest.approx(-12)
    assert figures['Pusher'].data[0].y[0] == 30
    assert sorted(s.y0 for s in figures['Surface travel'].layout.shapes if s.x0 != s.x1) == [-20,20]  # release marker is vertical



@pytest.mark.parametrize("firmware,opens", [("Plane-4.7.1", True), ("Plane-4.7.3", True), ("Plane-4.7.0", False)])
def test_recordings_from_supported_firmware_open(tmp_path, firmware, opens):
    directory = tmp_path / "saved"
    directory.mkdir()
    append(directory / "truth.jsonl", truth())
    (directory / "manifest.json").write_text(json.dumps({
        "config": {"firmware": firmware, "aerodynamics": "tail_update_2026_10_07"},
        "parameter_overlay": {"PTCH_TRIM_DEG": 0}}))
    (directory / "report.json").write_text('{"passed":true}')
    manager = SITLManager(root=tmp_path)
    if opens:
        manager.load_completed("saved")
    else:
        with pytest.raises(ValueError, match="Recording requires"):
            manager.load_completed("saved")


def test_snapshot_is_shared_per_change(tmp_path):
    manager = SITLManager(root=tmp_path)
    manager.cached = {**manager.cached, "history": [{"time_s": 1.0}], "status": "PASSED"}
    first, second = manager.snapshot(), manager.snapshot()
    assert first == second and first is not second            # own top-level dict per caller
    assert first["history"] is second["history"]              # nested data shared, not copied
    first["status"] = "changed by a caller"
    assert manager.snapshot()["status"] == "PASSED"
    manager.cached = {**manager.cached, "status": "FAILED"}
    assert manager.snapshot()["status"] == "FAILED"            # a new view is copied again
    trimmed = manager.snapshot(include_history=False)
    assert trimmed["estimates"] == () and trimmed["history"] == ({"time_s": 1.0},)


def test_opening_a_recording_waits_for_recording_cleanup(tmp_path):
    import threading
    manager = SITLManager(root=tmp_path)
    errors = []
    def open_recording():
        try:
            manager.load_completed("missing")
        except ValueError as exc:
            errors.append(str(exc))
    with manager.recordings_lock:  # Held by FlightPool.prune_recordings while it moves a run.
        opener = threading.Thread(target=open_recording)
        opener.start()
        opener.join(.3)
        assert opener.is_alive()
    opener.join(5)
    assert errors and "may have been removed" in errors[0]


def test_queued_start_error_reaches_the_page_snapshot(tmp_path):
    manager = SITLManager(root=tmp_path)
    manager.snapshot()
    manager.report_error("No such file or directory")
    view = manager.snapshot()
    assert view["error"] == "No such file or directory" and view["status"] == "ERROR"


def _finished_recording(root, name, aircraft="pt15"):
    directory = root / name
    directory.mkdir(parents=True)
    (directory / "manifest.json").write_text(json.dumps({"aircraft": {"id": aircraft}}))
    (directory / "report.json").write_text("{}")
    return directory


def test_recording_list_is_cached_and_labels_read_once(tmp_path, monkeypatch):
    from spearhead.gui import sitl_session
    calls = []
    real_label = sitl_session.recording_label
    monkeypatch.setattr(sitl_session, "recording_label", lambda key, directory: calls.append(key) or real_label(key, directory))
    manager = SITLManager(root=tmp_path)
    _finished_recording(tmp_path, "run-1")
    assert list(manager.completed_runs()) == ["run-1"]
    _finished_recording(tmp_path, "run-2")
    assert list(manager.completed_runs()) == ["run-1"]  # Within the cache window.
    manager.invalidate_recordings()
    assert sorted(manager.completed_runs()) == ["run-1", "run-2"]
    assert sorted(manager.completed_runs(max_age_s=0)) == ["run-1", "run-2"]
    assert sorted(calls) == ["run-1", "run-2"]  # Each manifest read once.


def test_recording_shows_its_own_firmware_and_model_versions():
    from spearhead.gui.sitl_page import recording_versions
    from spearhead.sitl import FIRMWARE_VERSION
    old = {"firmware": {"tag": "Plane-4.7.1"}, "config": {"firmware": "Plane-4.7.1"}, "fdm_commit": "562d2ca7f6dfd133"}
    assert recording_versions(old) == ("ArduPlane 4.7.1", "562d2ca")
    assert recording_versions({"config": {"firmware": "Plane-4.7.3"}, "fdm_commit": "unknown"}) == ("ArduPlane 4.7.3", "")
    assert recording_versions(None)[0] == f"ArduPlane {FIRMWARE_VERSION}"


def test_page_helpers_do_not_modify_the_shared_snapshot(tmp_path):
    from spearhead.gui.sitl_page import arming_badge, flight_story, startup_activity, transition_metrics
    directory = tmp_path / "saved"
    directory.mkdir()
    for t in range(1, 40):
        row = truth(t/10, hold=t < 5)
        row["state"][3:6] = [20, 0, 2]
        append(directory / "truth.jsonl", row)
    (directory / "manifest.json").write_text(json.dumps({
        "config": {"firmware": "Plane-4.7.3", "aerodynamics": "tail_update_2026_10_07"},
        "parameter_overlay": {"PTCH_TRIM_DEG": 0}, "trim_control": {"de": 0},
        "control_model": {"assumed_travel_deg": {"elevator": 20, "aileron": 20, "rudder": 20}}}))
    (directory / "report.json").write_text('{"passed":true}')
    manager = SITLManager(root=tmp_path)
    manager.load_completed("saved")
    for view in [manager.snapshot(), manager.snapshot(include_history=False)]:
        before = json.dumps(view, sort_keys=True, default=str)
        for helper in (arming_badge, startup_activity, flight_story, transition_metrics, sitl_figures):
            helper(view)
        assert json.dumps(view, sort_keys=True, default=str) == before


def test_observer_views_copy_row_lists_but_share_rows(tmp_path):
    from spearhead.gui.sitl_session import RunObserver
    directory = tmp_path / "live"
    directory.mkdir()
    for t in range(1, 4):
        append(directory / "truth.jsonl", truth(t/10, hold=False))
    observer = RunObserver(directory)
    observer.poll()
    first = observer.snapshot(active=True)
    append(directory / "truth.jsonl", truth(.4, hold=False))
    observer.poll()
    second = observer.snapshot(active=True)
    assert len(first["history"]) == 3 and len(second["history"]) == 4  # earlier views do not grow
    assert first["history"][0] is second["history"][0]                  # rows are shared
    assert first["truth"] is not second["truth"] and first["truth"] is not observer.latest


def test_shared_flight_rows_are_read_only_but_serialize_and_copy(tmp_path):
    import copy
    import pickle
    from spearhead.gui.sitl_session import FrozenRow, RunObserver
    directory = tmp_path / "live"
    directory.mkdir()
    for t in range(1, 4):
        append(directory / "truth.jsonl", truth(t/10, hold=False))
    observer = RunObserver(directory)
    observer.poll()
    view = observer.snapshot(active=True)
    row = view["history"][-1]
    assert isinstance(row, FrozenRow) and isinstance(row["control"], FrozenRow)
    for change in (lambda: row.__setitem__("time_s", 0), lambda: row.update(hold=True), lambda: row.pop("pwm"),
                   lambda: row["control"].__setitem__("de", 1), lambda: row["state"].__setitem__(0, 1),
                   lambda: view["history"].append(row)):
        with pytest.raises((TypeError, AttributeError)):
            change()
    assert json.loads(json.dumps(view["history"]))[-1]["time_s"] == pytest.approx(.3)
    assert copy.deepcopy(row) is row and pickle.loads(pickle.dumps(row)) == row
    editable = dict(row)  # a page that needs a changed row copies it
    editable["time_s"] = -1
    assert row["time_s"] == pytest.approx(.3)


def test_spectator_view_changes_never_reach_the_pilot(tmp_path):
    from spearhead.gui.session_pool import FlightPool, QueuedError
    from tests.test_fast_figure import FlyingManager
    from tests.test_session_pool import SETUP
    pool = FlightPool(shared=False, root=tmp_path, max_flights=1, manager_factory=FlyingManager)
    pilot, spectator = pool.session("pilot"), pool.session("spectator")
    pilot.start_configured(SETUP)
    with pytest.raises(QueuedError):
        spectator.start_configured(SETUP)
    pilot.manager.fly_to(1.0)
    watched = spectator.snapshot()
    assert watched["spectating"] and watched["directory"] == pilot.snapshot()["directory"]
    watched["status"] = "changed by the spectator page"
    watched["notifications"].append({"text": "spectator only"})
    own = pilot.snapshot()
    assert own["status"] == "FLYING" and not own["spectating"] and own["notifications"] == []


def test_passed_transition_story_and_hover_doublet_never_invent_zero():
    from spearhead.gui.sitl_page import doublet_result_text, flight_story
    finished = {"active": False, "status": "PASSED", "run_id": "r"}
    title, detail, *_ = flight_story({**finished, "report": {"test_kind": "quad_transition", "passed": True}})
    assert title == "Simulation checks passed" and detail.startswith("unavailable completed") and "0 s" not in detail
    _, detail, *_ = flight_story({**finished, "report": {"test_kind": "back_transition", "passed": True,
                                                          "free_duration_s": 60.01, "longest_hover_s": 0.}})
    assert detail == "60 s completed · 0.0 s met the hover checks."
    hover = doublet_result_text({"doublet_plan": {"regime": "hover"}, "pulses": [], "peak_rate_deg_s": []})
    assert "Final altitude offset unavailable" in hover and "Horizontal drift unavailable" in hover
    assert "Final altitude offset -0.25 m" in doublet_result_text({"doublet_plan": {"regime": "hover"},
                                                                     "final_altitude_offset_m": -.25})


def _models():
    from spearhead.aircraft import aircraft_summary, load_aircraft_config
    from spearhead.gui.sitl_page import AIRCRAFT
    models = {name: aircraft_summary(load_aircraft_config(name, aerodynamics="tail_update_2026_10_07")) for name in AIRCRAFT}
    # A second selectable configuration, so a change of selection can be exercised.
    return {**models, "other": {"id": "other", "label": "Other aircraft", "mass_kg": 30., "cg_body_xyz_m": [.1, 0., 0.]}}


@pytest.mark.parametrize("manifest", [
    {"config": {"firmware": "x"}},                       # aircraft key missing
    {"config": {"firmware": "x"}, "aircraft": {}},       # empty
    {"config": {"firmware": "x"}, "aircraft": None},     # null
    {"config": {"firmware": "x"}, "aircraft": "pt15"},   # not metadata
])
def test_recording_without_aircraft_metadata_never_inherits_the_selection(manifest):
    from spearhead.gui.fly_view import hardware_summary, viewer_config
    from spearhead.gui.sitl_page import aircraft_for_view
    models = _models()
    for selected in models:              # choosing another aircraft changes nothing
        for active in (False, True):
            data, source = aircraft_for_view({"run_id": "r", "active": active, "manifest": manifest}, models, selected)
            assert (data, source) == ({}, "unknown")
    assert hardware_summary(data)["status"] == "insufficient"          # never "match"
    config = viewer_config(data)
    assert config["cgKnown"] is False and config["cg"] == [0., 0., 0.]  # neutral geometry, CG not claimed


def test_recording_uses_only_its_own_aircraft_metadata():
    from spearhead.gui.fly_view import hardware_summary, viewer_config
    from spearhead.gui.sitl_page import aircraft_for_view
    models = _models()
    recorded = {**models["pt15_190kv"], "label": "PT1.5 as recorded", "cg_body_xyz_m": [.01, 0., .15]}
    view = {"run_id": "r", "active": False, "manifest": {"aircraft": recorded}}
    assert all(aircraft_for_view(view, models, name) == (recorded, "recorded") for name in models)
    # Partial metadata: what is there is used, the rest is reported as not recorded.
    partial = {"id": "pt15_190kv", "label": "PT1.5"}
    data, source = aircraft_for_view({**view, "manifest": {"aircraft": partial}}, models, "pt15_190kv")
    assert (data, source) == (partial, "recorded")
    assert hardware_summary(data)["status"] == "insufficient" and viewer_config(data)["cgKnown"] is False
    lift_only = {**partial, "lift_motor": models["pt15_190kv"].get("lift_motor"), "lift_propeller": models["pt15_190kv"].get("lift_propeller")}
    assert hardware_summary(lift_only)["status"] != "match"           # pusher fields missing


def test_planning_and_starting_runs_use_the_configured_aircraft():
    from spearhead.gui.sitl_page import aircraft_for_view
    models = _models()
    other = next(name for name in models if name != "pt15_190kv")
    assert aircraft_for_view({"run_id": None}, models, "pt15_190kv") == (models["pt15_190kv"], "selected")
    assert aircraft_for_view({"run_id": None, "manifest": {}}, models, other) == (models[other], "selected")
    # Starting, before the runner writes its manifest: the run's own setup names the aircraft.
    starting = {"run_id": "r", "active": True, "manifest": None, "flight_setup": {"aircraft": "pt15_190kv"}}
    assert aircraft_for_view(starting, models, other) == (models["pt15_190kv"], "planned")
    assert aircraft_for_view({**starting, "flight_setup": None}, models, "pt15_190kv") == (models["pt15_190kv"], "planned")
    # A starting run of an earlier aircraft is not described with the current one.
    assert aircraft_for_view({**starting, "flight_setup": {"aircraft": "pt15"}}, models, "pt15_190kv") == ({}, "unknown")
    # A finished run without any manifest has no hardware to show.
    assert aircraft_for_view({"run_id": "r", "active": False, "manifest": None}, models, "pt15_190kv") == ({}, "unknown")


# --- hardware descriptions follow the selected or recorded profile (follow-up to #35) ---

def _summary(name, **options):
    from spearhead.aircraft import aircraft_summary, load_aircraft_config
    return aircraft_summary(load_aircraft_config(name, **options))


def _historical():
    """A PT1.5 recording from before the 21 November hardware change."""
    return {**_summary("pt15"), "label": "PT1.5 KDE + pusher (estimate)", "mass_kg": 21.,
            "lift_motor": {"model": "KDE5215XF-220", "kv_rpm_per_v": 220}}


def test_vehicle_scope_names_the_hardware_of_its_own_metadata():
    from spearhead.gui.sitl_page import vehicle_scope
    current = _summary("pt15")
    assert vehicle_scope(current, vtol=True) == (f"PT1.5 Quad-X · {current['mass_kg']:g} kg · four {current['lift_motor']['model']} "
                                                 "lift motors · neutral pilot sticks")
    assert vehicle_scope(_historical(), vtol=True) == "PT1.5 Quad-X · 21 kg · four KDE5215XF-220 lift motors · neutral pilot sticks"
    assert vehicle_scope(_summary("pt1_as_built"), vtol=True).startswith("PT1 Quad-X · 17.9 kg · four KDE5215XF-220")
    assert vehicle_scope(current, vtol=False) == "PT1.5 fixed-wing · 22 kg · lift motors off · neutral pilot sticks"
    assert vehicle_scope(_summary("reference_design"), vtol=False) == "Fixed-wing reference aircraft · neutral pilot sticks"


@pytest.mark.parametrize("aircraft,name", [
    ({}, None), ({"id": "pt15"}, "PT1.5"), ({"label": "Test article"}, "Test article"),
    ({"id": "pt15", "mass_kg": "21", "lift_motor": "KDE5215XF-220"}, "PT1.5"),      # wrong types
    ({"id": ["pt15"], "label": 3, "mass_kg": float("nan"), "lift_motor": {"model": None}}, None),
    ({"id": "pt15", "mass_kg": True, "lift_motor": {}}, "PT1.5"),
])
def test_missing_or_malformed_hardware_is_reported_as_not_recorded(aircraft, name):
    from spearhead.gui.sitl_page import aircraft_name, vehicle_scope
    current = _summary("pt15")
    assert aircraft_name(aircraft) == name
    for vtol in (True, False):
        text = vehicle_scope(aircraft, vtol=vtol)
        assert "mass not recorded" in text and current["lift_motor"]["model"] not in text and "22 kg" not in text
        assert ("Aircraft not recorded" in text) == (name is None)
        assert ("PT1.5" in text) == (name == "PT1.5")
    assert "lift motors not recorded" in vehicle_scope(aircraft, vtol=True)


def test_hover_hint_names_the_selected_pusher_option():
    from spearhead.aircraft import pusher_options
    from spearhead.gui.sitl_page import hover_hint
    for option in pusher_options("pt15"):
        summary = _summary("pt15", pusher=option)
        text = hover_hint(summary)
        for part in (summary["lift_motor"], summary["pusher_estimate"]["motor"], summary["pusher_estimate"]["propeller"]):
            assert part["model"] in text
    assert "no pusher installed" in hover_hint(_summary("pt1_as_built"))


def test_recording_without_usable_aircraft_metadata_cannot_break_the_page(tmp_path):
    from spearhead.gui.fly_view import propulsion_readout, pusher_details
    from spearhead.recording_analysis import _recording_info
    for index, aircraft in enumerate((None, "pt15", [], {})):
        run = tmp_path / str(index)
        run.mkdir()
        (run / "manifest.json").write_text(json.dumps({"config": {}, "aircraft": aircraft}))
        assert sitl_session.recording_label("run", run) == "run · aircraft not recorded"
        assert _recording_info(run, {})["aircraft"] is None
        view = {"manifest": {"aircraft": aircraft}, "truth": truth()}
        propulsion_readout(view)
        assert pusher_details(view)["output_limit_pct"] is None
    (tmp_path / "0/manifest.json").write_text("[]")
    assert sitl_session.recording_label("run", tmp_path / "0") == "run · aircraft not recorded"


GOOD_ROTORS = [[.675, .55, -.043], [-.75, .55, -.043], [-.75, -.55, -.043], [.675, -.55, -.043]]
UNCONFIRMED_ROTORS = [
    None, [], {}, "rotors", 3, [[]], [["bad"]], [None], [[.675]], [[.675, .55, -.043]], GOOD_ROTORS[:3], GOOD_ROTORS+GOOD_ROTORS[:1],
    [*GOOD_ROTORS[:3], [.675, -.55]], [*GOOD_ROTORS[:3], ["0.675", -.55, -.043]], [*GOOD_ROTORS[:3], [True, -.55, -.043]],
    [*GOOD_ROTORS[:3], [float("nan"), -.55, -.043]], [*GOOD_ROTORS[:3], [float("inf"), -.55, -.043]],
    [*GOOD_ROTORS[:3], [10**400, -.55, -.043]], [*GOOD_ROTORS[:3], [.7, -.55, -.043]],   # valid numbers, unknown geometry
]


def test_malformed_lift_geometry_is_not_legacy_and_cannot_hide_other_recordings(tmp_path):
    """The label itself and the real recording list, with valid and malformed recordings side by side."""
    legacy = [[.55, .55, .15], [-.85, .55, .15], [-.85, -.55, .15], [.55, -.55, .15]]
    cases = {"good": (GOOD_ROTORS, ""), "legacy": (legacy, " · legacy geometry (before 14 Oct)")}
    cases.update({f"bad-{i}": (rotors, " · lift geometry not confirmed") for i, rotors in enumerate(UNCONFIRMED_ROTORS)})
    for name, (rotors, _) in cases.items():
        directory = _finished_recording(tmp_path, name)
        (directory / "manifest.json").write_text(json.dumps({"aircraft": {"id": "pt15_190kv", "lift_positions_body_m": rotors}}))
    _finished_recording(tmp_path, "absent", aircraft="pt15_190kv")   # no rotor stations recorded at all
    earlier = _finished_recording(tmp_path/"other", "november")
    (earlier / "manifest.json").write_text(json.dumps({"aircraft": {"id": "pt15", "lift_positions_body_m": GOOD_ROTORS}}))
    assert sitl_session.recording_label("november", earlier) == "november · earlier aircraft"
    expected = {name: name+suffix for name, (_, suffix) in cases.items()} | {"absent": "absent · lift geometry not confirmed"}
    assert {name: sitl_session.recording_label(name, tmp_path / name) for name in expected} == expected
    assert SITLManager(root=tmp_path).completed_runs() == expected


def test_no_hardware_model_or_mass_is_written_into_the_page_modules():
    """Model names and masses belong to the profiles; the 3D reference in fly_view is the one exception."""
    import re
    import spearhead.gui as gui
    fixed = re.compile(r"\bKDE|\bMAD\b|HOBBYWING|Hobbywing|FLUXER|\bAPC\b|\bAMPX\b|\b\d+(?:\.\d+)? kg\b")
    for name in ("sitl_page.py", "sitl_session.py", "flight_setup.py", "plan_view.py", "analyze_view.py", "analyze_view.js",
                 "fly_viewer.js", "fly_tables.js", "fly_instruments.js"):
        lines = (Path(gui.__file__).parent / name).read_text().splitlines()
        assert [line.strip() for line in lines if fixed.search(line.split("  # ")[0]) and not line.lstrip().startswith(("#", "//"))] == [], name
