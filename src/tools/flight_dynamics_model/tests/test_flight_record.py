"""The flight record: what a passed acceptance interval does not say about the rest of the flight."""

import json
import math

import pytest

from spearhead.gui.sitl_page import final_speed_label, flight_story, transition_result_text
from spearhead.recording_analysis import recording_outcome
from spearhead.sitl.back_transition import analyse_back_transition
from spearhead.sitl.flight_record import add_flight_record, flight_record, qualifying_intervals
from spearhead.sitl.transition import analyse_transition

RELEASE = 30.
PUSHER_OUT = {"kind": "pusher_out", "start_s": 25.}


def write(directory, *, lift_off=26., drop_after=None, sink=1.5, fail_at=25., speed=24., airspeed=True, duration=60., mode=5):
    """A 10 Hz hover → forward flight; the lift motors stop at ``lift_off`` and it sinks after ``drop_after``."""
    with (directory / "truth.jsonl").open("w") as truth:
        for i in range(int(duration*10)+1):
            t = i/10
            height = 80.-(0. if drop_after is None else sink*max(0., t-drop_after))
            tas = min(speed, max(0., 2.*(t-10)))
            row = {"time_s": RELEASE+t, "hold": False, "state": [0, 0, -height, tas, 0, 0, 0, 0, 0, 0, 0, 0],
                   "pwm": [1500, 1500, 1900, 1500]+[1100 if t >= lift_off else 1700]*4, "control": {"throttle": 1.},
                   "failure_active": fail_at is not None and t >= fail_at-1e-9}
            if airspeed:
                row["true_airspeed_m_s"] = tas
            truth.write(json.dumps(row)+"\n")
    (directory / "telemetry.jsonl").write_text("".join(json.dumps(
        {"fdm_time_s": RELEASE+t, "message": {"mavpackettype": "HEARTBEAT", "custom_mode": mode if t >= 10 else 18}})+"\n"
        for t in range(int(duration)+1)))
    return directory / "truth.jsonl"


def message(t, text):
    return {"time_s": RELEASE+t, "event": "firmware_message", "text": text}


def fly(directory, *, events=(), failure=PUSHER_OUT, **options):
    path = write(directory, fail_at=None if failure is None else failure["start_s"], **options)
    report = {"test_kind": "quad_transition", "release_at_s": RELEASE, **analyse_transition(path, RELEASE, 60., 80., 5)}
    add_flight_record(report, directory, RELEASE, events=list(events), failure=failure, required_s=10.)
    (directory / "report.json").write_text(json.dumps(report))
    (directory / "events.json").write_text(json.dumps(list(events)))
    return report


def test_every_qualifying_interval_is_listed():
    t = [0., 1., 2., 3., 4., 5., 6., 7.]
    assert qualifying_intervals(t, [1, 1, 1, 0, 1, 0, 1, 1]) == [
        {"start_s": 0., "end_s": 2., "duration_s": 2.}, {"start_s": 6., "end_s": 7., "duration_s": 1.}]
    assert qualifying_intervals(t, [0]*8) == []


def test_a_pass_after_the_failure_is_not_reported_as_a_recovery(tmp_path):
    report = fly(tmp_path, drop_after=26.)
    # The verdict is untouched: 10 s within 15 m of the start were met while the aircraft was sinking.
    assert report["passed"] and report["longest_forward_without_lift_s"] == pytest.approx(10.)
    record = report["flight_record"]
    [interval] = record["acceptance"]["qualifying_intervals"]
    assert (interval["start_s"], interval["end_s"], interval["relative_to_failure"]) == (pytest.approx(26.), pytest.approx(36.), "after")
    assert record["failure"] == {"kind": "pusher_out", "scheduled_s": 25., "first_active_s": pytest.approx(25.)}
    assert record["altitude"]["loss_after_failure_m"] == pytest.approx(51.)
    assert record["final_state"]["within_acceptance_limits"] is False
    text = " ".join(record["warnings"])
    assert "lies entirely after it" in text and "does not show that the aircraft recovered" in text
    assert "Altitude fell 51 m after the failure" in text and "ended outside the acceptance limits: 29 m, 24.0 m/s true airspeed" in text
    order = [row["event"] for row in record["timeline"]]
    assert order.index("Injected failure active: pusher cut") < order.index("Acceptance limits met")


@pytest.mark.parametrize("lift_off, failure_s, relation", [(12., 40., "before"), (12., 30., "spans"), (26., 25., "after")])
def test_the_interval_is_placed_against_the_failure_activation(tmp_path, lift_off, failure_s, relation):
    drop = failure_s if relation == "before" else None
    record = fly(tmp_path, lift_off=lift_off, drop_after=drop, sink=200., failure={**PUSHER_OUT, "start_s": failure_s})["flight_record"]
    assert record["acceptance"]["qualifying_intervals"][0]["relative_to_failure"] == relation


def test_a_firmware_timeout_is_kept_next_to_the_pass(tmp_path):
    events = [message(10.2, "Transition started airspeed 0.1"), message(30.3, "Transition failed, exceeded time limit"),
              {"time_s": RELEASE+30.31, "event": "mode_requested", "mode": 5}, message(41., "Transition airspeed reached 18.0"), message(46., "Transition done")]
    record = fly(tmp_path, events=events, failure=None, lift_off=46.)["flight_record"]
    assert record["firmware_transition"]["timed_out"] and record["firmware_transition"]["completed_after_timeout"]
    assert record["warnings"][0] == "The firmware's transition timed out at 30.3 s. It completed at 46.0 s, after the test script requested FBWA again."
    assert record["failure"] is None and "relative_to_failure" not in record["acceptance"]["qualifying_intervals"][0]


def test_an_uneventful_pass_has_no_warning(tmp_path):
    report = fly(tmp_path, failure=None, events=[message(20., "Transition done")])
    assert report["passed"] and report["flight_record"]["warnings"] == []
    outcome = recording_outcome(tmp_path)
    assert (outcome["status"], outcome["label"], outcome["warnings"]) == ("passed", "Passed", [])


def test_warnings_reach_analyze_and_the_result_text(tmp_path):
    report = fly(tmp_path, drop_after=26.)
    outcome = recording_outcome(tmp_path)
    assert outcome["status"] == "passed" and outcome["passed"] is True          # the verdict itself stays
    assert outcome["label"] == "Passed · with warnings" and outcome["warnings"] == report["flight_record"]["warnings"]
    assert {row["event"] for row in outcome["timeline"]} >= {"Injected failure active: pusher cut", "Acceptance limits met"}
    title, detail, tone, _ = flight_story({"active": False, "status": "PASSED", "report": report})
    assert (title, tone) == ("Passed · with warnings", "warning") and "Altitude fell 51 m" in detail
    assert "Altitude fell 51 m" in transition_result_text(report)


def test_an_older_report_gets_only_the_facts_its_files_state(tmp_path):
    report = fly(tmp_path, drop_after=26., events=[message(30.3, "Transition failed, exceeded time limit")])
    for name in ("flight_record", "qualifying_intervals", "speed_source"):
        report.pop(name)
    (tmp_path / "report.json").write_text(json.dumps(report))
    (tmp_path / "manifest.json").write_text(json.dumps({"failure": PUSHER_OUT}))
    outcome = recording_outcome(tmp_path)
    assert outcome["status"] == "passed" and outcome["timeline"] == []
    assert outcome["warnings"][0] == "Firmware message at 30.3 s: Transition failed, exceeded time limit."
    assert "does not relate it to the accepted interval" in outcome["warnings"][1]
    assert outcome["warnings"][2] == "The aircraft went 51 m below its starting altitude."


def test_inertial_speed_of_an_older_record_is_not_called_true_airspeed(tmp_path):
    report = analyse_transition(write(tmp_path, airspeed=False), RELEASE, 60., 80., 5)
    assert report["passed"]                                                    # historical acceptance
    assert report["speed_source"] == "inertial speed" and report["final_inertial_speed_m_s"] == 24.
    assert report["max_true_airspeed_m_s"] is None and report["final_true_airspeed_m_s"] is None
    assert final_speed_label(report, None) == "Final inertial speed (true airspeed not recorded)"
    assert "24.00 m/s" in transition_result_text(report)
    record = flight_record(tmp_path / "truth.jsonl", RELEASE, events=[], failure=None, satisfied=True)
    assert "inertial_speed_m_s" in record["final_state"] and "true_airspeed_m_s" not in record["final_state"]


def test_back_transition_names_its_ground_referenced_speed(tmp_path):
    report = analyse_back_transition(write(tmp_path, mode=19), RELEASE, 60., 80., 19)
    assert report["speed_source"] == "inertial speed" and report["final_inertial_speed_m_s"] == 24.
    assert "final_true_airspeed_m_s" not in report


def test_a_damaged_log_does_not_cost_the_report(tmp_path):
    (tmp_path / "truth.jsonl").write_text('{"time_s": 1')
    report = {"passed": False}
    add_flight_record(report, tmp_path, 0., events=[], failure=PUSHER_OUT)
    assert "flight_record" not in report and "JSONDecodeError" in report["flight_record_error"]
    assert flight_record(tmp_path / "truth.jsonl", None, events=[], failure=None, satisfied=False) is None


def test_climb_rate_is_positive_up(tmp_path):
    row = {"time_s": 0., "hold": False, "state": [0, 0, -50, 20*math.cos(.1), 0, 20*math.sin(.1), 0, .3, 0, 0, 0, 0], "true_airspeed_m_s": 20.}
    (tmp_path / "truth.jsonl").write_text(json.dumps(row)+"\n")
    record = flight_record(tmp_path / "truth.jsonl", 0., events=[], failure=None, satisfied=True)
    assert record["final_state"]["climb_rate_m_s"] == pytest.approx(20*math.sin(.2))
