"""Simulation timing: a stand-in firmware that repeats and waits like ArduPilot's SIM_JSON, and the assessment."""

import json
import socket
import struct
import threading
import time

import pytest

from spearhead.gui.flight_values import flight_alerts
from spearhead.gui.sitl_page import flight_story, session_state
from spearhead.gui.sitl_session import RunObserver
from spearhead.recording_analysis import recording_outcome
from spearhead.sitl import backend, integrity
from spearhead.sitl.integrity import COMPROMISED, NOT_ASSESSED, VERIFIED, WARNINGS, Monitor

FRAME = .005


def packet(count):
    return struct.pack("<HHI16H", 18458, 200, count, *([1500]*16))


class FakeSession:
    """One physics frame per new count, the previous answer for a repeat: ``Session.process`` without the physics."""

    def __init__(self, delay=None):
        self.accepted, self.last_record, self.physics = 0, {}, self
        self.time, self.hold = 0., False
        self.integrity, self.delay = Monitor(200), delay or {}
        self.last_count = self.last_reply = None

    def process(self, raw, peer):
        count = struct.unpack("<I", raw[4:8])[0]
        time.sleep(self.delay.get(count, 0))
        if count != self.last_count:
            assert self.last_count is None or count == self.last_count+1
            self.accepted += 1
            self.time = self.accepted*FRAME
            self.last_count, self.last_reply = count, json.dumps({"timestamp": self.time}).encode()+b"\n"
        return self.last_reply


class Firmware:
    """``SIM_JSON::recv_fdm``: send once, wait, repeat the same packet after ``repeat_s``, take the first answer that comes."""

    def __init__(self, address, repeat_s=.06):
        self.socket = socket.socket(socket.AF_INET, socket.SOCK_DGRAM)
        self.socket.settimeout(repeat_s)
        self.address, self.repeats, self.frame, self.clock = address, 0, 0, 0.

    def step(self, *, discard_answer=False):
        self.socket.sendto(packet(self.frame), self.address)
        while True:
            try:
                answer = self.socket.recvfrom(4096)[0]
            except socket.timeout:
                self.repeats += 1
                self.socket.sendto(packet(self.frame), self.address)
                continue
            if discard_answer:
                discard_answer = False
                continue
            break
        self.clock = json.loads(answer)["timestamp"]
        self.frame += 1


@pytest.fixture
def exchange(tmp_path, monkeypatch):
    """Run ``steps`` frames against the real server and return firmware, session and the frames of delay at the end."""
    monkeypatch.setattr(backend, "FIRMWARE_WAIT_S", .05)

    def run(steps=30, *, delay=None, server=socket.socket, **faults):
        session, stop, errors = FakeSession(delay), threading.Event(), []
        with server(socket.AF_INET, socket.SOCK_DGRAM) as server:
            server.bind(("127.0.0.1", 0))

            def work():
                try:
                    backend.serve(server, session, tmp_path/f"truth-{time.monotonic_ns()}.jsonl", stop)
                except Exception as exc:
                    errors.append(exc)
            worker = threading.Thread(target=work)
            worker.start()
            firmware = Firmware(server.getsockname())
            try:
                for i in range(steps):
                    firmware.step(discard_answer=i == faults.get("lose_answer"))
            finally:
                stop.set()
                worker.join(3)
                firmware.socket.close()
        assert not errors
        return firmware, session, firmware.frame-round(firmware.clock/FRAME)
    return run


def test_a_long_pause_with_repeats_leaves_no_stale_answer(exchange):
    firmware, session, late = exchange(delay={10: .5})
    assert firmware.repeats >= 5                      # the firmware did repeat its packet
    assert session.accepted == 30 and late == 0       # one physics frame per packet, and in step afterwards
    assert session.integrity.repeats_covered >= 5 and session.integrity.repeats_answered == 0


@pytest.mark.parametrize("where", ["before the answer leaves", "after it left"])
def test_a_pause_right_around_the_answer_leaves_no_stale_answer(exchange, monkeypatch, where):
    """The host can stop the thread anywhere, also after the queue was checked."""
    class Slow(socket.socket):
        sent = 0

        def sendto(self, data, address):
            self.sent += 1
            if self.sent == 10 and where.startswith("before"):
                time.sleep(.5)
            result = super().sendto(data, address)
            if self.sent == 10 and where.startswith("after"):
                time.sleep(.5)
            return result
    firmware, session, late = exchange(server=Slow)
    assert firmware.repeats >= 5 and session.accepted == 30 and late == 0
    assert session.integrity.repeats_answered == 0


def test_a_nominal_exchange_has_no_repeats(exchange):
    firmware, session, late = exchange(steps=200)
    assert (firmware.repeats, session.integrity.repeats_covered, session.integrity.repeats_answered, late) == (0, 0, 0, 0)
    assert session.integrity.frames == 200


def test_a_lost_answer_is_sent_again(exchange):
    firmware, session, late = exchange(lose_answer=10)
    assert session.accepted == 30 and firmware.repeats in (1, 2) and session.integrity.repeats_answered == 1 and late == 0


def test_answering_every_repeat_was_the_defect(exchange, monkeypatch):
    """The earlier rule, on the same pause: every extra answer stays as one frame of delay."""
    def answer_all(sock, session, output, stop, **_):
        sock.settimeout(.2)
        while not stop.is_set():
            try:
                raw, peer = sock.recvfrom(65535)
            except socket.timeout:
                continue
            sock.sendto(session.process(raw, peer), peer)
    monkeypatch.setattr(backend, "serve", answer_all)
    firmware, session, late = exchange(delay={10: .5})
    assert late >= 5


# ------------------------------------------------------------------ assessment

def flown(*, delay_frames=lambda t: 0, commands=lambda t: True, seconds=60, release=40, reading_delay=lambda t: 0.):
    """A monitor that saw a flight of ``seconds`` with 100 stamped messages and 20 stick commands per second."""
    m = Monitor(200)
    for i in range((release+seconds)*100):
        t = i/100
        m.telemetry({"time_boot_ms": int(1000*(t-FRAME*(1+delay_frames(t))))}, t+reading_delay(t))
        if i % 5 == 0 and commands(t):
            m.command(t)
        m.exchanged(t, t+.001, t, t >= release)
    return m


def test_a_flight_in_step_is_verified_at_any_speed():
    result = flown().assess(40, 100, loop_rate_hz=50)
    assert result["state"] == VERIFIED and result["findings"] == []
    m = flown()
    m._sent = 100.
    m.exchanged(100, 141, 60., True)                  # 41 s of wall time for one frame: performance, not integrity
    result = m.assess(40, 100)
    assert result["state"] == VERIFIED and result["performance"]["pauses"][-1]["wall_s"] == 41


@pytest.mark.parametrize("frames, loop, state", [(1, 100, WARNINGS), (2, 100, WARNINGS), (3, 100, COMPROMISED), (3, 50, WARNINGS), (37, 50, COMPROMISED)])
def test_stale_sensor_data_is_judged_against_one_controller_period(frames, loop, state):
    result = flown(delay_frames=lambda t: frames if t >= 60 else 0).assess(40, 100, loop_rate_hz=loop)
    finding, = result["findings"]
    assert (result["state"], finding["kind"], finding["start_s"], finding["delay_s"]) == (state, "sensor_delay", 20, frames*FRAME)


def test_a_request_ahead_confirms_a_delay_and_counts_alone_without_a_measurement():
    m = flown(delay_frames=lambda t: 1 if t >= 60 else 0)
    m.request_ahead(60.)
    assert [f["kind"] for f in m.assess(40, 100, loop_rate_hz=100)["findings"]] == ["sensor_delay"]
    assert m.assess(40, 100, loop_rate_hz=100)["state"] == WARNINGS and m.notice(40, loop_rate_hz=100) is None
    alone = flown()
    alone.request_ahead(60.)
    assert alone.assess(40, 100)["state"] == COMPROMISED


def test_only_the_released_flight_counts():
    before = flown(delay_frames=lambda t: 37 if t < 30 else 0).assess(40, 100)
    after = flown(delay_frames=lambda t: 37 if t >= 90 else 0).assess(40, 90)
    assert before["state"] == after["state"] == VERIFIED
    # A delay from the preparation that is still there at release does count.
    assert flown(delay_frames=lambda t: 37 if t > 20 else 0).assess(40, 100)["state"] == COMPROMISED


def test_a_slow_reader_is_not_a_stale_sensor():
    result = flown(reading_delay=lambda t: .3 if 60 <= t < 61 else 0).assess(40, 100)
    assert [f["kind"] for f in result["findings"]] == ["late_script"] and result["state"] == WARNINGS


def test_stick_commands():
    assert flown(commands=lambda t: not 60 <= t < 60.15).assess(40, 100)["state"] == VERIFIED
    late = flown(commands=lambda t: not 60 <= t < 61).assess(40, 100)
    lost = flown(commands=lambda t: not 60 <= t < 64).assess(40, 100)
    assert (late["state"], lost["state"]) == (WARNINGS, COMPROMISED)
    assert "dropped its input" in lost["findings"][0]["text"]


def test_verified_needs_evidence():
    m = Monitor(200)
    assert m.assess(None)["state"] == NOT_ASSESSED
    m.exchanged(0, .001, 1, True)
    assert m.assess(0, 1)["state"] == NOT_ASSESSED
    for old in ({}, {"passed": True}, None, {"integrity": {"state": "excellent"}}):
        assert integrity.recorded(old)["state"] == NOT_ASSESSED


def test_one_live_notice_only_after_release():
    m = flown(delay_frames=lambda t: 37 if t > 20 else 0)
    assert m.notice(None) is None
    assert "185 ms old" in m.notice(40) and m.notice(40) is None
    assert flown().notice(40) is None


# ------------------------------------------------------------------ what the visitor reads

def report(state, passed=True):
    finding = {"level": state, "kind": "sensor_delay", "start_s": 5, "end_s": 60, "text": "The firmware worked with sensor data up to 185 ms old from 5 to 60 s."}
    record = {"state": state, "label": integrity.LABELS[state], "reason": None, "findings": [] if state == VERIFIED else [finding]}
    return {"test_kind": "back_transition", "passed": passed, "free_duration_s": 60, "longest_hover_s": 20, "release_at_s": 40., "integrity": record}


def test_a_compromised_pass_is_never_unqualified(tmp_path):
    view = {"active": False, "status": "PASSED", "run_id": "r", "report": report(COMPROMISED)}
    title, detail, tone, _ = flight_story(view)
    assert "timing compromised" in title and "185 ms" in detail and "not reliable" in detail and tone == "warning"
    assert session_state(view) == ("RECORDED · PASSED · TIMING COMPROMISED", "warn")
    (tmp_path/"report.json").write_text(json.dumps(view["report"]))
    outcome = recording_outcome(tmp_path)
    # The runner's outcome stays as recorded; the label carries the doubt.
    assert outcome["status"] == "passed" and outcome["passed"] is True and outcome["label"] == "Passed · timing compromised"
    assert "5 to 60 s" in outcome["integrity"]["qualification"]


def test_a_failed_and_compromised_flight_stays_failed(tmp_path):
    view = {"active": False, "status": "FAILED", "run_id": "r", "report": report(COMPROMISED, passed=False)}
    title, _, tone, _ = flight_story(view)
    assert title == "Simulation checks failed · timing compromised" and tone == "error"
    (tmp_path/"report.json").write_text(json.dumps(view["report"]))
    assert recording_outcome(tmp_path)["label"] == "Not passed · timing compromised"


@pytest.mark.parametrize("record, text", [(report(VERIFIED), "Simulation timing: Verified."),
                                          ({"passed": True}, "Simulation timing: Not assessed. Recorded before simulation timing was monitored.")])
def test_other_states_leave_the_outcome_alone(tmp_path, record, text):
    view = {"active": False, "status": "PASSED", "run_id": "r", "report": record}
    assert session_state(view) == ("RECORDED · PASSED", "idle") and flight_story(view)[0] == "Simulation checks passed"
    (tmp_path/"report.json").write_text(json.dumps(record))
    outcome = recording_outcome(tmp_path)
    assert outcome["label"] == "Passed" and outcome["integrity"] == {"state": integrity.recorded(record)["state"], "text": text, "qualification": None}


def test_the_live_warning_reaches_the_notifications(tmp_path):
    integrity.warn_integrity(tmp_path, 52.5, "Simulation timing: out of step.")
    observer = RunObserver(tmp_path)
    assert not observer.snapshot(active=True)["timing_compromised"]
    observer.poll()
    assert flight_alerts(observer.snapshot(active=True))["critical"] == ["Simulation timing compromised: result not reliable"]
    assert list(observer.notifications) == [{"time_s": 52.5, "source": "Flight Deck", "severity": 4, "level": "Warning", "text": "Simulation timing: out of step."}]


def test_the_assessment_names_no_host_detail():
    text = json.dumps(flown(delay_frames=lambda t: 37 if t > 20 else 0).assess(40, 100))
    assert "/" not in text and "pid" not in text.lower()
