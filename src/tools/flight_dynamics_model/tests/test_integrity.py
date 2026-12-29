"""Simulation timing: a stand-in firmware that repeats and waits like ArduPilot's SIM_JSON, and the assessment."""

import json
import math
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
        self.time, self.hold, self.release_time = 0., False, 0.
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
    assert (result["state"], finding["kind"], finding["start_s"], finding["delay_s"]) == (state, "clock_offset", 20, frames*FRAME)


def test_a_request_ahead_confirms_a_delay_and_counts_alone_without_a_measurement():
    m = flown(delay_frames=lambda t: 1 if t >= 60 else 0)
    m.request_ahead(60.)
    assert [f["kind"] for f in m.assess(40, 100, loop_rate_hz=100)["findings"]] == ["clock_offset"]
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
    assert "longer than the firmware keeps the last one" in lost["findings"][0]["text"]


@pytest.mark.parametrize("mode, state, kinds, reason", [
    ("preonly", COMPROMISED, ["late_commands"], "not observed during the flight"),
    ("missingclock", NOT_ASSESSED, [], "not observed during the flight"),
    ("missingsticks", COMPROMISED, ["late_commands"], None),
    ("normal", VERIFIED, [], None)])
def test_evidence_must_cover_the_released_flight(mode, state, kinds, reason):
    """The review's four examples: 10 s of preparation, a 60 s flight, evidence that ends early."""
    m = Monitor(200)
    for i in range(1, 14001):
        t = i*.005
        m.exchanged(t, t, t, t >= 10)
        if t < 10 or mode in ("normal", "missingsticks"):
            m.telemetry({"time_boot_ms": 5*i}, t)
        if i % 10 == 0 and (t < 12 or mode in ("normal", "missingclock")) and (t < 10 or mode != "preonly"):
            m.command(t)
    result = m.assess(10, 70)
    assert (result["state"], [f["kind"] for f in result["findings"]]) == (state, kinds)
    assert result["reason"] is None if reason is None else reason in result["reason"]
    if mode == "missingsticks":
        assert result["findings"][0]["text"].startswith("The test script sent no stick command from 2.0 s to the end")


def seen(clock=lambda t: True, sticks=lambda t: True, *, end=60., preparation=40.):
    """A nominal flight, 100 stamped messages and 20 commands per second, with stretches left out (s after release)."""
    m = Monitor(200)
    for i in range(round((preparation+end)*200)+1):
        at = i*FRAME-preparation
        m.exchanged(i, i, i*FRAME, at >= 0)
        if i % 2 == 0 and clock(at):
            m.telemetry({"time_boot_ms": round(1000*(i-1)*FRAME)}, i*FRAME)
        if i % 10 == 0 and sticks(at):
            m.command(i*FRAME)
    return m.assess(preparation, preparation+end)


@pytest.mark.parametrize("missing, state", [
    ((0, 1.), VERIFIED), ((0, 4), NOT_ASSESSED), ((30, 30.9), VERIFIED), ((30, 34), NOT_ASSESSED), ((59, 61), VERIFIED), ((55, 61), NOT_ASSESSED),
    ((2, 61), NOT_ASSESSED), ((-30, -5), VERIFIED), ((-30, 1), VERIFIED), ((-30, 3), NOT_ASSESSED)])
def test_clock_gaps_at_the_start_inside_and_at_the_end(missing, state):
    result = seen(clock=lambda t: not missing[0] <= t < missing[1])
    assert result["state"] == state and result["findings"] == []                 # a missing clock proves no fault
    gaps = result["evidence"]["coverage"]["firmware_clock_missing_s"]
    assert (gaps == []) == (state == VERIFIED)
    if gaps:
        assert gaps[0] == pytest.approx([max(0, missing[0]), min(60, missing[1])], abs=1.1)


@pytest.mark.parametrize("missing, state", [
    ((0, .2), VERIFIED), ((-.5, .1), WARNINGS), ((0, 1), WARNINGS), ((0, 4), COMPROMISED), ((30, 30.2), VERIFIED), ((30, 31), WARNINGS), ((30, 34), COMPROMISED),
    ((59.8, 61), VERIFIED), ((59, 61), WARNINGS), ((56, 61), COMPROMISED), ((-30, -5), VERIFIED)])
def test_stick_gaps_at_the_start_inside_and_at_the_end(missing, state):
    assert seen(sticks=lambda t: not missing[0] <= t < missing[1])["state"] == state


@pytest.mark.parametrize("length, state", [(.03, NOT_ASSESSED), (.5, VERIFIED), (2., VERIFIED)])
def test_short_flights(length, state):
    """An early end or Stop: the part that was flown counts, and too short a part is not assessed."""
    assert seen(end=length)["state"] == state


def test_a_short_flight_without_its_own_clock_is_not_verified():
    assert seen(clock=lambda t: t < 0, end=1.)["state"] == NOT_ASSESSED


def test_nothing_is_missed_after_the_end():
    m = flown()
    assert m.assess(40, 60)["state"] == VERIFIED                                 # evidence goes on after the end
    assert seen(end=60)["state"] == VERIFIED
    m = flown(commands=lambda t: t < 70)
    assert m.assess(40, 70)["state"] == VERIFIED and m.assess(40)["state"] == COMPROMISED     # without an end: the last frame


def test_a_seen_fault_outweighs_missing_evidence_and_that_outweighs_a_warning():
    late = lambda t: not 20 <= t < 24
    both = seen(clock=lambda t: t < 30, sticks=late)
    assert both["state"] == COMPROMISED and "30 to 60 s" in both["reason"]
    mild = seen(clock=lambda t: t < 30, sticks=lambda t: not 20 <= t < 21)
    assert mild["state"] == NOT_ASSESSED and len(mild["findings"]) == 1
    text = integrity.timing_text({"integrity": mild})
    assert "Not assessed" in text and "30 to 60 s" in text and "no stick command" in text


def test_an_offset_is_an_observation_unless_a_request_ahead_confirms_it():
    m = flown(delay_frames=lambda t: 37 if t >= 60 else 0)
    observed = {"integrity": m.assess(40, 100)}
    m = flown(delay_frames=lambda t: 37 if t >= 60 else 0)
    m.request_ahead(60.)
    confirmed = {"integrity": m.assess(40, 100)}
    for report, sensor_data in ((observed, False), (confirmed, True)):
        assert report["integrity"]["state"] == COMPROMISED
        for text in (integrity.timing_text(report), integrity.qualification(report)):
            assert ("worked with sensor data" in text) == sensor_data and (integrity.UNEXPLAINED in text) != sensor_data
            assert text.count(integrity.UNEXPLAINED) <= 1


def test_a_short_delay_is_recognized_by_the_request_ahead():
    """Times after release and simulation times must not be mixed."""
    m = flown(delay_frames=lambda t: 37 if 60 <= t < 62 else 0)
    m.request_ahead(60.); m.request_ahead(60.9); m.request_ahead(61.8)
    assert m.assess(40, 100)["state"] == COMPROMISED


def clocked(late, *, end=600., release=10., loop=None, ahead=(), sticks=lambda t: True, step=20):
    """A flight with ``late(second)`` frames of offset in each second of simulated time, and requests ahead at ``ahead``."""
    m, ahead = Monitor(200), sorted(ahead)
    for i in range(step//2, round((release+end)*200)+1, step//2):
        t = i*FRAME
        if m.released_at is None and t > release:
            m.exchanged(t, t, release+FRAME, True)                               # the first free frame
        m.exchanged(t, t, t, t > release)
        while ahead and ahead[0] <= t:
            m.request_ahead(ahead.pop(0))
        frames = late(math.floor(t))
        if frames is not None:
            m.telemetry({"time_boot_ms": 5*(i-1-frames)}, t)
        if sticks(t):
            m.command(t)
    return m, m.assess(release, release+end, loop_rate_hz=loop)


def offsets(result):
    return result["evidence"]["clock_offsets"]


@pytest.mark.parametrize("events", [39, 40, 41, 100, 299])
@pytest.mark.parametrize("frames, loop", [(1, 50), (3, 100), (9, 50)])
def test_separate_offsets_stay_separate_however_many_there_are(events, frames, loop):
    late = {10+2*k for k in range(events)}
    result = clocked(lambda second: frames*(second in late), loop=loop)[1]
    assert result["state"] == VERIFIED and result["findings"] == []
    o = offsets(result)
    assert (o["intervals"], o["windows"], o["persistent_intervals"]) == (events, events, 0)
    assert o["longest_interval_s"] <= 1 and o["largest_frames"] == frames
    assert len(o["listed"]) == min(events, integrity.MAX_LISTED) and o["truncated"] == (events > integrity.MAX_LISTED)


def test_the_review_case_no_offset_is_invented_from_248_to_599_seconds():
    late = {10+second for second in (*range(0, 78, 2), 248, 599)}
    for frames, loop in ((1, 50), (3, 100)):                                    # it read as warnings and as compromised
        result = clocked(lambda second: frames*(second in late), loop=loop)[1]
        assert result["state"] == VERIFIED and offsets(result)["intervals"] == 41


def test_what_happened_before_release_changes_nothing():
    late = {*range(12, 84, 2), 596, 609}
    def flight(held):
        result = clocked(lambda second: 1*(second in late or second in held))[1]
        assert offsets(result).pop("before_release")["windows"] == len(held)
        return {key: result[key] for key in ("state", "findings", "finding_count")}, offsets(result), result["evidence"]["coverage"]
    assert flight(()) == flight((1, 3, 5)) == flight((*range(1, 10),)) and flight(())[0]["state"] == VERIFIED
    # An offset that goes on after the release counts from the release.
    assert clocked(lambda second: 1*(second < 12), end=60.)[1]["state"] == VERIFIED
    assert clocked(lambda second: 1*(second < 13), end=60.)[1]["findings"][0]["start_s"] == 0


def test_more_than_600_events():
    late = {10+2*k for k in range(700)}
    m, result = clocked(lambda second: 1*(second in late), end=1500.)
    assert result["state"] == VERIFIED and offsets(result)["intervals"] == 700 == len(m.offsets)
    ahead = clocked(lambda second: 0, end=1500., ahead=[11+2*k for k in range(700)])[1]
    assert ahead["state"] == COMPROMISED and ahead["finding_count"][COMPROMISED] == 700
    assert ahead["evidence"]["requests_ahead"] == {"count": 700, "intervals": 700}
    assert len(ahead["findings"]) == integrity.MAX_LISTED and ahead["findings_truncated"]
    assert "And 697 more." in integrity.qualification({"integrity": ahead})


def test_an_early_fault_survives_any_number_of_later_events():
    late = {**{second: 37 for second in range(20, 26)}, **{second: 1 for second in range(30, 600, 2)}}
    result = clocked(lambda second: late.get(second, 0))[1]
    assert result["state"] == COMPROMISED and [f["start_s"] for f in result["findings"]] == [10]
    assert offsets(result)["listed"][0]["frames"] == 37 and offsets(result)["longest_interval_s"] == pytest.approx(6)
    # A late fault does as well, although the lists are full by then.
    warnings = clocked(lambda second: 37*(second >= 600) or 1*(second % 4 != 0))[1]
    assert warnings["state"] == COMPROMISED and warnings["findings"][0]["level"] == COMPROMISED and warnings["findings_truncated"]
    assert "185 ms" in integrity.timing_text({"integrity": warnings})


def test_a_peak_inside_a_longer_offset_is_not_taken_for_all_of_it():
    """One frame for 5 s with a single second of three: the larger offset did not last."""
    late = {20: 1, 21: 1, 22: 3, 23: 1, 24: 1}
    finding, = clocked(lambda second: late.get(second, 0), end=60., loop=100)[1]["findings"]
    assert (finding["level"], finding["frames"], finding["largest_frames"]) == (WARNINGS, 1, 3) and "at most 15 ms" in finding["text"]
    late = {20: 1, 21: 3, 22: 4, 23: 3, 24: 1}                                  # 15 ms or more for 3 s
    finding, = clocked(lambda second: late.get(second, 0), end=60., loop=100)[1]["findings"]
    assert (finding["level"], finding["frames"], finding["largest_frames"]) == (COMPROMISED, 3, 4)


def test_the_first_and_the_last_second_count_as_far_as_they_were_observed():
    # Release at 10.6 s: 0.4 s, 1 s and 1 s are not three seconds. One second more is enough.
    assert clocked(lambda second: 1*(second < 13), release=10.6, end=60.)[1]["state"] == VERIFIED
    assert clocked(lambda second: 1*(second < 14), release=10.6, end=60.)[1]["state"] == WARNINGS
    # The same at the end: 1 s, 1 s and 0.3 s, as after Stop.
    short = clocked(lambda second: 1*(second >= 18), end=10.3, step=4)[1]
    assert short["state"] == VERIFIED and offsets(short)["windows"] == 3
    assert offsets(short)["longest_interval_s"] == pytest.approx(2.3, abs=.06)
    assert clocked(lambda second: 1*(second >= 17), end=10.3, step=4)[1]["state"] == WARNINGS


def test_an_unseen_second_neither_joins_nor_hides():
    late = {20: 1, 21: 1, 22: None, 23: 1, 24: 1}
    result = clocked(lambda second: late.get(second, 0), end=60.)[1]
    assert offsets(result)["intervals"] == 2 and offsets(result)["persistent_intervals"] == 0


def test_the_live_warning_and_the_report_agree():
    def live(late, loop, ahead=()):
        m, warned, ahead = Monitor(200), None, list(ahead)
        for i in range(10, 200*200+1, 10):
            t = i*FRAME
            m.exchanged(t, t, t, t > 10)
            while ahead and ahead[0] <= t:
                m.request_ahead(ahead.pop(0))
            m.telemetry({"time_boot_ms": 5*(i-1-late(math.floor(t)))}, t)
            m.command(t)
            warned = m.notice(10., loop_rate_hz=loop) or warned
        return warned is not None, m.assess(10., 200., loop_rate_hz=loop)["state"] == COMPROMISED
    assert live(lambda second: 3*(second % 2), 100) == (False, False)
    assert live(lambda second: 3*(second > 150), 100) == (True, True)
    assert live(lambda second: 1*(second > 50), 100, ahead=[51., 90.]) == (False, False)
    assert live(lambda second: 0, 100, ahead=[60.]) == (True, True)


def test_a_request_ahead_of_the_first_released_frame_counts():
    m = Monitor(200)
    m.request_ahead(9.9, False)
    m.request_ahead(10.005, True)                                                # comes just before exchanged() of that frame
    assert m.ahead == [[10.005, 10.005, 1]]


def test_many_stick_gaps_are_all_followed():
    """The number of gaps no longer ends the assessment."""
    m = Monitor(200)
    for i in range(200*400):
        t = i*FRAME
        m.exchanged(t, t, t, t >= 10)
        if i % 2 == 0:
            m.telemetry({"time_boot_ms": 5*(i-1)}, t)
        if i % 10 == 0 and t % 2 < 1:                                           # 1 s of silence every 2 s
            m.command(t)
    result = m.assess(10, 400)
    assert result["state"] == WARNINGS and result["finding_count"] == {COMPROMISED: 0, WARNINGS: 195}
    assert result["evidence"]["coverage"]["stick_command_gaps"] == 195 and len(result["findings"]) == integrity.MAX_LISTED


def test_the_worst_case_of_a_600_second_flight_stays_small():
    m, result = clocked(lambda second: 1, ahead=[10.1+1.1*k for k in range(540)], sticks=lambda t: round(t/FRAME) % 60 == 0)
    assert len(m.offsets) <= 602 and len(m.ahead) <= 600 and len(m.sticks.spans) <= 2100
    assert len(json.dumps(result)) < 40000


def test_an_interrupted_preparation_does_not_use_up_the_memory():
    assert seen(sticks=lambda t: t >= -1 or t % 1 < .5, preparation=100.)["state"] == VERIFIED


def test_a_round_3_verified_is_read_as_not_assessed():
    old = {"integrity": {"state": VERIFIED, "label": "Verified", "findings": [], "evidence": {}}}
    assert integrity.recorded(old)["state"] == NOT_ASSESSED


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
    assert "185 ms late" in m.notice(40) and m.notice(40) is None
    assert flown().notice(40) is None


# ------------------------------------------------------------------ what the visitor reads

def report(state, passed=True):
    finding = {"level": state, "kind": "clock_offset", "start_s": 5, "end_s": 60, "text": "The firmware worked with sensor data up to 185 ms old from 5 to 60 s."}
    record = {"state": state, "label": integrity.LABELS[state], "reason": None, "findings": [] if state == VERIFIED else [finding],
              "evidence": {"coverage": {}}}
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
