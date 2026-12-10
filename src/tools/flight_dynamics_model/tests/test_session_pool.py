"""Hosted Flight Deck sessions: isolation, flight limit, queue and port blocks."""

import pytest

from spearhead.gui.flight_setup import FlightSetup
from spearhead.gui.session_pool import FlightPool, QueuedError, PORT_STRIDE


class FakeProcess:
    def __init__(self):
        self.returncode = None

    def poll(self):
        return self.returncode


class FakeManager:
    """Stands in for SITLManager: records ports, never starts firmware."""

    def __init__(self, *, binary=None, python=None, root=None, port=0, mavlink_port=0):
        from pathlib import Path
        self.root = Path(root or "/tmp/flight-deck-test")
        self.port, self.mavlink_port, self.rc_in_port = port, mavlink_port, None
        self.process = None
        self.started = []
        self.error = None

    def start_configured(self, setup):
        self.process = FakeProcess()
        self.started.append((setup.scenario, self.port, self.mavlink_port, self.rc_in_port))
        return self.root / f"run-{len(self.started)}"

    def finish(self):
        self.process.returncode = 0

    def stop(self):
        if self.process is not None and self.process.returncode is None:
            self.process.returncode = -2

    def snapshot(self, *, include_history=True):
        active = self.process is not None and self.process.returncode is None
        return {"active": active, "run_id": len(self.started) or None, "status": "FLYING" if active else "READY",
                "notifications": []}

    def set_mode(self, mode):
        return mode

    def completed_runs(self):
        return {}

    def load_completed(self, run_id):
        return run_id


class Clock:
    def __init__(self):
        self.t = 0.

    def __call__(self):
        return self.t


def pool(tmp_path, **options):
    defaults = dict(shared=False, max_flights=2, root=tmp_path, manager_factory=FakeManager)
    defaults.update(options)
    return FlightPool(**defaults)


SETUP = FlightSetup()


def test_shared_pool_keeps_one_local_session(tmp_path):
    shared = pool(tmp_path, shared=True, max_flights=1)
    assert shared.session("a") is shared.session("b")


def test_shared_pool_keeps_configured_ports(tmp_path):
    shared = pool(tmp_path, shared=True, max_flights=1, port=19602, mavlink_port=16360)
    local = shared.session("local")
    local.start_configured(SETUP)
    assert local.manager.started == [(SETUP.scenario, 19602, 16360, None)]


def test_visitors_get_separate_sessions_and_recording_roots(tmp_path):
    hosted = pool(tmp_path)
    a, b = hosted.session("visitor-a"), hosted.session("visitor-b")
    assert a is not b and a is hosted.session("visitor-a")
    assert a.root != b.root and a.root.parent == b.root.parent == tmp_path / "visitors"


def test_concurrent_flights_use_separate_port_blocks(tmp_path):
    hosted = pool(tmp_path)
    a, b = hosted.session("a"), hosted.session("b")
    a.start_configured(SETUP)
    b.start_configured(SETUP)
    (_, *ports_a), = a.manager.started
    (_, *ports_b), = b.manager.started
    assert [q - p for p, q in zip(ports_a, ports_b)] == [PORT_STRIDE]*3
    assert len(set(ports_a) | set(ports_b)) == 6


def test_extra_visitor_queues_watches_and_starts_when_a_slot_frees(tmp_path):
    hosted = pool(tmp_path, max_flights=1)
    a, b = hosted.session("a"), hosted.session("b")
    a.start_configured(SETUP)
    with pytest.raises(QueuedError, match="number 1 in the queue"):
        b.start_configured(SETUP)
    view = b.snapshot()
    assert view["queue_position"] == 1 and view["spectating"] and view["active"]
    a.manager.finish()
    hosted.tick()
    assert b.manager.started and b.active()
    view = b.snapshot()
    assert view["queue_position"] is None and not view["spectating"]


def test_spectator_cannot_stop_the_watched_flight(tmp_path):
    hosted = pool(tmp_path, max_flights=1)
    a, b = hosted.session("a"), hosted.session("b")
    a.start_configured(SETUP)
    with pytest.raises(QueuedError):
        b.start_configured(SETUP)
    b.stop()  # "Leave queue"
    assert a.active() and hosted.queue_position(b) is None


def test_queue_drops_visitors_who_left(tmp_path):
    clock = Clock()
    hosted = pool(tmp_path, max_flights=1, clock=clock, queue_timeout_s=15)
    a, b = hosted.session("a"), hosted.session("b")
    a.start_configured(SETUP)
    with pytest.raises(QueuedError):
        b.start_configured(SETUP)
    clock.t = 20.
    b.last_seen = 0.
    a.touch()
    hosted.tick()
    assert hosted.queue == []


def test_flight_time_limit_and_abandoned_page_stop_flights(tmp_path):
    clock = Clock()
    hosted = pool(tmp_path, clock=clock, max_flight_wall_s=900, idle_stop_s=60)
    a, b = hosted.session("a"), hosted.session("b")
    a.start_configured(SETUP)
    b.start_configured(SETUP)
    clock.t = 120.
    a.last_seen = clock.t  # a's page is open; b's page closed at t=0
    hosted.tick()
    assert a.active() and not b.active()
    clock.t = 1000.
    a.last_seen = clock.t
    hosted.tick()
    assert not a.active()
    assert hosted.slots == [None, None]


def test_visitor_cannot_start_two_flights(tmp_path):
    hosted = pool(tmp_path)
    a = hosted.session("a")
    a.start_configured(SETUP)
    with pytest.raises(RuntimeError, match="already active"):
        a.start_configured(SETUP)
