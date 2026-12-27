"""Hosted Flight Deck sessions: isolation, flight limit, queue and port blocks."""

import os
import pytest

from spearhead.gui.flight_setup import FlightSetup
from spearhead.gui.session_pool import AlreadyQueuedError, FlightPool, QueuedError, PORT_STRIDE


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
        self.observer = None
        self.fail_start = None

    def report_error(self, message):
        self.error = message

    def start_configured(self, setup):
        if self.fail_start:
            raise RuntimeError(self.fail_start)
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
                "notifications": [], "error": self.error}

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


def test_a_second_tab_cannot_replace_the_queued_plan(tmp_path):
    """Two tabs share one visitor identity: the queued plan stays the one that was queued."""
    from dataclasses import replace
    hosted = pool(tmp_path, max_flights=1)
    other, owner = hosted.session("other"), hosted.session("owner")
    other.start_configured(SETUP)                       # the last slot is taken
    plan_a, plan_b = SETUP, replace(SETUP, duration_s=SETUP.duration_s + 30)
    with pytest.raises(QueuedError):
        owner.start_configured(plan_a)                  # tab 1 queues plan A
    with pytest.raises(AlreadyQueuedError):
        owner.start_configured(plan_b)                  # tab 2's stale, different plan B
    assert owner.queued_setup == plan_a and hosted.queue_position(owner) == 1
    with pytest.raises(QueuedError):
        owner.start_configured(plan_a)                  # retrying the same plan is not a replacement
    assert hosted.queue == ["owner"] and owner.queued_setup == plan_a
    # Every tab sees the same authoritative entry (never the watched flight's setup).
    assert owner.snapshot()["queue_position"] == 1 and owner.queued_setup == plan_a
    owner.stop()                                        # leave the queue ...
    assert owner.queued_setup is None and hosted.queue_position(owner) is None
    with pytest.raises(QueuedError):
        owner.start_configured(plan_b)                  # ... then plan B can be queued
    other.manager.finish()
    hosted.tick()                                       # promotion starts exactly plan B
    assert owner.active() and owner.manager.started[-1][0] == plan_b.scenario and owner.queued_setup is None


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


OWNER = "0123456789abcdef"  # Visitor folders are 16 hex digits.


def run_id(n):
    return f"20261214-12000{n}-0000000{n}"


def _recording(owner_dir, name, age_s, size, now):
    import os
    run = owner_dir / name
    run.mkdir(parents=True)
    (run / "truth.jsonl").write_bytes(b"x" * size)
    (owner_dir / f"{name}.console.log").write_text("log")
    (owner_dir / f"{name}.session.json").write_text("{}")
    for path in [run / "truth.jsonl", run, owner_dir / f"{name}.console.log", owner_dir / f"{name}.session.json"]:
        os.utime(path, (now - age_s, now - age_s))
    return run


def test_old_recordings_are_pruned_with_their_files(tmp_path):
    now = 1_800_000_000.0
    hosted = pool(tmp_path, recordings_max_age_s=3600)
    owner = tmp_path / "visitors" / OWNER
    old = _recording(owner, "20261201-000000-0000aaaa", age_s=7200, size=10, now=now)
    fresh = _recording(owner, "20261211-000000-0000bbbb", age_s=60, size=10, now=now)
    assert hosted.prune_recordings(now=now) == [old.name]
    assert not old.exists() and not (owner / f"{old.name}.console.log").exists()
    assert fresh.exists() and (owner / f"{fresh.name}.session.json").exists()


def test_size_limit_removes_oldest_first_and_keeps_runs_in_use(tmp_path):
    now = 1_800_000_000.0
    hosted = pool(tmp_path, recordings_max_bytes=2500)
    owner = tmp_path / "visitors" / OWNER
    oldest = _recording(owner, run_id(1), age_s=300, size=1000, now=now)
    middle = _recording(owner, run_id(2), age_s=200, size=1000, now=now)
    newest = _recording(owner, run_id(3), age_s=100, size=1000, now=now)
    session = hosted.session("viewer")
    session.manager.observer = type("Observer", (), {"directory": oldest})()  # open on a page
    removed = hosted.prune_recordings(now=now)
    assert removed == [middle.name]
    assert oldest.exists() and newest.exists()


def test_empty_visitor_folders_are_removed(tmp_path):
    now = 1_800_000_000.0
    hosted = pool(tmp_path, recordings_max_age_s=10)
    owner = tmp_path / "visitors" / "fedcba9876543210"
    _recording(owner, run_id(1), age_s=100, size=1, now=now)
    hosted.prune_recordings(now=now)
    assert not owner.exists()


def test_local_pool_never_prunes(tmp_path):
    now = 1_800_000_000.0
    local = pool(tmp_path, shared=True, max_flights=1, recordings_max_age_s=1)
    run = _recording(tmp_path / "visitors" / OWNER, run_id(1), age_s=100, size=1, now=now)
    assert local.prune_recordings(now=now) == [] and run.exists()


class Observer:
    def __init__(self, directory):
        self.directory = directory


def test_visitor_managers_share_the_pool_recordings_lock(tmp_path):
    hosted = pool(tmp_path)
    assert hosted.session("a").manager.recordings_lock is hosted.recordings_lock


def test_recording_opened_while_cleanup_runs_is_kept(tmp_path):
    import threading
    now = 1_800_000_000.0
    hosted = pool(tmp_path, recordings_max_age_s=3600)
    owner = tmp_path / "visitors" / OWNER
    run = _recording(owner, run_id(1), age_s=7200, size=10, now=now)
    viewer = hosted.session("viewer")
    removed = []
    with hosted.recordings_lock:  # A visitor is opening the recording (SITLManager.load_completed).
        cleanup = threading.Thread(target=lambda: removed.extend(hosted.prune_recordings(now=now)))
        cleanup.start()
        cleanup.join(.3)
        assert cleanup.is_alive()  # Cleanup waits for the opening to finish.
        viewer.manager.observer = Observer(run)
    cleanup.join(5)
    assert removed == [] and run.exists() and (owner / f"{run_id(1)}.session.json").exists()


def test_recording_on_a_page_closed_long_ago_is_no_longer_protected(tmp_path):
    now, clock = 1_800_000_000.0, Clock()
    hosted = pool(tmp_path, recordings_max_age_s=3600, page_open_s=300, clock=clock)
    run = _recording(tmp_path / "visitors" / OWNER, run_id(1), age_s=7200, size=10, now=now)
    hosted.session("viewer").manager.observer = Observer(run)
    clock.t = 100
    assert hosted.prune_recordings(now=now) == []
    clock.t = 400
    assert hosted.prune_recordings(now=now) == [run_id(1)]


def test_failed_delete_keeps_the_recording_and_its_files(tmp_path, monkeypatch, capsys):
    import os
    from spearhead.gui import session_pool
    now = 1_800_000_000.0
    hosted = pool(tmp_path, recordings_max_bytes=2500)
    owner = tmp_path / "visitors" / OWNER
    runs = [_recording(owner, run_id(i), age_s=400 - 100*i, size=1000, now=now) for i in (1, 2, 3)]
    real_rename = os.rename
    def rename(source, target):
        if str(source) == str(runs[0]):
            raise PermissionError(13, "Permission denied")
        return real_rename(source, target)
    monkeypatch.setattr(session_pool.os, "rename", rename)
    assert hosted.prune_recordings(now=now) == [run_id(2)]  # run-1 still counts towards the total
    assert runs[0].exists() and (owner / f"{run_id(1)}.session.json").exists() and (owner / f"{run_id(1)}.console.log").exists()
    assert not runs[1].exists() and runs[2].exists()
    assert f"could not remove recording {run_id(1)}" in capsys.readouterr().out


def test_side_files_of_runs_that_never_started_are_removed_later(tmp_path):
    import os
    now = 1_800_000_000.0
    hosted = pool(tmp_path, recordings_max_age_s=30*24*3600, orphan_after_s=3600)
    owner = tmp_path / "visitors" / OWNER
    owner.mkdir(parents=True)
    for name, age in [(run_id(1), 7200), (run_id(2), 60)]:
        for suffix in (".setup.yaml", ".session.json", ".console.log"):
            path = owner / f"{name}{suffix}"
            path.write_text("x")
            os.utime(path, (now - age, now - age))
    assert hosted.prune_recordings(now=now) == [run_id(1)]
    assert sorted(path.name for path in owner.iterdir()) == [
        f"{run_id(2)}.console.log", f"{run_id(2)}.session.json", f"{run_id(2)}.setup.yaml"]


def test_over_limit_warning_names_recordings_kept_in_use(tmp_path, capsys):
    now = 1_800_000_000.0
    hosted = pool(tmp_path, recordings_max_bytes=500)
    run = _recording(tmp_path / "visitors" / OWNER, run_id(1), age_s=100, size=1000, now=now)
    hosted.session("viewer").manager.observer = Observer(run)
    assert hosted.prune_recordings(now=now) == []
    assert "above the 0 MB limit" in capsys.readouterr().out


def test_queued_flight_that_cannot_start_reports_on_its_page(tmp_path):
    hosted = pool(tmp_path, max_flights=1)
    a, b = hosted.session("a"), hosted.session("b")
    a.start_configured(SETUP)
    with pytest.raises(QueuedError):
        b.start_configured(SETUP)
    b.manager.fail_start = "No such file or directory: arduplane"
    a.manager.finish()
    hosted.tick()
    assert hosted.queue == [] and b.snapshot()["error"] == "No such file or directory: arduplane"


def test_low_disk_space_refuses_new_flights_and_requests_cleanup(tmp_path, monkeypatch):
    import collections
    from spearhead.gui import session_pool
    hosted = pool(tmp_path, min_free_bytes=2_000_000_000)
    usage = collections.namedtuple("usage", "total used free")
    monkeypatch.setattr(session_pool.shutil, "disk_usage", lambda path: usage(10, 9, 1_000_000_000))
    with pytest.raises(RuntimeError, match="low on disk space"):
        hosted.session("a").start_configured(SETUP)
    assert hosted._prune_request.is_set()
    monkeypatch.setattr(session_pool.shutil, "disk_usage", lambda path: usage(10, 5, 5_000_000_000))
    hosted.session("a").start_configured(SETUP)


def test_finished_flight_requests_cleanup(tmp_path):
    hosted = pool(tmp_path)
    a = hosted.session("a")
    a.start_configured(SETUP)
    hosted.tick()
    assert not hosted._prune_request.is_set()
    a.manager.finish()
    hosted.tick()
    assert hosted._prune_request.is_set()


def test_failed_cleanup_is_logged_and_retried(tmp_path, capsys):
    import time as _time
    hosted = pool(tmp_path, recordings_max_age_s=3600, prune_every_s=600)
    calls = []
    def broken(now=None):
        calls.append(1)
        raise OSError("disk went away")
    hosted.prune_recordings = broken
    hosted.start_housekeeping(interval_s=.05)
    for _ in range(100):
        if calls:
            break
        _time.sleep(.02)
    hosted.close()
    hosted._prune_thread.join(2)
    output = capsys.readouterr().out
    assert calls and "recording cleanup failed; retrying in 60 s" in output and "disk went away" in output


def test_health_reports_flights_and_writable_recordings(tmp_path, monkeypatch):
    from pathlib import Path
    hosted = pool(tmp_path, max_flights=1)
    hosted.session("a").start_configured(SETUP)
    with pytest.raises(QueuedError):
        hosted.session("b").start_configured(SETUP)
    status = hosted.health()
    assert status["ok"] and status["running_flights"] == 1 and status["queued"] == 1
    def read_only(self, data):
        raise PermissionError(13, "Read-only file system")
    monkeypatch.setattr(Path, "write_bytes", read_only)
    assert hosted.health()["ok"] is False
    assert len(hosted.sessions) == 2  # The check never creates a visitor session.


@pytest.mark.parametrize("text,value", [("168", 168.0), ("0.5", 0.5), ("off", None), ("OFF", None)])
def test_limit_options_accept_positive_numbers_or_off(text, value):
    from spearhead.gui.app import build_parser
    assert build_parser().parse_args(["--keep-recordings-hours", text]).keep_recordings_hours == value


@pytest.mark.parametrize("text", ["0", "-1", "nan", "inf", "", "five"])
def test_limit_options_reject_zero_negative_and_non_numbers(text):
    from spearhead.gui.app import build_parser
    with pytest.raises(SystemExit):
        build_parser().parse_args(["--recordings-max-gb", text])


def test_hidden_and_unknown_files_never_count_as_recordings(tmp_path):
    now = 1_800_000_000.0
    hosted = pool(tmp_path, recordings_max_bytes=500, recordings_max_age_s=3600)
    owner = tmp_path / "visitors" / OWNER
    run = _recording(owner, run_id(1), age_s=100, size=1000, now=now)
    hosted.session("viewer").manager.observer = Observer(run)  # open on a page
    for name in [".DS_Store", ".hidden", "notes.txt", "run-1", "20261214-120001-ZZZZ0001"]:
        path = owner / name
        path.write_text("x")
        os.utime(path, (now - 7200, now - 7200))
    stray = tmp_path / "visitors" / ".cache"
    stray.mkdir()
    old = _recording(stray, run_id(2), age_s=7200, size=10, now=now)
    assert hosted.prune_recordings(now=now) == []
    assert run.exists() and old.exists()
    assert all((owner / name).exists() for name in [".DS_Store", ".hidden", "notes.txt", "run-1", "20261214-120001-ZZZZ0001"])


def test_cleanup_recognises_the_names_the_flight_deck_creates():
    from spearhead.gui.session_pool import RUN_ID, VISITOR_FOLDER
    from spearhead.gui.sitl_session import new_run_id
    assert RUN_ID.fullmatch(new_run_id())
    hosted = FlightPool(shared=False, root="/tmp/flight-deck-names", manager_factory=FakeManager)
    assert VISITOR_FOLDER.fullmatch(hosted.session("browser-id").root.name)


def test_move_refuses_anything_but_a_recording_folder(tmp_path):
    hosted = pool(tmp_path)
    owner = tmp_path / "visitors" / OWNER
    owner.mkdir(parents=True)
    for run in ["", ".", "..", "../" + OWNER]:
        with pytest.raises(ValueError, match="not a recording"):
            hosted._move_to_trash(tmp_path / ".trash", owner, run, [])
    assert owner.exists()


@pytest.mark.parametrize("public", [True, False])
def test_server_settings_keep_browser_connections_healthy(monkeypatch, public):
    """Spawned (not forked) worker processes, and a longer reconnect window when hosted.

    Forked CPU workers inherited the server's open browser connections, so a
    browser (or proxy) reusing one waited forever; NiceGUI's default 2 s ping
    timeout reloaded every page after one slow moment on a busy server.
    """
    nicegui = pytest.importorskip("nicegui")
    from nicegui import run
    from spearhead.gui import app
    calls = {}
    class FakeUi:
        @staticmethod
        def run(**options):
            calls.update(options)
    monkeypatch.setattr(app, "_require_nicegui", lambda: FakeUi)
    monkeypatch.setattr(app, "create_app", lambda: None)
    monkeypatch.setattr(app, "_pages_registered", True)
    monkeypatch.setattr(run, "process_pool_start_method", None)
    app.run_gui(public=public, show=False)
    assert run.process_pool_start_method == "spawn"
    assert calls.get("reconnect_timeout") == (15.0 if public else None)


def _warm_up(hosted, summary, *, code=0, required=False):
    """Run warm_up_in_background on a stand-in command that prints ``summary``."""
    import json
    import sys
    import threading
    finished = threading.Event()
    original = hosted.__class__.warm_up_in_background
    script = f"import sys; print({json.dumps(json.dumps(summary))}); sys.exit({code})"
    original(hosted, [sys.executable, "-c", script], required=required)
    for _ in range(200):  # the warm-up thread reports within a few seconds
        if hosted.kernels["state"] != "preparing":
            finished.set()
            break
        threading.Event().wait(.05)
    assert finished.is_set()


def test_flights_wait_in_the_queue_while_kernels_are_prepared(tmp_path):
    import sys
    import time
    hosted = pool(tmp_path, max_flights=1)
    release = tmp_path / "release-warm-up"
    # A stand-in warm-up that runs until the test releases it, so nothing outlives the test.
    hosted.warm_up_in_background([sys.executable, "-c", "import os, sys, time\n"
                                  "while not os.path.exists(sys.argv[1]): time.sleep(.05)", str(release)], timeout_s=30)
    a = hosted.session("a")
    with pytest.raises(QueuedError, match="preparing its numerical models"):
        a.start_configured(SETUP)
    hosted.tick()
    assert not a.manager.started and hosted.health()["kernels"]["state"] == "preparing"
    assert hosted.health()["ok"]  # the server itself is healthy while preparing
    hosted.preparing_text = None  # what a finished warm-up does
    hosted.tick()
    assert a.manager.started
    release.touch()
    deadline = time.monotonic() + 10
    while hosted.kernels["state"] == "preparing" and time.monotonic() < deadline:
        time.sleep(.05)
    assert hosted.kernels["state"] == "failed"  # the stand-in printed no summary


def test_successful_warm_up_releases_queued_flights(tmp_path):
    hosted = pool(tmp_path, max_flights=1)
    _warm_up(hosted, {"warmup": "done", "ok": True, "mode": "compiled", "compiled": 40, "loaded_from_cache": 0})
    assert hosted.health()["kernels"]["state"] == "ready" and hosted.health()["kernels"]["mode"] == "compiled"
    hosted.session("a").start_configured(SETUP)
    assert hosted.session("a").manager.started


@pytest.mark.parametrize("summary,code", [({"warmup": "failed", "error": "JitUnavailable: no numba"}, 1),
                                          ({"warmup": "done", "ok": False, "compiled_in_second_pass": 2}, 1)])
def test_failed_warm_up_refuses_flights_only_when_jit_is_required(tmp_path, summary, code):
    required = pool(tmp_path / "required", max_flights=1)
    queued = required.session("q")
    _warm_up(required, summary, code=code, required=True)
    assert required.health()["ok"] is False and required.health()["kernels"]["state"] == "failed"
    with pytest.raises(RuntimeError, match="not accepting flights"):
        required.session("a").start_configured(SETUP)
    assert not queued.manager.started
    optional = pool(tmp_path / "optional", max_flights=1)
    _warm_up(optional, summary, code=code, required=False)
    assert optional.health()["ok"] and optional.health()["kernels"]["state"] == "failed"
    optional.session("a").start_configured(SETUP)
    assert optional.session("a").manager.started


def test_visitors_queued_during_a_failed_required_warm_up_get_the_reason(tmp_path):
    hosted = pool(tmp_path, max_flights=1)
    hosted.preparing_text = "preparing"
    b = hosted.session("b")
    with pytest.raises(QueuedError):
        b.start_configured(SETUP)
    hosted.preparing_text, hosted.refusal_text = None, "not accepting flights"
    hosted.tick()
    assert not b.manager.started and b.manager.error == "not accepting flights" and hosted.queue == []
