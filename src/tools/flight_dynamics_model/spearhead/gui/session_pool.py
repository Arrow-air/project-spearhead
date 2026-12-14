"""Per-visitor Flight Deck sessions for a hosted (multi-user) server.

Local use keeps one shared session (``FlightPool(shared=True)``), which is the
behaviour the Flight Deck has always had. A hosted server gives every browser
its own session: its own runner, recordings and results. Running flights are
limited to ``max_flights`` because each one is a real-time firmware and physics
process pair. Visitors beyond that wait in a first-in, first-out queue and can
watch a running flight (read-only) while they wait.

Each flight slot has its own port block, so concurrent firmware instances never
share a UDP or TCP port.
"""

from copy import deepcopy
import hashlib
from pathlib import Path
import shutil
import threading
import time

from .sitl_session import SITLManager

PORT_STRIDE = 20  # SITL serial ports use base-port .. base-port+14.


class QueuedError(RuntimeError):
    """The visitor joined the queue instead of starting immediately."""


class OwnerSession:
    """The Flight Deck page's view of one visitor; mirrors the SITLManager API."""

    def __init__(self, pool, owner, manager):
        self.pool, self.owner, self.manager = pool, owner, manager
        self.last_seen = pool.clock()
        self.queued_setup = None
        self.started_wall = None

    @property
    def root(self):
        return self.manager.root

    def touch(self):
        self.last_seen = self.pool.clock()

    def active(self):
        process = self.manager.process
        return process is not None and process.poll() is None

    # Page API -----------------------------------------------------------
    def snapshot(self, *, include_history=True):
        self.touch()
        return self.pool.snapshot_for(self, include_history=include_history)

    def start_configured(self, setup):
        self.touch()
        return self.pool.request_start(self, setup)

    def stop(self):
        self.touch()
        self.pool.cancel(self)
        return self.manager.stop()

    close = stop

    def set_mode(self, mode):
        self.touch()
        return self.manager.set_mode(mode)

    def completed_runs(self):
        return self.manager.completed_runs()

    def load_completed(self, run_id):
        self.touch()
        return self.manager.load_completed(run_id)


class FlightPool:
    """Hands out sessions, flight slots and queue places.

    ``shared=True``: every visitor gets the same session (local desktop use).
    ``shared=False``: one session per visitor id; at most ``max_flights`` run.
    """

    def __init__(self, *, shared=True, max_flights=1, binary=None, python=None, root=None,
                 port=19602, mavlink_port=16360, rc_in_port=17501, max_flight_wall_s=None,
                 idle_stop_s=None, queue_timeout_s=15.0, forget_after_s=3600.0,
                 recordings_max_age_s=None, recordings_max_bytes=None, prune_every_s=600.0,
                 manager_factory=SITLManager, clock=time.monotonic):
        if max_flights < 1:
            raise ValueError("max_flights must be at least 1")
        self.shared, self.max_flights = shared, max_flights
        self.binary, self.python = binary, python
        self.base = (port, mavlink_port, rc_in_port)
        self.max_flight_wall_s, self.idle_stop_s = max_flight_wall_s, idle_stop_s
        self.queue_timeout_s, self.forget_after_s = queue_timeout_s, forget_after_s
        self.factory, self.clock = manager_factory, clock
        self.recordings_max_age_s, self.recordings_max_bytes = recordings_max_age_s, recordings_max_bytes
        self.prune_every_s, self._last_prune = prune_every_s, None
        self.lock = threading.RLock()
        self.sessions = {}
        self.slots = [None]*max_flights  # owner id per slot, or None
        self.queue = []                  # owner ids, first in line first
        root_manager = self.factory(binary=binary, python=python, root=root,
                                    port=port, mavlink_port=mavlink_port)
        self.root = root_manager.root
        if shared:
            self.sessions["local"] = OwnerSession(self, "local", root_manager)
        self._stop_event = threading.Event()
        self._thread = None

    # Sessions -----------------------------------------------------------
    def session(self, owner):
        with self.lock:
            key = "local" if self.shared else str(owner)
            existing = self.sessions.get(key)
            if existing is None:
                digest = hashlib.sha256(key.encode()).hexdigest()[:16]
                manager = self.factory(binary=self.binary, python=self.python,
                                       root=self.root / "visitors" / digest,
                                       port=self.base[0], mavlink_port=self.base[1])
                existing = self.sessions[key] = OwnerSession(self, key, manager)
            existing.touch()
            return existing

    def ports(self, slot):
        port, mavlink, rc_in = self.base
        return port + slot*PORT_STRIDE, mavlink + slot*PORT_STRIDE, rc_in + slot*PORT_STRIDE

    # Slots and queue ----------------------------------------------------
    def _release_finished(self):
        for index, owner in enumerate(self.slots):
            session = self.sessions.get(owner)
            if owner is not None and (session is None or not session.active()):
                self.slots[index] = None

    def _launch(self, session, setup, slot):
        manager = session.manager
        if not self.shared:  # Local runs keep the ports they were configured with.
            manager.port, manager.mavlink_port, manager.rc_in_port = self.ports(slot)
        directory = manager.start_configured(setup)
        self.slots[slot] = session.owner
        session.started_wall = self.clock()
        session.queued_setup = None
        return directory

    def request_start(self, session, setup):
        """Start now if a slot is free, otherwise join the queue (QueuedError)."""
        setup.validate()
        with self.lock:
            self._release_finished()
            if session.active():
                raise RuntimeError("A SITL run is already active")
            if session.owner in self.queue:
                session.queued_setup = setup
                raise QueuedError(self.queue_text(session))
            free = [i for i, owner in enumerate(self.slots) if owner is None]
            if free and not self.queue:
                return self._launch(session, setup, free[0])
            session.queued_setup = setup
            self.queue.append(session.owner)
            raise QueuedError(self.queue_text(session))

    def cancel(self, session):
        with self.lock:
            if session.owner in self.queue:
                self.queue.remove(session.owner)
            session.queued_setup = None

    def queue_position(self, session):
        with self.lock:
            return self.queue.index(session.owner)+1 if session.owner in self.queue else None

    def queue_text(self, session):
        position = self.queue_position(session)
        busy = "The simulator is" if self.max_flights == 1 else f"All {self.max_flights} simulators are"
        return (f"{busy} busy. You are number {position} in the queue; your flight starts "
                "automatically. Keep this page open.")

    def tick(self):
        """Housekeeping: limits, queue hand-over and forgetting idle visitors."""
        now = self.clock()
        to_stop = []
        with self.lock:
            for owner in [o for o in self.slots if o is not None]:
                session = self.sessions.get(owner)
                if session is None or not session.active():
                    continue
                over_time = (self.max_flight_wall_s is not None and session.started_wall is not None
                             and now-session.started_wall > self.max_flight_wall_s)
                abandoned = self.idle_stop_s is not None and now-session.last_seen > self.idle_stop_s
                if over_time or abandoned:
                    to_stop.append(session)
        for session in to_stop:  # Stopping waits for processes; do it outside the lock.
            session.manager.stop()
        with self.lock:
            self._release_finished()
            self.queue = [o for o in self.queue
                          if o in self.sessions and now-self.sessions[o].last_seen <= self.queue_timeout_s]
            while self.queue:
                free = [i for i, owner in enumerate(self.slots) if owner is None]
                if not free:
                    break
                session = self.sessions[self.queue.pop(0)]
                if session.queued_setup is None:
                    continue
                try:
                    self._launch(session, session.queued_setup, free[0])
                except Exception as exc:  # Report on that visitor's page; keep the queue moving.
                    session.manager.error = str(exc)
                    session.queued_setup = None
            if not self.shared:
                for owner, session in list(self.sessions.items()):
                    if (owner not in self.slots and owner not in self.queue and not session.active()
                            and now-session.last_seen > self.forget_after_s):
                        del self.sessions[owner]

    def prune_recordings(self, now=None):
        """Delete visitor recordings past the age or total-size limit, oldest first.

        Only hosted servers (``shared=False``) with a limit set prune. A run that
        is flying or open on a visitor's page is kept. Returns the removed run ids.
        """
        if self.shared or (self.recordings_max_age_s is None and self.recordings_max_bytes is None):
            return []
        visitors = self.root / "visitors"
        if not visitors.is_dir():
            return []
        with self.lock:
            in_use = {Path(session.manager.observer.directory).resolve() for session in self.sessions.values()
                      if getattr(session.manager, "observer", None) is not None}
            live_roots = {Path(session.manager.root).resolve() for session in self.sessions.values()}
        runs = []
        for owner in visitors.iterdir():
            if not owner.is_dir():
                continue
            for run in owner.iterdir():
                if not run.is_dir():
                    continue
                companions = [path for path in owner.glob(run.name + ".*") if path.is_file()]
                files = [path for path in run.rglob("*") if path.is_file()] + companions
                size = sum(path.stat().st_size for path in files)
                last_write = max([run.stat().st_mtime] + [path.stat().st_mtime for path in files])
                runs.append((last_write, run, companions, size))
        runs.sort(key=lambda item: item[0])
        now = time.time() if now is None else now
        total = sum(item[3] for item in runs)
        removed = []
        for last_write, run, companions, size in runs:
            too_old = self.recordings_max_age_s is not None and now - last_write > self.recordings_max_age_s
            too_big = self.recordings_max_bytes is not None and total > self.recordings_max_bytes
            if not (too_old or too_big) or run.resolve() in in_use:
                continue
            shutil.rmtree(run, ignore_errors=True)
            for path in companions:
                path.unlink(missing_ok=True)
            total -= size
            removed.append(run.name)
        for owner in visitors.iterdir():
            if owner.is_dir() and owner.resolve() not in live_roots and not any(owner.iterdir()):
                owner.rmdir()
        if removed:
            print(f"Flight Deck: removed {len(removed)} old recordings; {total/1e6:.0f} MB kept", flush=True)
        return removed

    def start_housekeeping(self, interval_s=.5):
        if self._thread is not None:
            return
        def loop():
            while True:
                try:
                    now = time.monotonic()
                    if self._last_prune is None or now - self._last_prune >= self.prune_every_s:
                        self._last_prune = now
                        self.prune_recordings()
                    self.tick()
                except Exception:
                    pass  # Housekeeping must never take the server down.
                if self._stop_event.wait(interval_s):
                    return
        self._thread = threading.Thread(target=loop, daemon=True, name="flight-pool")
        self._thread.start()

    def close(self):
        self._stop_event.set()
        with self.lock:
            sessions = list(self.sessions.values())
            self.queue.clear()
        for session in sessions:
            session.manager.stop()

    # Views --------------------------------------------------------------
    def spectated(self, session):
        """The running flight a queued visitor watches, if any."""
        with self.lock:
            for owner in self.slots:
                if owner is not None and owner != session.owner and owner in self.sessions:
                    other = self.sessions[owner]
                    if other.active():
                        return other
        return None

    def snapshot_for(self, session, *, include_history=True):
        view = session.manager.snapshot(include_history=include_history)
        position = self.queue_position(session)
        view["queue_position"] = position
        view["queue_text"] = self.queue_text(session) if position else None
        view["spectating"] = False
        view["running_flights"] = sum(owner is not None for owner in self.slots)
        view["max_flights"] = self.max_flights
        if position and not view.get("active"):
            other = self.spectated(session)
            if other is not None:
                watched = other.manager.snapshot(include_history=include_history)
                watched.update({key: view[key] for key in
                                ("queue_position", "queue_text", "running_flights", "max_flights")})
                watched["spectating"] = True
                watched["notifications"] = deepcopy(watched.get("notifications", []))
                return watched
        return view
