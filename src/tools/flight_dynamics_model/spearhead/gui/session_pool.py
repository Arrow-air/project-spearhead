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
import os
from pathlib import Path
import re
import shutil
import threading
import time
import traceback
import uuid

from .sitl_session import SITLManager

PORT_STRIDE = 20  # SITL serial ports use base-port .. base-port+14.
# Only names the Flight Deck creates are ever deleted: a visitor folder is the
# first 16 hex digits of a hash, a run is "YYYYmmdd-HHMMSS-<8 hex>" (SITLManager.start).
VISITOR_FOLDER = re.compile(r"[0-9a-f]{16}")
RUN_ID = re.compile(r"\d{8}-\d{6}-[0-9a-f]{8}")


def log(message):
    print(f"Flight Deck: {message}", flush=True)


def log_exception(message):
    log(message + "\n" + traceback.format_exc().rstrip())


class QueuedError(RuntimeError):
    """The visitor joined the queue instead of starting immediately."""


class AlreadyQueuedError(RuntimeError):
    """A different plan was submitted while this visitor's queued plan is waiting.

    The queued plan is authoritative: a second submission (for example from a stale second tab)
    never replaces it. Leave the queue first to queue another plan.
    """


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
                 min_free_bytes=None, page_open_s=300.0, orphan_after_s=3600.0,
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
        self.prune_every_s, self.min_free_bytes = prune_every_s, min_free_bytes
        # A finished recording counts as open while its page was seen this recently.
        self.page_open_s, self.orphan_after_s = page_open_s, orphan_after_s
        self.lock = threading.RLock()
        # Held while a recording is chosen for viewing and while one is moved for
        # deletion, so a recording is never deleted between those two steps.
        self.recordings_lock = threading.RLock()
        self.sessions = {}
        self.slots = [None]*max_flights  # owner id per slot, or None
        self.queue = []                  # owner ids, first in line first
        root_manager = self.factory(binary=binary, python=python, root=root,
                                    port=port, mavlink_port=mavlink_port)
        self.root = root_manager.root
        if shared:
            root_manager.recordings_lock = self.recordings_lock
            self.sessions["local"] = OwnerSession(self, "local", root_manager)
        # Plot JSON shared by the pages of each flight; two versions per flight slot.
        from .fast_figure import FigureCache
        self.figure_cache = FigureCache(size=2*max(1, max_flights) + 2)
        # Flight starts wait (in the queue) while the numerical kernels are prepared,
        # and are refused if preparation failed; see warm_up_in_background.
        self.preparing_text = None
        self.refusal_text = None
        self.kernels = {"state": "not prepared"}
        self._stop_event = threading.Event()
        self._prune_request = threading.Event()
        self._thread = self._prune_thread = None
        self._last_tick_error = None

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
                manager.recordings_lock = self.recordings_lock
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
                self._prune_request.set()  # A finished flight may have pushed the total over.

    def check_disk_space(self):
        """Refuse a new hosted flight when the recordings disk is nearly full."""
        if self.shared or self.min_free_bytes is None:
            return
        self.root.mkdir(parents=True, exist_ok=True)
        free = shutil.disk_usage(self.root).free
        if free < self.min_free_bytes:
            self._prune_request.set()
            log(f"only {free/1e9:.1f} GB free; new flights refused until space is freed")
            raise RuntimeError("The simulation server is low on disk space. Please try again later.")

    def _launch(self, session, setup, slot):
        self.check_disk_space()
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
        setup.validate_for_launch()
        with self.lock:
            if self.refusal_text is not None:
                raise RuntimeError(self.refusal_text)
            self._release_finished()
            if session.active():
                raise RuntimeError("A SITL run is already active")
            if session.owner in self.queue:
                if session.queued_setup is not None and session.queued_setup != setup:
                    raise AlreadyQueuedError("Your queued plan is still waiting. Leave the queue to queue a different plan.")
                session.queued_setup = setup   # the same plan again: a retry, not a replacement
                raise QueuedError(self.queue_text(session))
            free = [i for i, owner in enumerate(self.slots) if owner is None]
            if free and not self.queue and self.preparing_text is None:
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
        if self.preparing_text is not None:
            return self.preparing_text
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
            if self.refusal_text is not None:
                for owner in self.queue:
                    queued = self.sessions[owner]
                    queued.queued_setup = None
                    report = getattr(queued.manager, "report_error", None)
                    if report is not None:
                        report(self.refusal_text)
                    else:
                        queued.manager.error = self.refusal_text
                self.queue = []
            while self.queue and self.preparing_text is None:
                free = [i for i, owner in enumerate(self.slots) if owner is None]
                if not free:
                    break
                session = self.sessions[self.queue.pop(0)]
                if session.queued_setup is None:
                    continue
                try:
                    self._launch(session, session.queued_setup, free[0])
                except Exception as exc:  # Report on that visitor's page; keep the queue moving.
                    session.queued_setup = None
                    report = getattr(session.manager, "report_error", None)
                    if report is not None:
                        report(str(exc))
                    else:
                        session.manager.error = str(exc)
                    log(f"queued flight could not start: {exc}")
            if not self.shared:
                for owner, session in list(self.sessions.items()):
                    if (owner not in self.slots and owner not in self.queue and not session.active()
                            and now-session.last_seen > self.forget_after_s):
                        del self.sessions[owner]

    def _open_recordings(self, now):
        """Run folders that are flying, or finished and on a page seen recently."""
        with self.lock:
            return {Path(session.manager.observer.directory).resolve() for session in self.sessions.values()
                    if getattr(session.manager, "observer", None) is not None
                    and (session.active() or now - session.last_seen <= self.page_open_s)}

    def _empty_trash(self, trash):
        if not trash.is_dir():
            return
        for entry in trash.iterdir():
            errors = []
            shutil.rmtree(entry, onerror=lambda function, path, info: errors.append(f"{path}: {info[1]}"))
            if errors:
                log(f"could not delete {entry.name} yet ({len(errors)} errors, first: {errors[0]}); will retry")

    def _move_to_trash(self, trash, owner, run, members):
        """Move a run folder and its side files out of view; False if the folder could not move."""
        folder = owner / run
        if not RUN_ID.fullmatch(run) or folder.parent != owner or folder.resolve().parent != owner.resolve():
            raise ValueError(f"refusing to delete {folder}: not a recording")
        target = trash / f"{owner.name}-{run}-{uuid.uuid4().hex[:6]}"
        target.mkdir(parents=True)
        if folder.is_dir():
            try:
                os.rename(folder, target / run)
            except OSError as exc:
                log(f"could not remove recording {run}: {exc}")
                target.rmdir()
                return False
        for path in members:
            if path != folder:
                try:
                    os.rename(path, target / path.name)
                except FileNotFoundError:
                    pass
                except OSError as exc:
                    log(f"could not remove {path.name}: {exc}")
        return True

    def prune_recordings(self, now=None):
        """Delete visitor recordings past the age or total-size limit, oldest first.

        Only hosted servers (``shared=False``) with a limit set prune. A run that
        is flying, or finished and on a page seen within ``page_open_s``, is kept.
        Side files of runs whose folder was never created are deleted after
        ``orphan_after_s``. Returns the removed run ids.
        """
        if self.shared or (self.recordings_max_age_s is None and self.recordings_max_bytes is None):
            return []
        visitors, trash = self.root / "visitors", self.root / ".trash"
        self._empty_trash(trash)  # Leftovers of an earlier pass.
        if not visitors.is_dir():
            return []
        wall_now = time.time() if now is None else now
        runs = []  # (last write, owner folder, run id, member paths, bytes, has folder)
        for owner in visitors.iterdir():
            if not owner.is_dir() or not VISITOR_FOLDER.fullmatch(owner.name):
                continue
            groups = {}
            for path in owner.iterdir():
                run = path.name.split(".", 1)[0]
                if RUN_ID.fullmatch(run):  # Anything else (hidden files, stray names) is left alone.
                    groups.setdefault(run, []).append(path)
            for run, members in groups.items():
                folder = owner / run
                files = [path for path in members if path.is_file()]
                if folder.is_dir():
                    files += [path for path in folder.rglob("*") if path.is_file()]
                try:
                    size = sum(path.stat().st_size for path in files)
                    last_write = max([path.stat().st_mtime for path in files + members])
                except (FileNotFoundError, ValueError):
                    continue  # Changed while scanning; the next pass sees it.
                runs.append((last_write, owner, run, members, size, folder.is_dir()))
        runs.sort(key=lambda item: item[0])
        total = sum(item[4] for item in runs)
        removed, kept_open = [], 0
        for last_write, owner, run, members, size, has_folder in runs:
            age = wall_now - last_write
            too_old = self.recordings_max_age_s is not None and age > self.recordings_max_age_s
            too_big = self.recordings_max_bytes is not None and total > self.recordings_max_bytes
            orphan = not has_folder and age > self.orphan_after_s
            if not (too_old or too_big or orphan):
                continue
            with self.recordings_lock:  # Viewing a recording takes the same lock.
                if (owner / run).resolve() in self._open_recordings(self.clock()):
                    kept_open += size
                    continue
                if not self._move_to_trash(trash, owner, run, members):
                    continue
            total -= size
            removed.append(run)
        self._empty_trash(trash)
        with self.lock:
            live_roots = {Path(session.manager.root).resolve() for session in self.sessions.values()}
            for session in self.sessions.values():
                invalidate = getattr(session.manager, "invalidate_recordings", None)
                if removed and invalidate is not None:
                    invalidate()
        for owner in visitors.iterdir():
            try:
                if (VISITOR_FOLDER.fullmatch(owner.name) and owner.is_dir() and owner.resolve() not in live_roots
                        and not any(owner.iterdir())):
                    owner.rmdir()
            except OSError:
                pass  # A visitor started a flight meanwhile.
        if removed:
            log(f"removed {len(removed)} old recordings; {total/1e6:.0f} MB kept")
        if self.recordings_max_bytes is not None and total > self.recordings_max_bytes:
            log(f"recordings use {total/1e6:.0f} MB, above the {self.recordings_max_bytes/1e6:.0f} MB limit; "
                f"{kept_open/1e6:.0f} MB are flying or open on a page and were kept")
        return removed

    def start_housekeeping(self, interval_s=.5):
        """Queue and limit checks every ``interval_s``; recording cleanup on its own thread."""
        if self._thread is not None:
            return
        def housekeeping():
            while not self._stop_event.is_set():
                try:
                    self.tick()
                    self._last_tick_error = None
                except Exception as exc:  # Housekeeping must never take the server down.
                    if repr(exc) != self._last_tick_error:  # Log each new problem once.
                        self._last_tick_error = repr(exc)
                        log_exception("housekeeping failed")
                self._stop_event.wait(interval_s)
        def cleanup():
            wait = 0.0
            while not self._stop_event.is_set():
                self._prune_request.wait(wait)
                self._prune_request.clear()
                if self._stop_event.is_set():
                    return
                try:
                    self.prune_recordings()
                    wait = self.prune_every_s
                except Exception:
                    log_exception("recording cleanup failed; retrying in 60 s")
                    wait = min(60.0, self.prune_every_s)
        self._thread = threading.Thread(target=housekeeping, daemon=True, name="flight-pool")
        self._thread.start()
        if not self.shared and (self.recordings_max_age_s is not None or self.recordings_max_bytes is not None):
            self._prune_thread = threading.Thread(target=cleanup, daemon=True, name="flight-recordings")
            self._prune_thread.start()

    def close(self):
        self._stop_event.set()
        self._prune_request.set()
        with self.lock:
            sessions = list(self.sessions.values())
            self.queue.clear()
        for session in sessions:
            session.manager.stop()

    def health(self):
        """Cheap status for the container health check: never builds a page or a session."""
        with self.lock:
            running = sum(owner is not None for owner in self.slots)
            queued = len(self.queue)
        writable = True
        try:
            self.root.mkdir(parents=True, exist_ok=True)
            probe = self.root / f".health-{uuid.uuid4().hex[:8]}"
            probe.write_bytes(b"ok")
            probe.unlink()
        except OSError:
            writable = False
        free = shutil.disk_usage(self.root).free if self.root.exists() else None
        return {"ok": writable and self.refusal_text is None, "recordings_writable": writable,
                "free_gb": None if free is None else round(free/1e9, 1),
                "running_flights": running, "max_flights": self.max_flights, "queued": queued,
                "kernels": dict(self.kernels)}

    # Kernel preparation -------------------------------------------------
    def warm_up_in_background(self, command, *, env=None, cwd=None, timeout_s=600.0, required=False):
        """Run ``command`` (python -m spearhead.sitl.warmup) while flight starts wait.

        Visitors who press Start meanwhile join the queue with a "preparing" message;
        their flights start when it finishes. If it fails and ``required`` is set
        (SPEARHEAD_JIT=required), flights are refused and /healthz reports not ok, so
        the server is never presented as working at a fraction of its speed; otherwise
        flights start anyway (with interpreted kernels if those are what work).
        """
        import json
        import subprocess
        with self.lock:
            self.preparing_text = ("The simulator is preparing its numerical models. "
                                   "Your flight starts automatically in a moment. Keep this page open.")
            self.kernels = {"state": "preparing", "started": time.time()}
        log("kernel warm-up started")

        def run():
            started = self.clock()
            summary, lines = None, []
            try:
                process = subprocess.Popen(command, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
                                           env=env, cwd=cwd)
                timer = threading.Timer(timeout_s, process.kill)
                timer.start()
                try:
                    for line in process.stdout:
                        lines.append(line.rstrip())
                        try:
                            entry = json.loads(line)
                        except ValueError:
                            continue
                        if entry.get("warmup") in ("done", "failed"):
                            summary = entry
                    code = process.wait()
                finally:
                    timer.cancel()
            except Exception as exc:  # could not even start the process
                code, summary = None, {"warmup": "failed", "error": repr(exc)}
            seconds = round(self.clock()-started, 1)
            ok = code == 0 and summary is not None and summary.get("ok")
            state = {"state": "ready" if ok else "failed", "seconds": seconds,
                     **{key: summary.get(key) for key in ("mode", "reason", "error", "kernels_used", "compiled",
                                                          "loaded_from_cache", "compiled_in_second_pass")
                        if summary and key in summary}}
            with self.lock:
                self.kernels = state
                self.preparing_text = None
                if not ok and required:
                    self.refusal_text = ("The simulator could not prepare its numerical models and is not "
                                         "accepting flights. Please try again later.")
            if ok:
                log(f"kernel warm-up done in {seconds} s: {state.get('mode')} ({state.get('reason')}), "
                    f"{state.get('compiled')} compiled, {state.get('loaded_from_cache')} from cache")
            else:
                tail = " | ".join(lines[-5:])
                log(f"kernel warm-up FAILED after {seconds} s (exit {code}): {tail}" +
                    ("; flights refused (SPEARHEAD_JIT=required)" if required else "; flights allowed"))

        threading.Thread(target=run, name="kernel-warmup", daemon=True).start()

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
