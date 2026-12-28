"""Analyze view of the Flight Deck: owner-scoped requests from analyze_view.js to recording_analysis.

Every request names a run id; it is resolved only through the requesting visitor's own recording
list (the same list Recorded flights uses), so a page can never read another visitor's recording or
an arbitrary path. Heavy work (indexing) runs in a worker process, queries in a thread; replies go
back to the requesting page only. CSV downloads use single-use, short-lived tokens that are handed
to that page; the route streams native samples and never exposes a path.
"""

from __future__ import annotations

import asyncio
import math
import secrets
import sys
import threading
import time
from collections import OrderedDict
from pathlib import Path

from .. import recording_analysis as ra

EXPORT_PATH = "/flight-deck/analysis/export/"
EXPORT_TTL_S = 120
_exports = {}
_exports_lock = threading.Lock()
_route_registered = False
_runs_cache = OrderedDict()
_runs_lock = threading.Lock()
# Bytes per response body chunk. Rows are joined into chunks of at least this size (a single row
# longer than this is sent whole), so the route makes one thread hop and one socket write per chunk
# instead of per row; memory per download stays near one chunk.
EXPORT_CHUNK_BYTES = 64 * 1024
PROGRESS_INTERVAL_S = .5            # how often a waiting page is told the index job's state
_open_exports = 0  # export bodies started and not yet closed (tests check cleanup on disconnect)
# Signals per plot, statistics or export request: the server's limit, published to the page.
MAX_SIGNALS = 24
MAX_PER_PLOT = 6


class RequestError(ValueError):
    """A request the page should not have sent; the message is safe to show."""


class RecordingUnavailable(RequestError, LookupError):
    """The run id is not one of this visitor's completed recordings (message safe to show)."""


def _runs(directory):
    """A small process-wide cache of opened recordings (memory-mapped; a few KB each), keyed by
    the published index (its meta.json inode and mtime), so a rebuilt index is never served stale."""
    meta = Path(directory) / ra.INDEX_DIR / "meta.json"
    st = meta.stat()
    key = (str(directory), st.st_ino, st.st_mtime_ns)
    with _runs_lock:
        run = _runs_cache.get(key)
        if run is not None:
            _runs_cache.move_to_end(key)
            return run
    run = ra.RunAnalysis(directory)
    with _runs_lock:
        for old in [k for k in _runs_cache if k[0] == key[0]]:
            _runs_cache.pop(old)
        _runs_cache[key] = run
        while len(_runs_cache) > 8:
            _runs_cache.popitem(last=False)
    return run


def forget_quietly(run_id, controller):
    try:
        directory = controller._paths().get(run_id)
    except Exception:
        return
    if directory is not None:
        forget(directory)


def forget(directory):
    with _runs_lock:
        for key in [k for k in _runs_cache if k[0] == str(directory)]:
            _runs_cache.pop(key)
    ra.SERIES_CACHE.drop(str(Path(directory).resolve()))


def register_export_route(app):
    """The CSV route (once per process). Tokens come only from an owner's own page."""
    global _route_registered
    if _route_registered:
        return
    _route_registered = True
    from fastapi import HTTPException
    from fastapi.responses import StreamingResponse
    from starlette.concurrency import run_in_threadpool
    from starlette.requests import Request

    class ExportResponse(StreamingResponse):
        """Closes the body when the stream ends for any reason, including a client disconnect."""

        async def stream_response(self, send):
            try:
                await super().stream_response(send)
            finally:
                await self.body_iterator.aclose()

    async def export_body(chunks):
        """Produce each chunk in a worker thread (the event loop never runs CSV formatting) and
        close the generator, releasing its recording, however the response ends."""
        global _open_exports
        _open_exports += 1
        try:
            while True:
                chunk = await run_in_threadpool(next, chunks, None)
                if chunk is None:
                    return
                yield chunk
        finally:
            # Cancellation waits for a running next() to return, so the generator is idle here.
            chunks.close()
            _open_exports -= 1

    def analysis_export(token: str, request):
        now = time.monotonic()
        with _exports_lock:
            for key in [k for k, v in _exports.items() if v["expires"] < now]:
                _exports.pop(key)
            job = _exports.get(token)
            # The link works once, and only in the browser that asked for it (hosted: one visitor).
            if job is not None and job["browser"] is not None and _browser(request) != job["browser"]:
                job = None
            else:
                _exports.pop(token, None)
        if job is None:
            raise HTTPException(status_code=404, detail="This export link has expired. Export again.")
        try:
            if not ra.RunAnalysis.stage_ready(job["directory"], "fdm" if job["signals"] is None else "dataflash"):
                raise HTTPException(status_code=410, detail="This recording changed since the export was requested. Export again.")
            run = _runs(job["directory"])
            if run.build_id != job["build_id"]:
                raise HTTPException(status_code=410, detail="This recording changed since the export was requested. Export again.")
        except (OSError, ValueError, KeyError, ra.AnalysisError):
            raise HTTPException(status_code=410, detail="This recording is no longer available.")
        lines = (run.csv_lines(job["signals"], job["a"], job["b"]) if job["signals"] is not None
                 else fdm_wide_csv(run, job["a"], job["b"]))
        return ExportResponse(export_body(csv_chunks(lines)), media_type="text/csv; charset=utf-8",
                              headers={"Content-Disposition": f'attachment; filename="{job["filename"]}"',
                                       "Cache-Control": "no-store"})

    # This module uses postponed annotations; give FastAPI the real types before registering.
    analysis_export.__annotations__ = {"token": str, "request": Request}
    app.get(EXPORT_PATH + "{token}")(analysis_export)


def _browser(request):
    """The NiceGUI browser id of a plain HTTP request (None without a session)."""
    try:
        return request.session.get("id")
    except (AssertionError, AttributeError):
        return None


def csv_chunks(lines, size=None):
    """UTF-8 bytes of ``lines`` joined into chunks of at least ``size`` bytes (the last may be
    shorter). The concatenation equals the encoded lines exactly; whole lines are encoded, so a
    multi-byte character is never split. Closing the result closes ``lines``."""
    size = EXPORT_CHUNK_BYTES if size is None else size
    parts, length = [], 0
    try:
        for line in lines:
            data = line.encode("utf-8")
            parts.append(data)
            length += len(data)
            if length >= size:
                yield b"".join(parts)
                parts, length = [], 0
        if parts:
            yield b"".join(parts)
    finally:
        close = getattr(lines, "close", None)
        if close is not None:
            close()


def fdm_wide_csv(run, a, b):
    """All FDM channels over [a, b], one row per native truth sample (Overview export)."""
    import numpy as np
    lo, hi = min(a, b), max(a, b)
    names = ra.FDM_NAMES
    header = ["analysis_time_s", "simulation_time_s"] + [f"{n} ({c['unit'] or '-'}; {c['source']})"
                                                        for n, c in zip(names, run.meta["channels"])]
    yield ",".join(h.replace(",", " ") for h in header) + "\n"
    t = run._time
    i0, i1 = ra.interval_indices(t, lo, hi)
    block = 4096
    for start in range(i0, i1, block):
        rows = np.asarray(run._fdm[start:min(i1, start+block)])
        for k, row in enumerate(rows):
            values = ["" if not math.isfinite(v) else repr(float(v)) for v in row[:len(names)]]
            yield f"{float(t[start+k]):.9f},{float(row[ra.TIME_COLUMN])!r}," + ",".join(values) + "\n"


def _clean_float(value, default):
    return float(value) if isinstance(value, (int, float)) and not isinstance(value, bool) and math.isfinite(value) else default


def _signals(value, limit=MAX_SIGNALS):
    """The requested signal names, duplicates removed in order. Never truncated: a request over
    the limit, or with an invalid name, is refused as a whole."""
    if value is None:
        return None
    if not isinstance(value, list) or len(value) > 4 * limit:
        raise RequestError("The signal list is not valid.")
    out = []
    for item in value:
        if not isinstance(item, str) or not 0 < len(item) <= 120:
            raise RequestError("The signal list is not valid.")
        if item not in out:
            out.append(item)
    if len(out) > limit:
        raise RequestError(f"{len(out)} signals requested; at most {limit} at a time. Remove some signals or plots.")
    return out


class AnalyzeController:
    """Serves one page's Analyze requests for that page's visitor only."""

    def __init__(self, element, manager, *, on_view_in_fly, browser=None):
        self.element, self.manager, self.on_view_in_fly = element, manager, on_view_in_fly
        self.browser = browser          # downloads are honoured only for this browser id
        element.on("request", self.handle)

    def _paths(self):
        base = getattr(self.manager, "manager", self.manager)        # OwnerSession -> its SITLManager
        return base._recording_paths()

    def resolve(self, run_id):
        if not isinstance(run_id, str) or not run_id:
            raise RecordingUnavailable("Select a recording.")
        directory = self._paths().get(run_id)
        if directory is None:
            raise RecordingUnavailable("This recording is not available (it may have been removed).")
        observer = getattr(getattr(self.manager, "manager", self.manager), "observer", None)
        process = getattr(getattr(self.manager, "manager", self.manager), "process", None)
        if (observer is not None and process is not None and process.poll() is None
                and Path(observer.directory).resolve() == Path(directory).resolve()):
            raise RecordingUnavailable("This flight is still running; analyze it after it ends.")
        return Path(directory)

    def reply(self, rid, kind, payload):
        self.element.run_method("receive", rid, kind, payload)

    async def handle(self, event):
        request = event.args if isinstance(event.args, dict) else {}
        rid, kind = request.get("id"), request.get("kind")
        if not isinstance(rid, int) or kind not in ("overview", "group", "exact", "catalog", "plot", "stats", "csv", "fly"):
            return
        try:
            directory = self.resolve(request.get("run"))
            if not ra.RunAnalysis.stage_ready(directory, "fdm"):
                # The report is readable now: the page shows the outcome while the index builds.
                summary = await asyncio.to_thread(ra.recording_summary, directory) if kind == "overview" else None
                await self._prepare(rid, kind, directory, "fdm", summary, progress=kind in ("overview", "catalog"))
            # Checked even when no log is present now: a log removed since indexing makes it stale.
            if kind in ("catalog", "plot", "stats", "csv") and not ra.RunAnalysis.stage_ready(directory, "dataflash"):
                await self._prepare(rid, kind, directory, "dataflash", None, progress=kind == "catalog")
            if kind == "fly":
                message = await self.on_view_in_fly(request.get("run"), directory, _clean_float(request.get("at"), 0.))
                self.reply(rid, kind, {"message": message})
                return
            payload = await asyncio.to_thread(self.query, kind, directory, request)
        except RequestError as exc:                          # our own visitor-safe messages only
            payload = {"error": str(exc)}
        except ra.AnalysisError as exc:
            payload = {"error": f"Analysis unavailable: {exc}"}
        except FileNotFoundError:
            forget_quietly(request.get("run"), self)
            payload = {"error": "This recording is no longer available."}
        except Exception as exc:                               # details to the server log only
            print(f"Flight Deck analysis request failed ({kind}): {exc!r}", file=sys.stderr, flush=True)
            payload = {"error": "This request could not be completed."}
        self.reply(rid, kind, payload)

    async def _prepare(self, rid, kind, directory, stage, summary, *, progress):
        """Build ``stage`` (shared with any other request for it), telling the page the measured
        state while it waits: queued behind other recordings, or the worker's phase and progress.

        The job is queued before its state is first read, so a page is never told that nothing is
        happening; a job that has already ended sends no preparation message at all.
        """
        job = await asyncio.to_thread(ra.request_stage, directory, stage)
        if job is None:                                 # became ready meanwhile
            forget(directory)
            return
        waiting = asyncio.create_task(asyncio.to_thread(ra.wait_stage, job, directory, stage))
        last = None
        while True:
            if progress:
                state = await asyncio.to_thread(ra.job_status, job)   # reads the progress file
                if state != last and state.get("state") in ("queued", "running"):
                    self.reply(rid, kind, {"preparing": True, "stage": stage, "status": state,
                                           **({"summary": summary} if summary is not None else {})})
                    last = state
            done, _ = await asyncio.wait({waiting}, timeout=PROGRESS_INTERVAL_S)
            if done:
                break
        waiting.result()                                # raises the job's visitor-safe error
        forget(directory)

    def query(self, kind, directory, request):
        try:
            run = _runs(directory)
        except (ra.AnalysisError, ValueError, KeyError, OSError) as exc:
            # A damaged or partial index: drop it, so the next look rebuilds it.
            print(f"Flight Deck analysis: index of {directory.name} unreadable ({exc!r}); rebuilding", file=sys.stderr, flush=True)
            forget(directory)
            ra.invalidate(directory)
            raise ra.AnalysisError("The analysis index was damaged and is being rebuilt; try again.")
        if kind == "overview":
            return {**run.overview(), "dataflash_logs": len(ra._logs(directory)), "run": directory.name}
        if kind in ("group", "exact"):
            group = request.get("group")
            names = list(ra.OVERVIEW_GROUPS.get(group, ra.OVERVIEW_GROUPS["Flight"]))
            ids = ["FDM." + n for n in names]
            if kind == "exact":
                values = run.values_at(ids, _clean_float(request.get("at"), 0.))
                return {"values": {n: values[i] for n, i in zip(names, ids)}}
            w0, w1 = run.meta["window"]["start_s"], run.meta["window"]["end_s"]
            series = run.plot(ids, _clean_float(request.get("left"), w0), _clean_float(request.get("right"), w1),
                              int(_clean_float(request.get("width"), 900)))
            return {"signals": names, "series": {n: series[i] for n, i in zip(names, ids)}}
        if kind == "catalog":
            return {**run.catalog(), "max_signals": MAX_SIGNALS, "max_per_plot": MAX_PER_PLOT}
        signals = _signals(request.get("signals"))
        if kind == "plot":
            return {"series": run.plot(signals, _clean_float(request.get("left"), 0.), _clean_float(request.get("right"), 1.),
                                       int(_clean_float(request.get("width"), 900)))}
        if kind == "stats":
            return {"stats": run.stats(signals, _clean_float(request.get("a"), 0.), _clean_float(request.get("b"), 0.))}
        if kind == "csv":
            for signal in signals or []:            # every requested signal is exported, or none
                try:
                    run._parse_signal(signal)
                except KeyError:
                    raise RequestError(f"{signal} is not in this recording; nothing was exported.")
            token = secrets.token_urlsafe(24)
            a, b = _clean_float(request.get("a"), 0.), _clean_float(request.get("b"), 0.)
            suffix = "AB" if signals is not None else "FDM"
            filename = f"Spearhead-{directory.name}-{suffix}.csv"
            with _exports_lock:
                _exports[token] = {"directory": str(directory), "signals": signals, "a": a, "b": b, "filename": filename,
                                   "expires": time.monotonic() + EXPORT_TTL_S, "browser": self.browser,
                                   "build_id": run.build_id}
            return {"url": EXPORT_PATH + token, "filename": filename}
        raise ValueError(kind)


_ELEMENT = None


def analyze_element():
    """The AnalyzeView element class, defined once per process (NiceGUI imported on first use)."""
    global _ELEMENT
    if _ELEMENT is not None:
        return _ELEMENT
    from nicegui.element import Element

    class AnalyzeView(Element, component="analyze_view.js"):
        """Overview and Data Explorer (canvas); data only on request."""

        def __init__(self):
            super().__init__()
            self._props["config"] = {}

        def configure(self, config):
            if config != self._props["config"]:
                self._props["config"] = config
                self.update()
    _ELEMENT = AnalyzeView
    return _ELEMENT
