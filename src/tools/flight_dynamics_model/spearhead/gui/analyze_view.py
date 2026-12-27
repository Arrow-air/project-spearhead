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


def _runs(directory):
    """A small process-wide cache of opened recordings (memory-mapped; a few KB each)."""
    meta = Path(directory) / ra.INDEX_DIR / "meta.json"
    key = (str(directory), meta.stat().st_mtime_ns)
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
    from starlette.requests import Request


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
            run = _runs(job["directory"])
        except (OSError, ValueError, KeyError):
            raise HTTPException(status_code=410, detail="This recording is no longer available.")
        lines = (run.csv_lines(job["signals"], job["a"], job["b"]) if job["signals"] is not None
                 else fdm_wide_csv(run, job["a"], job["b"]))
        return StreamingResponse(lines, media_type="text/csv; charset=utf-8",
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


def fdm_wide_csv(run, a, b):
    """All FDM channels over [a, b], one row per native truth sample (Overview export)."""
    import numpy as np
    lo, hi = min(a, b), max(a, b)
    names = ra.FDM_NAMES
    header = ["analysis_time_s", "simulation_time_s"] + [f"{n} ({c['unit'] or '-'}; {c['source']})"
                                                        for n, c in zip(names, run.meta["channels"])]
    yield ",".join(h.replace(",", " ") for h in header) + "\n"
    t = run._time
    i0, i1 = int(np.searchsorted(t, lo, "left")), int(np.searchsorted(t, hi, "right"))
    block = 4096
    for start in range(i0, i1, block):
        rows = np.asarray(run._fdm[start:min(i1, start+block)])
        for k, row in enumerate(rows):
            values = ["" if not math.isfinite(v) else repr(float(v)) for v in row[:len(names)]]
            yield f"{float(t[start+k])!r},{float(row[ra.TIME_COLUMN])!r}," + ",".join(values) + "\n"


def _clean_float(value, default):
    return float(value) if isinstance(value, (int, float)) and not isinstance(value, bool) and math.isfinite(value) else default


def _signals(value, limit=24):
    if value is None:
        return None
    if not isinstance(value, list):
        raise ValueError("signals must be a list")
    out = []
    for item in value[:limit]:
        if isinstance(item, str) and 0 < len(item) <= 120:
            out.append(item)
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
            raise LookupError("Select a recording.")
        directory = self._paths().get(run_id)
        if directory is None:
            raise LookupError("This recording is not available (it may have been removed).")
        observer = getattr(getattr(self.manager, "manager", self.manager), "observer", None)
        process = getattr(getattr(self.manager, "manager", self.manager), "process", None)
        if (observer is not None and process is not None and process.poll() is None
                and Path(observer.directory).resolve() == Path(directory).resolve()):
            raise LookupError("This flight is still running; analyze it after it ends.")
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
            if kind in ("overview", "group", "exact", "catalog", "plot", "stats", "csv", "fly"):
                if not ra.RunAnalysis.stage_ready(directory, "fdm"):
                    if kind == "overview":
                        self.reply(rid, kind, {"indexing": True})
                    await asyncio.to_thread(ra.ensure_stage, directory, "fdm")
                    forget(directory)
            if kind in ("catalog", "plot", "stats", "csv") and ra._logs(directory) and not ra.RunAnalysis.stage_ready(directory, "dataflash"):
                if kind == "catalog":
                    self.reply(rid, kind, {"indexing": True})
                await asyncio.to_thread(ra.ensure_stage, directory, "dataflash")
                forget(directory)
            if kind == "fly":
                message = await self.on_view_in_fly(request.get("run"), directory, _clean_float(request.get("at"), 0.))
                self.reply(rid, kind, {"message": message})
                return
            payload = await asyncio.to_thread(self.query, kind, directory, request)
        except LookupError as exc:
            payload = {"error": str(exc)}
        except (FileNotFoundError, OSError):
            payload = {"error": "This recording is no longer available."}
        except RuntimeError as exc:
            payload = {"error": f"Analysis unavailable: {exc}"}
        except (ValueError, KeyError, TypeError) as exc:
            payload = {"error": f"Request not understood: {exc}"}
        self.reply(rid, kind, payload)

    def query(self, kind, directory, request):
        run = _runs(directory)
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
            return run.catalog()
        signals = _signals(request.get("signals"))
        if kind == "plot":
            return {"series": run.plot(signals, _clean_float(request.get("left"), 0.), _clean_float(request.get("right"), 1.),
                                       int(_clean_float(request.get("width"), 900)))}
        if kind == "stats":
            return {"stats": run.stats(signals, _clean_float(request.get("a"), 0.), _clean_float(request.get("b"), 0.))}
        if kind == "csv":
            token = secrets.token_urlsafe(24)
            a, b = _clean_float(request.get("a"), 0.), _clean_float(request.get("b"), 0.)
            suffix = "AB" if signals is not None else "FDM"
            filename = f"Spearhead-{directory.name}-{suffix}.csv"
            with _exports_lock:
                _exports[token] = {"directory": str(directory), "signals": signals, "a": a, "b": b, "filename": filename,
                                   "expires": time.monotonic() + EXPORT_TTL_S, "browser": self.browser}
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
