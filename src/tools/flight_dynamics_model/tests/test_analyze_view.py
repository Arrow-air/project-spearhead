"""Analyze view: owner-only resolution, CSV export tokens and the browser helpers."""

import json
import shutil
import subprocess
from pathlib import Path

import pytest

from analysis_fixtures import write_recording
from spearhead import recording_analysis as ra

GUI = Path(ra.__file__).parent / "gui"


# ------------------------------------------------------------------------------- owner scope

class FakeManager:
    def __init__(self, root):
        self.root, self.process, self.observer = Path(root), None, None

    def _recording_paths(self):
        return {p.parent.name: p.parent for p in sorted(self.root.glob("*/report.json"))}


def test_requests_resolve_only_the_visitors_own_recordings(tmp_path):
    from spearhead.gui.analyze_view import AnalyzeController
    write_recording(tmp_path / "a" / "run-a")
    write_recording(tmp_path / "b" / "run-b")

    class Element:
        def on(self, *args):
            pass
    a = AnalyzeController(Element(), FakeManager(tmp_path / "a"), on_view_in_fly=None)
    assert a.resolve("run-a").name == "run-a"
    for bad in ("run-b", "../b/run-b", "/etc", "", None, 3):
        with pytest.raises(LookupError):
            a.resolve(bad)


def test_export_tokens_are_single_use_and_expire(tmp_path):
    pytest.importorskip("fastapi")
    from fastapi import FastAPI
    from fastapi.testclient import TestClient
    from spearhead.gui import analyze_view
    directory, _ = write_recording(tmp_path / "run")
    ra.build_stage(directory, "dataflash")
    app = FastAPI()
    analyze_view._route_registered = False
    analyze_view.register_export_route(app)
    client = TestClient(app)

    class Element:
        def on(self, *args):
            pass
    controller = analyze_view.AnalyzeController(Element(), FakeManager(tmp_path), on_view_in_fly=None)
    reply = controller.query("csv", directory, {"signals": ["FDM.TAS"], "a": 0, "b": 1})
    first = client.get(reply["url"])
    assert first.status_code == 200 and first.text.startswith("analysis_time_s,") and str(tmp_path) not in first.text
    assert client.get(reply["url"]).status_code == 404                         # single use
    wide = controller.query("csv", directory, {"signals": None, "a": 0, "b": 1})
    text = client.get(wide["url"]).text
    assert text.splitlines()[0].startswith("analysis_time_s,simulation_time_s,TAS (m/s; FDM truth)") and len(text.splitlines()) == 22
    old = controller.query("csv", directory, {"signals": ["FDM.TAS"], "a": 0, "b": 1})
    analyze_view._exports[old["url"].rsplit("/", 1)[1]]["expires"] = 0
    assert client.get(old["url"]).status_code == 404
    assert client.get(analyze_view.EXPORT_PATH + "guess").status_code == 404


def test_export_links_work_only_in_the_browser_that_asked(tmp_path):
    pytest.importorskip("fastapi")
    pytest.importorskip("itsdangerous")
    from fastapi import FastAPI, Request
    from fastapi.testclient import TestClient
    from starlette.middleware.sessions import SessionMiddleware
    from spearhead.gui import analyze_view
    directory, _ = write_recording(tmp_path / "run")
    ra.build_stage(directory, "dataflash")
    app = FastAPI()

    @app.get("/as/{browser}")
    def login(browser: str, request: Request):
        request.session["id"] = browser            # what NiceGUI stores as app.storage.browser["id"]
        return {}
    analyze_view._route_registered = False
    analyze_view.register_export_route(app)
    app.add_middleware(SessionMiddleware, secret_key="test")

    class Element:
        def on(self, *args):
            pass
    controller = analyze_view.AnalyzeController(Element(), FakeManager(tmp_path), on_view_in_fly=None, browser="visitor-a")
    url = controller.query("csv", directory, {"signals": ["FDM.TAS"], "a": 0, "b": 1})["url"]
    other, owner = TestClient(app), TestClient(app)
    other.get("/as/visitor-b")
    owner.get("/as/visitor-a")
    assert other.get(url).status_code == 404                  # another visitor holding the link
    assert TestClient(app).get(url).status_code == 404        # no browser session at all
    assert owner.get(url).status_code == 200                  # the visitor who exported
    assert owner.get(url).status_code == 404                  # and only once


def test_csv_chunks_are_the_encoded_lines_exactly():
    from spearhead.gui.analyze_view import csv_chunks
    lines = ["analysis_time_s,signal,unit\n", "0.000000000,ATT.Roll,°\n", "", "1.5,x,µs ü 中\n",
             "2," + "y" * 300 + "\n", "3,z,m\n"]
    expected = "".join(lines).encode("utf-8")
    for size in (1, 7, 64, 1000, 64 * 1024):
        chunks = list(csv_chunks(iter(lines), size))
        assert b"".join(chunks) == expected
        assert all(len(c) >= size for c in chunks[:-1])                      # bounded count of hops
        assert all(c.decode("utf-8") for c in chunks)                         # no split characters
    closed = []

    def rows():
        try:
            while True:
                yield "row\n"
        finally:
            closed.append(True)
    chunks = csv_chunks(rows(), 16)
    assert next(chunks) == b"row\n" * 4
    chunks.close()
    assert closed == [True]                                                  # closing reaches the source


def test_export_bytes_match_the_rows_for_any_chunk_size(tmp_path, monkeypatch):
    pytest.importorskip("fastapi")
    from fastapi import FastAPI
    from fastapi.testclient import TestClient
    from spearhead.gui import analyze_view
    directory, _ = write_recording(tmp_path / "run")
    ra.build_stage(directory, "dataflash")
    app = FastAPI()
    analyze_view._route_registered = False
    analyze_view.register_export_route(app)
    client = TestClient(app)

    class Element:
        def on(self, *args):
            pass
    controller = analyze_view.AnalyzeController(Element(), FakeManager(tmp_path), on_view_in_fly=None)
    run = analyze_view._runs(directory)
    signals = ["FDM.TAS", "ATT.Roll", "ATT.Pitch"]
    expected = {"long": "".join(run.csv_lines(signals, 0, 1)).encode(),
                "wide": "".join(analyze_view.fdm_wide_csv(run, 0, 1)).encode()}
    for size in (1, 100, analyze_view.EXPORT_CHUNK_BYTES):
        monkeypatch.setattr(analyze_view, "EXPORT_CHUNK_BYTES", size)
        for kind, chosen in (("long", signals), ("wide", None)):
            reply = client.get(controller.query("csv", directory, {"signals": chosen, "a": 0, "b": 1})["url"])
            assert reply.status_code == 200 and reply.content == expected[kind]
            assert reply.headers["content-type"] == "text/csv; charset=utf-8"
    assert analyze_view._open_exports == 0


def test_export_body_is_closed_when_the_client_disconnects(tmp_path, monkeypatch):
    pytest.importorskip("fastapi")
    uvicorn = pytest.importorskip("uvicorn")
    httpx = pytest.importorskip("httpx")
    import socket
    import threading
    import time
    from fastapi import FastAPI
    from spearhead.gui import analyze_view
    directory, _ = write_recording(tmp_path / "run")
    ra.build_stage(directory, "dataflash")
    produced, closed = [], threading.Event()

    def endless(run, a, b):
        try:
            while True:
                produced.append(1)
                yield "x" * 99 + "\n"
        finally:
            closed.set()
    monkeypatch.setattr(analyze_view, "fdm_wide_csv", endless)
    app = FastAPI()
    analyze_view._route_registered = False
    analyze_view.register_export_route(app)
    with socket.socket() as probe:
        probe.bind(("127.0.0.1", 0))
        port = probe.getsockname()[1]
    server = uvicorn.Server(uvicorn.Config(app, host="127.0.0.1", port=port, log_level="error"))
    thread = threading.Thread(target=server.run, daemon=True)
    thread.start()
    try:
        deadline = time.monotonic() + 10
        while not server.started and time.monotonic() < deadline:
            time.sleep(.02)

        class Element:
            def on(self, *args):
                pass
        controller = analyze_view.AnalyzeController(Element(), FakeManager(tmp_path), on_view_in_fly=None)
        url = controller.query("csv", directory, {"signals": None, "a": 0, "b": 1})["url"]
        # A loopback server: ambient proxy settings (e.g. ALL_PROXY=socks5://…) must not apply.
        with httpx.Client(trust_env=False, timeout=10) as http, http.stream("GET", f"http://127.0.0.1:{port}{url}") as reply:
            received = 0
            for chunk in reply.iter_raw():
                received += len(chunk)
                if received > 300_000:
                    break
        assert closed.wait(10)                                       # the generator was closed
        count = len(produced)
        time.sleep(.3)
        assert len(produced) == count                                # and produces nothing more
        deadline = time.monotonic() + 5
        while analyze_view._open_exports and time.monotonic() < deadline:
            time.sleep(.02)
        assert analyze_view._open_exports == 0
    finally:
        server.should_exit = True
        thread.join(timeout=10)


def test_the_outcome_is_shown_before_the_index_and_progress_is_measured(tmp_path, monkeypatch):
    import asyncio
    from spearhead.gui import analyze_view
    directory, _ = write_recording(tmp_path / "run", duration=60)
    monkeypatch.setattr(ra, "_WORKER_CODE", "import time; time.sleep(1)\n" + ra._WORKER_CODE)
    monkeypatch.setattr(analyze_view, "PROGRESS_INTERVAL_S", .1)
    replies = []

    class Element:
        def on(self, *args):
            pass

        def run_method(self, name, rid, kind, payload):
            replies.append((kind, payload))
    controller = analyze_view.AnalyzeController(Element(), FakeManager(tmp_path), on_view_in_fly=None)

    class Event:
        args = {"id": 1, "kind": "overview", "run": "run"}
    asyncio.run(controller.handle(Event()))
    first, last = replies[0][1], replies[-1][1]
    assert first["preparing"] and first["summary"]["outcome"]["status"] == "passed"     # at once, from the report
    assert first["status"]["state"] in ("queued", "running")
    assert all(r[1].get("preparing") for r in replies[:-1]) and "preparing" not in last
    assert last["outcome"]["status"] == "passed" and last["samples"] > 0
    states = [r[1]["status"] for r in replies[:-1]]
    assert all(s["state"] != "running" or s["total"] is None or 0 <= s["done"] <= s["total"] for s in states)
    replies.clear()
    asyncio.run(controller.handle(Event()))                    # cached reopen: no preparation at all
    assert len(replies) == 1 and "preparing" not in replies[0][1]


def _overview_controller(tmp_path):
    from spearhead.gui import analyze_view
    replies = []

    class Element:
        def on(self, *args):
            pass

        def run_method(self, name, rid, kind, payload):
            replies.append((kind, payload))

    class Event:
        args = {"id": 1, "kind": "overview", "run": "run"}
    return analyze_view.AnalyzeController(Element(), FakeManager(tmp_path), on_view_in_fly=None), Event(), replies


def test_a_late_job_submission_is_never_reported_as_idle(tmp_path, monkeypatch):
    """Regression: the first state used to be read before the job was queued (it said "idle").
    Submission is delayed here on purpose; the page must still only ever see queued or running."""
    import asyncio
    import time
    from spearhead.gui import analyze_view
    directory, _ = write_recording(tmp_path / "run", duration=60)
    monkeypatch.setattr(ra, "_WORKER_CODE", "import time; time.sleep(.5)\n" + ra._WORKER_CODE)
    monkeypatch.setattr(analyze_view, "PROGRESS_INTERVAL_S", .05)
    order = []
    submit, status = ra._QUEUE.submit, ra.job_status

    def late_submit(*args, **kwargs):
        time.sleep(.3)                       # what a busy thread pool does to the submission
        order.append("submit")
        return submit(*args, **kwargs)

    def recorded_status(job):
        order.append("status")
        return status(job)
    monkeypatch.setattr(ra._QUEUE, "submit", late_submit)
    monkeypatch.setattr(ra, "job_status", recorded_status)
    controller, event, replies = _overview_controller(tmp_path)
    asyncio.run(controller.handle(event))
    assert order[0] == "submit" and "status" in order
    preparing = [payload for _, payload in replies if payload.get("preparing")]
    assert preparing and all(p["status"]["state"] in ("queued", "running") for p in preparing)
    assert preparing[0]["summary"]["outcome"]["status"] == "passed"
    assert "preparing" not in replies[-1][1] and replies[-1][1]["samples"] > 0


def test_a_job_that_ends_before_its_state_is_read_sends_no_preparation(tmp_path, monkeypatch):
    import asyncio
    directory, _ = write_recording(tmp_path / "run", duration=60)
    request = ra.request_stage

    def already_finished(directory, stage):
        job = request(directory, stage)
        ra.wait_stage(job, directory, stage)          # done before the page asks for its state
        return job
    monkeypatch.setattr(ra, "request_stage", already_finished)
    controller, event, replies = _overview_controller(tmp_path)
    asyncio.run(controller.handle(event))
    assert len(replies) == 1 and "preparing" not in replies[0][1] and replies[0][1]["samples"] > 0


# ------------------------------------------------------------------------------- browser helpers

def run_js(tmp_path, body):
    node = shutil.which("node")
    if node is None:
        pytest.skip("Node.js is not installed")
    (tmp_path / "view.mjs").write_text((GUI / "analyze_view.js").read_text())
    (tmp_path / "check.mjs").write_text('import * as v from "./view.mjs";\n' + body)
    return json.loads(subprocess.run([node, str(tmp_path / "check.mjs")], capture_output=True, text=True, check=True, timeout=60).stdout)


def test_axis_helpers_skip_breaks_and_pick_round_ticks(tmp_path):
    result = run_js(tmp_path, """
console.log(JSON.stringify({range: v.rangeOf([{t: [0, null, 2, 9], y: [1, null, -3, 50]}], 0, 5),
  empty: v.rangeOf([{t: [], y: []}], 0, 5), ticks: v.niceTicks(0, 1, 5), fmt: [v.fmt(null), v.fmt(0.000123), v.fmt(1234.5)]}));
""")
    assert result["range"] == [-3, 1]                                            # a break and an out-of-view point
    assert result["ticks"] == [0, 0.2, 0.4, 0.6, 0.8, 1]
    assert result["fmt"][0] == "—"


def test_a_compromised_pass_is_not_shown_as_a_plain_pass(tmp_path):
    result = run_js(tmp_path, """
const states = ["verified", "timing_warnings", "timing_compromised", "not_assessed"];
console.log(JSON.stringify([...states.map((state) => v.sourceStatus({passed: true, status: "passed", integrity: {state}})),
  v.sourceStatus({passed: false, status: "not_passed", integrity: {state: "timing_compromised"}}), v.sourceStatus({status: "stopped"}), v.sourceStatus({})]));
""")
    assert result == ["passed", "passed", "qualified", "passed", "not_passed", "stopped", ""]


def test_overlay_rules_and_presets_never_substitute(tmp_path):
    result = run_js(tmp_path, """
const F = (unit, base = "fdm", overlay = "confirmed") => ({unit, time_base: base, overlay});
const verified = {"FDM.Roll": F("°"), "ATT.Roll": F("°"), "RCOU.C3": F("µs"), "ATT.DesRoll": F("°"), "ATT.Pitch": F("°"),
                  "ATT.DesPitch": F("°"), "FDM.Pitch": F("°"), "FDM.Roll rate": F("°/s")};
const unverified = Object.fromEntries(Object.entries(verified).map(([k, f]) => [k, k.startsWith("FDM") ? f : F(f.unit, "log:00000001.BIN")]));
const place = (cat, names) => { const p = [[]]; let sel = 0; for (const n of names) sel = v.placeSignal(p, sel, n, cat); return p; };
console.log(JSON.stringify({aligned: place(verified, ["FDM.Roll", "ATT.Roll", "RCOU.C3"]),
  unaligned: place(unverified, ["FDM.Roll", "ATT.Roll", "ATT.DesRoll"]),
  presets: v.availablePresets(verified),
  presetVerified: v.presetPanes(v.PRESETS["Attitude tracking"], verified),
  presetUnverified: v.presetPanes(v.PRESETS["Attitude tracking"], unverified),
  linked: [v.linkedToFdm(["FDM.Roll", "ATT.Roll"], verified), v.linkedToFdm(["FDM.Roll", "ATT.Roll"], unverified)],
  range: v.rangeOf([{t: [0, null, 2, 9], y: [1, null, -3, 50]}], 0, 5)}));
""")
    assert result["aligned"] == [["FDM.Roll", "ATT.Roll"], ["RCOU.C3"]]        # different unit: new plot
    assert result["unaligned"] == [["FDM.Roll"], ["ATT.Roll", "ATT.DesRoll"]]   # unverified clock: own plot
    assert result["presets"] == ["Attitude tracking"]                           # no RATE: no Rate tracking
    assert result["presetVerified"] == [["ATT.DesRoll", "ATT.Roll", "FDM.Roll"], ["ATT.DesPitch", "ATT.Pitch", "FDM.Pitch"]]
    assert result["presetUnverified"] == [["ATT.DesRoll", "ATT.Roll"], ["FDM.Roll"], ["ATT.DesPitch", "ATT.Pitch"], ["FDM.Pitch"]]
    assert result["linked"] == [True, False]                                    # View A in Fly only on the FDM clock
    assert result["range"] == [-3, 1]


def test_preparation_text_reports_only_measured_state(tmp_path):
    result = run_js(tmp_path, """
const t = v.preparingText;
console.log(JSON.stringify([t(null), t({state: "queued", ahead: 0}), t({state: "queued", ahead: 1}), t({state: "queued", ahead: 3}),
  t({state: "running", phase: "start", done: 0, total: null}), t({state: "running", phase: "truth", done: 50, total: 200}),
  t({state: "running", phase: "truth", done: 200, total: 200}), t({state: "running", phase: "telemetry", done: 0, total: null}),
  t({state: "running", phase: "dataflash", done: 1, total: 3}), t({state: "running", phase: "truth", done: 5, total: null})]));
""")
    assert result == ["Preparing flight analysis…", "Preparing flight analysis…",
                      "Waiting for another recording to finish processing…", "Waiting for 3 other recordings to finish processing…",
                      "Preparing flight analysis…", "Reading flight recording  ·  25%…", "Reading flight recording  ·  99%…",
                      "Preparing flight plots…", "Indexing DataFlash signals  ·  33%…", "Reading flight recording…"]


def test_log_notes_never_hide_an_incomplete_record_or_an_unverified_clock(tmp_path):
    result = run_js(tmp_path, """
const sitl = {file: "00000001.BIN", records: 663047, bytes: 4096 * 7000, truncated: true, tail: {type: "XKF1", bytes: 36, length: 56}};
const other = {...sitl, bytes: 4096 * 7000 + 36};
const clean = {file: "00000001.BIN", records: 10, bytes: 4096, truncated: false, tail: null};
console.log(JSON.stringify({sitl: v.logNote(sitl), other: v.logNote(other), clean: v.logNote(clean),
  legacy: v.logNote({file: "a.BIN", records: 3, truncated: true}),
  motion: v.clockNote({status: "unverified", reason: "insufficient excitation: x", reason_kind: "insufficient_motion"}),
  ambiguous: v.clockNote({status: "unverified", reason: "ambiguous: channels disagree"})}));
""")
    assert "last record incomplete (XKF1 36 of 56 bytes, not used)" in result["sitl"]
    assert "4 KiB boundary, consistent with SITL stopping" in result["sitl"]     # qualified, not asserted
    assert "last record incomplete" in result["other"] and "4 KiB" not in result["other"]   # cause named only when it fits
    assert result["clean"] == "00000001.BIN: 10 records"
    assert result["legacy"] == "a.BIN: 3 records, last record truncated"
    assert result["motion"].startswith("clock kept separate: this flight has too little") and "own clock" in result["motion"]
    assert result["ambiguous"].startswith("clock NOT verified: ambiguous")


def test_time_bases_and_unit_classes_never_mix(tmp_path):
    result = run_js(tmp_path, """
const F = (unit, base, overlay = "confirmed") => ({unit, time_base: base, overlay});
const cat = {"a:ATT.Roll": F("°", "log:a.BIN"), "b:ATT.Roll": F("°", "log:b.BIN"), "b:ATT.Pitch": F("°", "log:b.BIN"),
             "RATE.R": F("°/s", "fdm", "unspecified"), "RATE.RDes": F("°/s", "fdm", "unspecified"),
             "FDM.Roll rate": F("°/s", "fdm"), "NOFM.V": F("", "fdm", null), "NOFM.W": F("", "fdm", null)};
const place = (names) => { const p = [[]]; let sel = 0; for (const n of names) sel = v.placeSignal(p, sel, n, cat); return p; };
console.log(JSON.stringify({logs: place(["a:ATT.Roll", "b:ATT.Roll", "b:ATT.Pitch"]),
  rate: place(["RATE.RDes", "RATE.R", "FDM.Roll rate"]), unknown: place(["NOFM.V", "NOFM.W"])}));
""")
    assert result["logs"] == [["a:ATT.Roll"], ["b:ATT.Roll", "b:ATT.Pitch"]]    # two unverified logs: two clocks
    assert result["rate"] == [["RATE.RDes", "RATE.R"], ["FDM.Roll rate"]]       # '?' multiplier only with '?'
    assert result["unknown"] == [["NOFM.V"], ["NOFM.W"]]                        # no unit metadata: never overlaid


# ------------------------------------------------------------------------------- signal limit

def test_signal_requests_are_never_truncated():
    from spearhead.gui import analyze_view
    names = [f"FDM.{n}" for n in ra.FDM_NAMES]                   # 31 distinct FDM signals
    limit = analyze_view.MAX_SIGNALS
    assert analyze_view._signals(names[:limit - 1]) == names[:limit - 1]          # 23
    assert analyze_view._signals(names[:limit]) == names[:limit]                  # 24
    with pytest.raises(analyze_view.RequestError, match=f"{limit + 1} signals requested; at most {limit}"):
        analyze_view._signals(names[:limit + 1])                                  # 25: refused, not cut to 24
    assert analyze_view._signals(names[:limit] + names[:5]) == names[:limit]      # duplicates count once
    for bad in ("FDM.TAS", [1], ["x" * 121], [""]):
        with pytest.raises(analyze_view.RequestError):
            analyze_view._signals(bad)
    assert analyze_view._signals(None) is None


def test_oversized_and_unknown_requests_are_refused_explicitly(tmp_path):
    from spearhead.gui import analyze_view
    directory, _ = write_recording(tmp_path / "run")
    ra.build_stage(directory, "dataflash")

    class Element:
        def on(self, *args):
            pass
    controller = analyze_view.AnalyzeController(Element(), FakeManager(tmp_path), on_view_in_fly=None)
    names = [f"FDM.{n}" for n in ra.FDM_NAMES][:analyze_view.MAX_SIGNALS + 1]
    assert "FDM.Pusher current" in names
    for kind in ("plot", "stats", "csv"):
        with pytest.raises(analyze_view.RequestError):
            controller.query(kind, directory, {"signals": names, "a": 0, "b": 1, "left": 0, "right": 1})
    ok = controller.query("stats", directory, {"signals": names[:-1], "a": 0, "b": 1})
    assert len(ok["stats"]) == analyze_view.MAX_SIGNALS
    with pytest.raises(analyze_view.RequestError, match="not in this recording"):
        controller.query("csv", directory, {"signals": ["FDM.TAS", "NOPE.X"], "a": 0, "b": 1})
    catalog = controller.query("catalog", directory, {})
    assert catalog["max_signals"] == analyze_view.MAX_SIGNALS and catalog["max_per_plot"] == analyze_view.MAX_PER_PLOT


def test_errors_shown_to_visitors_carry_no_paths(tmp_path, capsys):
    import asyncio
    from spearhead.gui import analyze_view
    directory, _ = write_recording(tmp_path / "run")
    (directory / "truth.jsonl").unlink()                       # the FDM stage cannot be built
    replies = []

    class Element:
        def on(self, *args):
            pass

        def run_method(self, name, rid, kind, payload):
            replies.append(payload)
    controller = analyze_view.AnalyzeController(Element(), FakeManager(tmp_path), on_view_in_fly=None)

    class Event:
        args = {"id": 1, "kind": "overview", "run": "run"}
    asyncio.run(controller.handle(Event()))
    error = replies[-1]["error"]
    assert "no FDM truth" in error and str(tmp_path) not in error and "Traceback" not in error
    (directory / "truth.jsonl").mkdir()                        # an OS error inside the worker
    asyncio.run(controller.handle(Event()))
    error = replies[-1]["error"]
    assert error == "Analysis unavailable: Indexing this recording failed." and str(tmp_path) not in error
    assert "IsADirectoryError" in capsys.readouterr().err         # the details reach the server log
