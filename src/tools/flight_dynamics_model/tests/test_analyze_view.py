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


def test_overlay_rules_and_presets_never_substitute(tmp_path):
    result = run_js(tmp_path, """
const catalog = {"FDM.Roll": {unit: "°", source: "FDM"}, "ATT.Roll": {unit: "°", source: "DataFlash"},
                 "RCOU.C3": {unit: "µs", source: "DataFlash"}, "ATT.DesRoll": {unit: "°", source: "DataFlash"},
                 "ATT.Pitch": {unit: "°", source: "DataFlash"}, "ATT.DesPitch": {unit: "°", source: "DataFlash"},
                 "FDM.Pitch": {unit: "°", source: "FDM"}, "FDM.Roll rate": {unit: "°/s", source: "FDM"}};
const a = [[]]; let sel = 0;
for (const s of ["FDM.Roll", "ATT.Roll", "RCOU.C3"]) sel = v.placeSignal(a, sel, s, catalog, true);
const b = [[]]; sel = 0;
for (const s of ["FDM.Roll", "ATT.Roll"]) sel = v.placeSignal(b, sel, s, catalog, false);
console.log(JSON.stringify({aligned: a, unaligned: b, presets: v.availablePresets(catalog),
  range: v.rangeOf([{t: [0, null, 2, 9], y: [1, null, -3, 50]}], 0, 5)}));
""")
    assert result["aligned"] == [["FDM.Roll", "ATT.Roll"], ["RCOU.C3"]]        # different unit: new plot
    assert result["unaligned"] == [["FDM.Roll"], ["ATT.Roll"]]                  # unverified clock: not overlaid
    assert result["presets"] == ["Attitude tracking"]                           # no RATE: no Rate tracking
    assert result["range"] == [-3, 1]
