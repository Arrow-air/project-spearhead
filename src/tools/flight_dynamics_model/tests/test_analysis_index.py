"""Index validity: complete source sets per stage, damaged artifacts, atomic rebuilds, no stale caches."""

import gzip
import json
import os
import shutil

import numpy as np
import pytest

from analysis_fixtures import write_recording
from spearhead import dataflash
from spearhead import recording_analysis as ra


def built(tmp_path, **options):
    directory, _ = write_recording(tmp_path / "run", **options)
    ra.build_stage(directory, "dataflash")
    assert ra.RunAnalysis.stage_ready(directory, "fdm") and ra.RunAnalysis.stage_ready(directory, "dataflash")
    return directory


def test_removing_the_only_log_makes_the_dataflash_stage_stale(tmp_path):
    directory = built(tmp_path)
    moved = tmp_path / "away.BIN"
    shutil.move(directory / "logs" / "00000001.BIN", moved)
    assert ra.RunAnalysis.stage_ready(directory, "fdm")                 # FDM sources unchanged
    assert not ra.RunAnalysis.stage_ready(directory, "dataflash")
    ra.build_stage(directory, "dataflash")
    run = ra.RunAnalysis(directory)
    assert run.catalog()["logs"] == [] and [g["group"] for g in run.catalog()["groups"]] == ["FDM"]
    shutil.move(moved, directory / "logs" / "00000001.BIN")              # back again: stale again
    assert not ra.RunAnalysis.stage_ready(directory, "dataflash")


def test_removing_or_adding_one_of_several_logs(tmp_path):
    directory = built(tmp_path, logs=("00000001.BIN", "00000002.BIN"))
    (directory / "logs" / "00000002.BIN").unlink()
    assert not ra.RunAnalysis.stage_ready(directory, "dataflash")
    ra.build_stage(directory, "dataflash")
    assert [log["file"] for log in ra.RunAnalysis(directory).catalog()["logs"]] == ["00000001.BIN"]
    shutil.copy(directory / "logs" / "00000001.BIN", directory / "logs" / "00000003.BIN")
    assert not ra.RunAnalysis.stage_ready(directory, "dataflash")
    os.rename(directory / "logs" / "00000003.BIN", directory / "logs" / "00000004.BIN")      # renamed
    assert not ra.RunAnalysis.stage_ready(directory, "dataflash")


def test_replacing_a_log_with_the_same_size_and_mtime(tmp_path):
    directory = built(tmp_path)
    path = directory / "logs" / "00000001.BIN"
    st = path.stat()
    data = bytearray(path.read_bytes())
    data[-5] ^= 0xFF
    replacement = tmp_path / "new.BIN"
    replacement.write_bytes(bytes(data))
    os.utime(replacement, ns=(st.st_atime_ns, st.st_mtime_ns))
    os.replace(replacement, path)                                         # same size, same mtime, new file
    assert path.stat().st_size == st.st_size and path.stat().st_mtime_ns == st.st_mtime_ns
    assert not ra.RunAnalysis.stage_ready(directory, "dataflash")


def test_compressed_or_uncompressed_sources_are_different_sources(tmp_path):
    directory = built(tmp_path)
    truth = directory / "truth.jsonl"
    with open(truth, "rb") as src, gzip.open(str(truth) + ".gz", "wb") as dst:
        shutil.copyfileobj(src, dst)
    truth.unlink()
    assert not ra.RunAnalysis.stage_ready(directory, "fdm")
    ra.build_stage(directory, "fdm")
    assert ra.RunAnalysis.stage_ready(directory, "fdm") and not ra.RunAnalysis.stage_ready(directory, "dataflash")
    log = directory / "logs" / "00000001.BIN"
    ra.build_stage(directory, "dataflash")
    with open(log, "rb") as src, gzip.open(str(log) + ".gz", "wb") as dst:
        shutil.copyfileobj(src, dst)
    log.unlink()
    assert not ra.RunAnalysis.stage_ready(directory, "dataflash")
    ra.build_stage(directory, "dataflash")
    logs = ra.RunAnalysis(directory).catalog()["logs"]
    assert logs[0]["file"] == "00000001.BIN.gz" and logs[0]["status"] == "unsupported"


def test_changed_report_or_events_rebuild_the_fdm_stage(tmp_path):
    directory = built(tmp_path)
    (directory / "events.json").write_text("[]")
    assert not ra.RunAnalysis.stage_ready(directory, "fdm") and not ra.RunAnalysis.stage_ready(directory, "dataflash")


@pytest.mark.parametrize("artifact", ["fdm.npy", "fdm_offsets.npy", "df0_offsets.npy", "meta.json", "stamp.json"])
def test_damaged_or_missing_artifacts_trigger_a_rebuild(tmp_path, artifact):
    directory = built(tmp_path)
    path = directory / ra.INDEX_DIR / artifact
    with open(path, "r+b") as handle:
        handle.truncate(max(0, path.stat().st_size // 2))
    assert not ra.RunAnalysis.stage_ready(directory, "dataflash")
    ra.build_stage(directory, "dataflash")
    assert ra.RunAnalysis.stage_ready(directory, "dataflash")
    run = ra.RunAnalysis(directory)
    assert run.series("ATT.Roll")["y"].size > 0


def test_a_rebuild_never_serves_stale_cached_series(tmp_path):
    directory = built(tmp_path)
    first = ra.RunAnalysis(directory)
    old = first.series("ATT.Roll")["y"].copy()                           # now in the shared cache
    other, _ = write_recording(tmp_path / "other", flat_attitude=True)    # same layout, different values
    log = directory / "logs" / "00000001.BIN"
    replacement = other / "logs" / "00000001.BIN"
    assert replacement.stat().st_size == log.stat().st_size
    os.replace(replacement, log)
    assert not ra.RunAnalysis.stage_ready(directory, "dataflash")
    ra.build_stage(directory, "dataflash")
    second = ra.RunAnalysis(directory)
    assert second.build_id != first.build_id
    new = second.series("ATT.Roll")["y"]
    assert not np.array_equal(new, old) and np.allclose(new, 1.01)       # decoded from the new file


def test_rebuild_replaces_the_index_atomically_and_cleans_old_versions(tmp_path):
    directory = built(tmp_path)
    (directory / "analysis" / "v1").mkdir()                             # an index from the previous schema
    (directory / "analysis" / "v1" / "meta.json").write_text("{}")
    before = ra.RunAnalysis(directory)
    (directory / "events.json").write_text("[]")
    ra.build_stage(directory, "dataflash")
    names = sorted(p.name for p in (directory / "analysis").iterdir())
    assert names == [f"v{ra.INDEX_VERSION}"]                            # no v1, no build or old leftovers
    assert before.series("FDM.TAS")["y"].size                          # an open reader keeps its mapped data
    assert ra.RunAnalysis(directory).build_id != before.build_id


def test_a_failed_build_leaves_the_published_index_untouched(tmp_path):
    directory = built(tmp_path)
    stamp = (directory / ra.INDEX_DIR / "stamp.json").read_text()
    (directory / "truth.jsonl").unlink()
    with pytest.raises(ra.AnalysisError):
        ra.build_fdm_index(directory)
    assert (directory / ra.INDEX_DIR / "stamp.json").read_text() == stamp
    assert [p.name for p in (directory / "analysis").iterdir()] == [f"v{ra.INDEX_VERSION}"]
    assert not ra.RunAnalysis.stage_ready(directory, "fdm")            # but it is known to be stale


def test_the_controller_drops_stale_runs_and_recovers_from_a_damaged_index(tmp_path):
    from spearhead.gui import analyze_view
    directory = built(tmp_path)
    run = analyze_view._runs(directory)
    assert analyze_view._runs(directory) is run
    (directory / "events.json").write_text("[]")
    ra.build_stage(directory, "dataflash")
    assert analyze_view._runs(directory) is not run                    # a new published index, a new object
    (directory / ra.INDEX_DIR / "fdm.npy").write_bytes(b"garbage")
    analyze_view.forget(directory)
    with pytest.raises(ra.AnalysisError, match="rebuilt"):

        class Element:
            def on(self, *args):
                pass
        analyze_view.AnalyzeController(Element(), None, on_view_in_fly=None).query("overview", directory, {})
    assert not ra.RunAnalysis.stage_ready(directory, "fdm")            # invalidated: the next look rebuilds


def test_an_expired_recording_is_reported_not_crashed(tmp_path):
    import asyncio
    from spearhead.gui import analyze_view
    directory = built(tmp_path)
    replies = []

    class Manager:
        process = observer = None

        def _recording_paths(self):
            return {"run": directory}

    class Element:
        def on(self, *args):
            pass

        def run_method(self, name, rid, kind, payload):
            replies.append(payload)
    controller = analyze_view.AnalyzeController(Element(), Manager(), on_view_in_fly=None)
    shutil.rmtree(directory)

    class Event:
        args = {"id": 1, "kind": "overview", "run": "run"}
    asyncio.run(controller.handle(Event()))
    assert "error" in replies[-1] and str(tmp_path) not in replies[-1]["error"]


# ---------------------------------------------------------------------------------- index queue

SLOW_BACKGROUND = ("import sys, time\n"
                   "if sys.argv[-1] != '0':\n"          # niceness: only background workers are slowed
                   "    time.sleep(8)\n")


def test_a_visitor_request_runs_before_background_preparation(tmp_path, monkeypatch):
    import threading
    import time
    monkeypatch.setattr(ra, "_WORKER_CODE", SLOW_BACKGROUND + ra._WORKER_CODE)
    background, _ = write_recording(tmp_path / "background")
    wanted, _ = write_recording(tmp_path / "wanted")
    ra.prepare_in_background(background)
    deadline = time.monotonic() + 10
    while ra.index_status(background, "fdm")["state"] != "running" and time.monotonic() < deadline:
        time.sleep(.02)
    assert ra.index_status(background, "fdm")["state"] == "running"
    started = time.monotonic()
    ra.ensure_stage(wanted, "fdm")                                 # stops the slow background worker
    assert time.monotonic() - started < 20 and ra.RunAnalysis.stage_ready(wanted, "fdm")
    status = ra.index_status(background, "fdm")
    assert status["state"] in ("queued", "running")                # queued again, not dropped
    assert not [p for p in (background / "analysis").glob(".build-*")]          # nothing half-built left
    monkeypatch.setattr(ra, "_WORKER_CODE", ra._WORKER_CODE.removeprefix(SLOW_BACKGROUND))
    # Asking for it as a visitor upgrades the queued job: it is built without the slow-down.
    ra.ensure_stage(background, "fdm")
    assert ra.RunAnalysis.stage_ready(background, "fdm")
    assert ra.index_status(background, "fdm") == {"state": "ready"}


def test_queue_status_counts_only_jobs_ahead_and_failures_do_not_block(tmp_path, monkeypatch):
    import threading
    monkeypatch.setattr(ra, "_WORKER_CODE", "import time; time.sleep(1.5)\n" + ra._WORKER_CODE)
    first, _ = write_recording(tmp_path / "first")
    second, _ = write_recording(tmp_path / "second")
    broken = tmp_path / "broken"
    broken.mkdir()
    (broken / "report.json").write_text("{}")                     # no truth record: the job fails
    results = {}

    def ask(name, directory):
        try:
            ra.ensure_stage(directory, "fdm")
            results[name] = "ok"
        except ra.AnalysisError as exc:
            results[name] = str(exc)
    threads = [threading.Thread(target=ask, args=(n, d)) for n, d in (("broken", broken), ("first", first), ("second", second))]
    for thread in threads:
        thread.start()
        while ra.index_status({"broken": broken, "first": first, "second": second}[thread._args[0]], "fdm")["state"] == "idle":
            pass
    assert ra.index_status(second, "fdm") == {"state": "queued", "ahead": 2}
    assert ra.index_status(broken, "fdm")["state"] == "running"
    for thread in threads:
        thread.join(30)
    assert results["broken"] == "This recording has no FDM truth record." and results["first"] == results["second"] == "ok"


def test_requests_for_the_same_recording_share_one_worker(tmp_path, monkeypatch):
    import subprocess
    import threading
    directory, _ = write_recording(tmp_path / "run")
    spawned = []
    real = subprocess.Popen

    def counting(*args, **kwargs):
        spawned.append(args[0])
        return real(*args, **kwargs)
    monkeypatch.setattr(subprocess, "Popen", counting)
    monkeypatch.setattr(ra, "_WORKER_CODE", "import time; time.sleep(.5)\n" + ra._WORKER_CODE)
    threads = [threading.Thread(target=ra.ensure_stage, args=(directory, "fdm")) for _ in range(4)]
    for thread in threads:
        thread.start()
    for thread in threads:
        thread.join(30)
    assert len(spawned) == 1 and ra.RunAnalysis.stage_ready(directory, "fdm")


def test_a_recording_deleted_while_queued_is_reported(tmp_path, monkeypatch):
    import threading
    monkeypatch.setattr(ra, "_WORKER_CODE", "import time; time.sleep(1)\n" + ra._WORKER_CODE)
    first, _ = write_recording(tmp_path / "first")
    gone, _ = write_recording(tmp_path / "gone")
    worker = threading.Thread(target=ra.ensure_stage, args=(first, "fdm"))
    worker.start()
    while ra.index_status(first, "fdm")["state"] != "running":
        pass
    outcome = {}

    def ask():
        try:
            ra.ensure_stage(gone, "fdm")
        except ra.AnalysisError as exc:
            outcome["error"] = str(exc)
    waiting = threading.Thread(target=ask)
    waiting.start()
    while ra.index_status(gone, "fdm")["state"] != "queued":
        pass
    shutil.rmtree(gone)
    waiting.join(30)
    worker.join(30)
    assert outcome["error"] == "This recording is no longer available."


def test_worker_progress_is_measured_bytes(tmp_path, monkeypatch):
    import json
    directory, _ = write_recording(tmp_path / "run", duration=120)
    seen = []
    monkeypatch.setattr(ra, "_PROGRESS_PATH", str(tmp_path / "progress.json"))
    real = ra._write_json

    def record(path, data):
        if path == tmp_path / "progress.json":
            seen.append(data)
        return real(path, data)
    monkeypatch.setattr(ra, "_write_json", record)
    monkeypatch.setattr(ra, "_progress_last", 0.0)
    ra.build_stage(directory, "dataflash")
    phases = [s["phase"] for s in seen]
    assert phases[0] == "truth" and "telemetry" in phases and "dataflash" in phases
    truth = [s for s in seen if s["phase"] == "truth"]
    assert truth[0]["total"] == (directory / "truth.jsonl").stat().st_size
    assert all(0 <= s["done"] <= s["total"] for s in seen if s["total"] is not None)
    assert json.loads((tmp_path / "progress.json").read_text())["phase"] == "dataflash"


# ------------------------------------------------------------------ previous DataFlash schema

def _downgrade_to_schema_1(directory, *, header_cut):
    """Turn a current index into exactly what the PR #39 scanner (schema 1) published for the same
    files: no schema mark, no ``tail``, and a log cut inside a record header not marked truncated
    (that scanner stopped without looking at the last 1-2 bytes). The recorded meta.json size is
    updated so that only the schema differs; the sources are untouched."""
    index = directory / ra.INDEX_DIR
    stamp, meta = (json.loads((index / name).read_text()) for name in ("stamp.json", "meta.json"))
    del stamp["dataflash_schema"]
    for log in meta["dataflash"]["logs"]:
        log.pop("tail", None)
        if header_cut:
            log["truncated"], log["status"] = False, "ok"
    (index / "meta.json").write_text(json.dumps(meta))
    stamp["fdm_artifacts"]["meta.json"] = (index / "meta.json").stat().st_size
    (index / "stamp.json").write_text(json.dumps(stamp))


@pytest.mark.parametrize("cut, expected", [(2, {"type": None, "bytes": 2, "length": None}), (10, "POS")])
def test_an_index_from_the_previous_dataflash_schema_is_rebuilt_once(tmp_path, monkeypatch, cut, expected):
    import subprocess
    directory, _ = write_recording(tmp_path / "run")
    log = directory / "logs" / "00000001.BIN"
    data = log.read_bytes()
    pos = data.rfind(b"\xa3\x95" + bytes([next(k for k, v in dataflash.scan_log(log)["types"].items() if v["name"] == "POS")]))
    log.write_bytes(data + data[pos:pos + cut])                 # ends inside a POS record (or its header)
    original = log.read_bytes()
    ra.ensure_stage(directory, "dataflash")
    _downgrade_to_schema_1(directory, header_cut=cut < 3)
    fdm_inode = (directory / ra.INDEX_DIR / "fdm.npy").stat().st_ino
    stale = ra.RunAnalysis(directory).catalog()["logs"][0]
    assert stale.get("tail") is None and stale["truncated"] == (cut >= 3)        # what an old index says
    assert ra.RunAnalysis.stage_ready(directory, "fdm") and not ra.RunAnalysis.stage_ready(directory, "dataflash")

    ra.ensure_stage(directory, "dataflash")                      # upgraded: the DataFlash stage only
    entry = ra.RunAnalysis(directory).catalog()["logs"][0]
    assert entry["truncated"] and entry["status"] == "truncated"
    if cut < 3:
        assert entry["tail"] == expected
    else:
        assert entry["tail"]["type"] == expected and entry["tail"]["bytes"] == cut
    assert (directory / ra.INDEX_DIR / "fdm.npy").stat().st_ino == fdm_inode    # FDM stage kept, not rebuilt
    assert json.loads((directory / ra.INDEX_DIR / "stamp.json").read_text())["dataflash_schema"] == ra.DATAFLASH_SCHEMA
    assert log.read_bytes() == original                           # the recording is never changed
    build = ra.RunAnalysis(directory).build_id

    spawned = []
    real = subprocess.Popen
    monkeypatch.setattr(subprocess, "Popen", lambda *a, **k: spawned.append(a) or real(*a, **k))
    ra.ensure_stage(directory, "dataflash")                      # reopening: nothing rebuilt
    assert spawned == [] and ra.RunAnalysis(directory).build_id == build
    assert ra.RunAnalysis.stage_ready(directory, "dataflash")


# --------------------------------------------------------------------- background priority

def test_priority_is_lowered_when_the_system_allows_it(monkeypatch, capsys):
    calls = []
    monkeypatch.setattr(os, "nice", lambda n: calls.append(n) or n)
    assert ra._lower_priority(10) is True and calls == [10]
    assert capsys.readouterr().err == ""


@pytest.mark.parametrize("failure", [PermissionError(1, "Operation not permitted"), "missing"])
def test_a_refused_priority_change_leaves_indexing_at_normal_priority(tmp_path, monkeypatch, capsys, failure):
    if failure == "missing":
        monkeypatch.delattr(os, "nice", raising=False)            # a platform without os.nice
    else:
        def refuse(n):
            raise failure
        monkeypatch.setattr(os, "nice", refuse)
    directory, _ = write_recording(tmp_path / "run")
    result = tmp_path / "result"
    ra._worker(str(directory), "fdm", str(result), None, "10")    # the worker's own entry point
    assert result.read_text() == "ok" and ra.RunAnalysis.stage_ready(directory, "fdm")
    err = capsys.readouterr().err
    assert err.count(ra.PRIORITY_UNAVAILABLE) == 1 and "normal priority" in err


def test_priority_failures_are_not_absorbed_beyond_the_expected_ones(monkeypatch, tmp_path):
    def broken(n):
        raise RuntimeError("unexpected")
    monkeypatch.setattr(os, "nice", broken)
    with pytest.raises(RuntimeError):
        ra._lower_priority(10)
    # An indexing failure is still reported as one, with priority refused or not.
    monkeypatch.setattr(os, "nice", lambda n: (_ for _ in ()).throw(PermissionError(1, "denied")))
    empty = tmp_path / "empty"
    empty.mkdir()
    result = tmp_path / "result"
    ra._worker(str(empty), "fdm", str(result), None, "10")
    assert result.read_text().startswith("error: ") and "no FDM truth record" in result.read_text()


DENY_NICE = ("import os\n"
             "def _deny(n):\n"
             "    raise PermissionError(1, 'Operation not permitted')\n"
             "os.nice = _deny\n")


def test_the_queue_stops_asking_for_priority_after_a_refusal(tmp_path, monkeypatch):
    """Background preparation still completes (and so do requests sharing its job); later workers
    are started at normal priority instead of failing the same way again."""
    import subprocess
    import time
    monkeypatch.setattr(ra, "_WORKER_CODE", DENY_NICE + ra._WORKER_CODE)
    monkeypatch.setattr(ra._QUEUE, "priority_unavailable", False)
    spawned = []
    real = subprocess.Popen
    monkeypatch.setattr(subprocess, "Popen", lambda *a, **k: spawned.append(a[0]) or real(*a, **k))
    first, _ = write_recording(tmp_path / "first")
    second, _ = write_recording(tmp_path / "second")
    ra.prepare_in_background(first)
    job = ra._QUEUE.jobs[(str(first.resolve()), "fdm")]
    deadline = time.monotonic() + 30
    while job.process is None and not job.done.is_set() and time.monotonic() < deadline:
        time.sleep(.01)                                            # the niced worker has started
    ra.ensure_stage(first, "fdm")                                  # a visitor's request shares that job
    assert ra.RunAnalysis.stage_ready(first, "fdm") and ra._QUEUE.priority_unavailable
    ra.prepare_in_background(second)
    deadline = time.monotonic() + 30
    while not ra.RunAnalysis.stage_ready(second, "fdm") and time.monotonic() < deadline:
        time.sleep(.05)
    assert ra.RunAnalysis.stage_ready(second, "fdm")
    assert [argv[-1] for argv in spawned] == [str(ra.BACKGROUND_NICENESS), "0"]
