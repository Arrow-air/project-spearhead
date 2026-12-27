"""Index validity: complete source sets per stage, damaged artifacts, atomic rebuilds, no stale caches."""

import gzip
import os
import shutil

import numpy as np
import pytest

from analysis_fixtures import write_recording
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
