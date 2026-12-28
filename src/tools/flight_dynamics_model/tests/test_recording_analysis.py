"""Post-flight analysis: DataFlash access, the FDM index, queries, outcome and owner isolation."""

import json
import math

import numpy as np
import pytest

from analysis_fixtures import LogWriter, truth_angles, write_recording
from spearhead import dataflash
from spearhead import recording_analysis as ra


def indexed(tmp_path, name="run", **options):
    directory, rows = write_recording(tmp_path / name, **options)
    ra.build_stage(directory, "dataflash")
    return ra.RunAnalysis(directory), rows


# ------------------------------------------------------------------------------- DataFlash

def test_decoding_matches_pymavlink_record_by_record(tmp_path):
    pytest.importorskip("pymavlink")
    from pymavlink import DFReader
    directory, _ = write_recording(tmp_path / "run")
    path = directory / "logs" / "00000001.BIN"
    log = dataflash.scan_log(path)
    reader = dataflash.DataFlashLog(path, log)
    for name in ("ATT", "IMU", "SIM", "MODE", "YAWS"):
        ours = reader.decode(reader.type_id(name))
        theirs = DFReader.DFReader_binary(str(path), zero_time_base=False)
        rows = []
        while (m := theirs.recv_match(type=name)) is not None:
            rows.append(m.to_dict())
        assert len(rows) == len(ours["TimeUS"]) > 0
        for column, values in ours.items():
            assert np.array_equal(values, np.array([r[column] for r in rows], dtype=values.dtype)), (name, column)
    reader.close()


def test_scan_skips_corrupt_bytes_and_reports_truncation(tmp_path):
    log = LogWriter()
    log.define(140, "ATT", "Qff", "TimeUS,Roll,Pitch", "sdd", "F--")
    log.write("ATT", 1, 1., 2.)
    log.out += b"\x00garbage\xa3"            # corrupt bytes between records
    log.write("ATT", 2, 3., 4.)
    data = bytes(log.out) + b"\xa3\x95" + bytes([140]) + b"\x01\x02"     # cut-off last record
    path = tmp_path / "x.BIN"
    path.write_bytes(data)
    scanned = dataflash.scan_log(path)
    att = next(s for s in scanned["types"].values() if s["name"] == "ATT")
    assert len(att["offsets"]) == 2 and scanned["skipped_bytes"] == 9 and scanned["truncated"]
    empty = tmp_path / "empty.BIN"
    empty.write_bytes(b"")
    assert dataflash.scan_log(empty)["records"] == 0
    junk = tmp_path / "junk.BIN"
    junk.write_bytes(b"x" * (2 << 20))
    with pytest.raises(ValueError):
        dataflash.scan_log(junk)


def test_catalog_groups_instances_hides_location_and_marks_kinds(tmp_path):
    directory, _ = write_recording(tmp_path / "run")
    scanned = dataflash.scan_log(directory / "logs" / "00000001.BIN")
    scanned["path"] = str(directory / "logs" / "00000001.BIN")
    groups = {g["group"]: g for g in dataflash.field_catalog(scanned)}
    assert {"IMU[0]", "IMU[1]"} <= set(groups) and "IMU" not in groups
    assert [f["name"] for f in groups["POS[0]"]["fields"]] == ["Alt"]             # Lat/Lng never offered
    roll = next(f for f in groups["ATT"]["fields"] if f["name"] == "Roll")
    assert roll["unit"] == "°" and roll["unit_raw"] == "deg" and roll["kind"] == "value"
    assert groups["YAWS"]["fields"][0]["kind"] == "circular"
    assert next(f for f in groups["MODE"]["fields"] if f["name"] == "Mode")["kind"] == "state"
    assert "PARM" not in groups and "FMT" not in groups


# ------------------------------------------------------------------------------- FDM index

def test_metrics_use_every_valid_native_sample_in_the_window(tmp_path):
    run, rows = indexed(tmp_path, nan_tas_at=(19.,))
    over = run.overview()
    assert over["t0_s"] == 2. and over["time_origin"].startswith("release")
    window = [r for r in rows if r["time_s"] >= 2.]
    tas = [r["true_airspeed_m_s"] for r in window if r["true_airspeed_m_s"] is not None]
    metrics = {m["label"]: m for m in over["metrics"]}
    assert metrics["Max TAS"]["value"] == pytest.approx(max(tas)) and metrics["Max TAS"]["samples"] == len(tas)
    assert metrics["Min altitude"]["value"] == pytest.approx(52.)
    roll = [abs(truth_angles(r["time_s"])[0]) for r in window]
    assert metrics["Peak |roll|"]["value"] == pytest.approx(max(roll), abs=1e-9)
    assert metrics["Peak pusher current"]["source"] == "FDM model estimate"
    assert [m["name"] for m in over["modes"]] == ["QSTABILIZE", "QHOVER", "FBWA"]
    assert over["requested_modes"][0]["name"] == "FBWA" and over["requested_modes"][0]["time_s"] == pytest.approx(5.5)
    flags = {f["name"]: f for f in over["flags"]}
    assert flags["Pusher over rating"]["first_s"] == pytest.approx(13.05) and flags["Failure active"]["first_s"] is None


def test_a_recorded_failure_event_is_a_failure(tmp_path):
    directory, _ = write_recording(tmp_path / "run", report={"passed": False, "errors": [], "release_at_s": 2.})
    events = json.loads((directory / "events.json").read_text())
    events.append({"time_s": 22.41, "event": "failed", "error": "RuntimeError('QuadPlane diagnostic envelope exceeded')"})
    (directory / "events.json").write_text(json.dumps(events))
    outcome = ra.recording_outcome(directory)
    assert outcome["status"] == "failed"
    assert outcome["errors"] == ["QuadPlane diagnostic envelope exceeded (recorded at 20.41 s)"]


def test_time_origin_without_release_is_the_first_free_sample(tmp_path):
    run, _ = indexed(tmp_path, report={"passed": False, "errors": [], "checks": {"x": False}})
    assert run.t0 == pytest.approx(2.) and run.overview()["time_origin"].startswith("first sample outside")


def test_gaps_are_reported_and_break_plots(tmp_path):
    run, _ = indexed(tmp_path, gap=(10., 12.))
    assert run.overview()["gaps"] and run.overview()["gaps"][0][0] == pytest.approx(8.)
    plot = run.plot(["FDM.TAS"], 0, 18, 2000)["FDM.TAS"]
    assert None in plot["t"]                                   # the gap is a break, not a ramp
    k = plot["t"].index(None)
    assert plot["t"][k-1] < 8.01 and plot["t"][k+1] > 9.99


@pytest.mark.parametrize("report,cancelled,status", [
    ({"passed": True, "errors": []}, False, "passed"),
    ({"passed": False, "errors": []}, False, "not_passed"),
    ({"passed": False, "errors": ["envelope exceeded"]}, False, "failed"),
    ({"passed": True, "errors": []}, True, "stopped"),
    ({"passed": True, "errors": [], "test_kind": "interactive_session"}, False, "completed"),
    ({"errors": []}, False, "incomplete"),
])
def test_outcome_is_the_recorded_verdict(tmp_path, report, cancelled, status):
    directory, _ = write_recording(tmp_path / "run", report=report, cancelled=cancelled)
    assert ra.recording_outcome(directory)["status"] == status
    (directory / "report.json").write_text("{not json")
    assert ra.recording_outcome(directory)["status"] in ("unavailable", "stopped")


def test_reduction_keeps_extremes_and_never_interpolates():
    t = np.arange(0, 100, .001)
    y = np.sin(t)
    y[50000] = 7.                                      # a one-sample spike
    out = ra.reduce_series(t, y, 0, 100, 400)
    assert len(out["t"]) <= 2*402 and max(out["y"]) == 7. and min(out["y"]) == pytest.approx(-1, abs=1e-4)
    assert set(out["y"]) <= set(y.tolist())            # every point is a native sample value
    small = ra.reduce_series(t[:50], y[:50], 0, 1, 400)
    assert small["y"] == y[:50].tolist()
    state = ra.reduce_series(np.arange(10.), np.array([0, 0, 1, 1, 1, 2, 2, 2, 2, 2.]), 0, 9, 100, step=True)
    assert state["y"] == [0., 1., 2., 2.] and state["t"] == [0., 2., 5., 9.]


def test_nearest_and_interval_statistics_edge_cases():
    t = np.array([0., 1., 2., 2., 3., 10.])
    y = np.array([1., np.nan, 3., 3., 5., 0.])
    assert ra.nearest(t, y, 2.1)["value"] == 3. and ra.nearest(t, y, 6.) is None       # in the gap
    assert ra.nearest(t, y, 1.) is None                                                 # a NaN sample
    s = ra.interval_stats(t, y, 3., 0.)
    assert (s["samples"], s["missing"], s["duplicates"]) == (4, 1, 1)
    assert s["mean"] == pytest.approx(3.) and s["rms"] == pytest.approx(math.sqrt((1+9+9+25)/4))
    assert ra.interval_stats(t, y, 4., 5.)["samples"] == 0 and ra.interval_stats(t, y, 4., 5.)["mean"] is None
    assert ra.interval_stats(t, y, 2., 2.)["samples"] == 2                              # very short selection
    zero = ra.interval_stats(np.array([0., 1.]), np.array([0., 0.]), 0, 1)
    assert zero["rms"] == 0 and zero["mean"] == 0
    heading = ra.interval_stats(np.array([0., 1.]), np.array([350., 10.]), 0, 1, "circular")
    assert heading["mean"] == pytest.approx(0., abs=1e-9) or heading["mean"] == pytest.approx(360.) and heading["rms"] is None
    modes = ra.interval_stats(np.arange(4.), np.array([1., 1., 5., 1.]), 0, 3, "state")
    assert modes["changes"] == 2 and modes["mean"] is None


def test_known_interval_against_a_direct_calculation(tmp_path):
    """Samples, statistics and CSV for one interval, computed again straight from the sources."""
    run, rows = indexed(tmp_path)
    a, b = 5., 9.
    stats = run.stats(["FDM.Roll", "ATT.Roll"], a, b)
    direct = [truth_angles(r["time_s"])[0] for r in rows if a <= r["time_s"] - 2. <= b]
    assert stats["FDM.Roll"]["samples"] == len(direct)
    assert stats["FDM.Roll"]["max"] == pytest.approx(max(direct), abs=1e-9)
    assert stats["FDM.Roll"]["rms"] == pytest.approx(math.sqrt(sum(v*v for v in direct)/len(direct)), abs=1e-9)
    scanned = dataflash.scan_log(run.directory / "logs" / "00000001.BIN")
    att = dataflash.DataFlashLog(run.directory / "logs" / "00000001.BIN", scanned)
    raw = att.decode(att.type_id("ATT"))
    att.close()
    rel = raw["TimeUS"]/1e6 - 2.
    inside = raw["Roll"][(rel >= a) & (rel <= b)]
    assert stats["ATT.Roll"]["samples"] == len(inside) and stats["ATT.Roll"]["mean"] == pytest.approx(inside.mean())
    lines = list(run.csv_lines(["FDM.Roll", "ATT.Roll"], a, b))
    body = [line.rstrip("\n").split(",") for line in lines[1:]]
    assert len(body) == len(direct) + len(inside)
    att_values = [float(r[5]) for r in body if r[4] == "ATT.Roll"]
    assert np.array_equal(np.array(att_values), inside)                  # exact float round trip
    assert all(r[3] == "µs (DataFlash TimeUS)" and r[1] == "fdm" for r in body if r[4] == "ATT.Roll")


def test_clock_alignment_is_verified_or_labelled(tmp_path):
    run, _ = indexed(tmp_path)
    alignment = run.catalog()["logs"][0]["alignment"]
    assert alignment["status"] == "verified" and alignment["applied_lag_s"] == alignment["candidate_lag_s"] == 0.
    shifted, _ = indexed(tmp_path, "shifted", sim_lag=.1)
    info = shifted.catalog()["logs"][0]["alignment"]
    assert info["status"] == "verified" and info["applied_lag_s"] == pytest.approx(-.1, abs=.0026)
    blind, _ = indexed(tmp_path, "blind", with_sim=False)
    info = blind.catalog()["logs"][0]["alignment"]
    assert info["status"] == "unverified" and "SIM" in info["reason"] and info["applied_lag_s"] == 0.
    assert blind.series("ATT.Roll")["aligned"] is False and blind.series("ATT.Roll")["time_base"] == "log:00000001.BIN"


def test_fdm_only_multiple_and_corrupt_logs(tmp_path):
    fdm_only, _ = indexed(tmp_path, "fdm", logs=())
    assert fdm_only.catalog()["logs"] == [] and fdm_only.catalog()["groups"][0]["group"] == "FDM"
    several, _ = indexed(tmp_path, "several", logs=("00000001.BIN", "00000002.BIN"), corrupt_log="00000003.BIN")
    catalog = several.catalog()
    statuses = {log["file"]: log["status"] for log in catalog["logs"]}
    assert statuses == {"00000001.BIN": "ok", "00000002.BIN": "ok", "00000003.BIN": "unreadable"}
    names = {g["group"] for g in catalog["groups"]}
    assert "00000001.BIN:ATT" in names and "00000002.BIN:ATT" in names and "ATT" not in names
    with pytest.raises(KeyError):
        several.series("ATT.Roll")                         # ambiguous without the file: never guessed


def test_index_follows_its_sources_and_rows_are_exact(tmp_path):
    run, rows = indexed(tmp_path)
    assert ra.RunAnalysis.stage_ready(run.directory, "dataflash")
    hit = run.truth_row(6.012)
    assert hit["row"] == rows[int(round(8.0/.05))] and hit["offset_s"] == pytest.approx(-.012, abs=1e-9)
    with open(run.directory / "truth.jsonl", "a") as handle:
        handle.write("\n")
    assert not ra.RunAnalysis.stage_ready(run.directory, "fdm")


def test_index_builds_in_a_worker_process(tmp_path):
    directory, _ = write_recording(tmp_path / "run")
    ra.ensure_stage(directory, "dataflash")
    assert ra.RunAnalysis.stage_ready(directory, "dataflash")


def test_the_cache_is_bounded(tmp_path):
    run, _ = indexed(tmp_path)
    cache = ra._LRU(1)
    for group in ("ATT", "IMU[0]", "IMU[1]"):
        key = (str(run.directory), 0, group)
        cache.get(key, lambda: {"x": np.zeros(10)}, ra._series_bytes)
    assert len(cache.items) == 1


def test_interval_boundaries_are_inclusive_at_one_nanosecond():
    # Analysis times are clock differences: the samples meant to be at 12 s and 22 s carry float noise.
    t = np.array([11.995, 12.000000000006139, 12.005, 21.995, 22.000000000003972, 22.000001, 22.005])
    y = np.arange(len(t), dtype=float)
    s = ra.interval_stats(t, y, 12., 22.)
    assert s["samples"] == 4 and s["min"] == 1. and s["max"] == 4.        # both noisy boundary samples in
    assert ra.interval_indices(t, 12., 22.) == (1, 5)                      # 1 µs past the end stays out
    assert ra.interval_indices(t, 22., 12.) == (1, 5)
    assert ra.interval_indices(np.array([12.0 - 2e-9]), 12., 13.) == (1, 1)   # 2 ns before: out
    assert ra.interval_stats(np.array([5.]), np.array([1.]), 5., 5.)["samples"] == 1


def test_csv_and_statistics_share_the_interval(tmp_path):
    run, rows = indexed(tmp_path)
    for a, b in ((3., 7.), (3.0000000001, 7.)):
        stats = run.stats(["FDM.Roll"], a, b)["FDM.Roll"]["samples"]
        lines = list(run.csv_lines(["FDM.Roll"], a, b))
        assert len(lines) - 1 == stats
        assert all(len(line.split(",")[0].split(".")[1]) == 9 for line in lines[1:])   # 1 ns resolution


def test_reduction_of_a_signal_that_is_never_recorded():
    t = np.arange(0, 100, .005)
    out = ra.reduce_series(t, np.full(len(t), np.nan), 0, 100, 300)
    assert out["t"] == [] and out["y"] == [] and out["native"] == len(t)
