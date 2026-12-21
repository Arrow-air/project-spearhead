"""preview_validation.py and its report checker: warm-up checks, cold-cache isolation,
container memory, performance criteria and the checks of report.json. No flights run."""

import json
import os
from pathlib import Path
import subprocess
import sys

import pytest

from _validation_reports import make_report, make_scenario

FDM_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(FDM_ROOT / "scripts"))
import check_hosted_validation as checker  # noqa: E402
import preview_validation as pv  # noqa: E402
import spearhead._jit  # noqa: E402,F401  (imported before the tests change NUMBA_CACHE_DIR)


def write(path, report):
    path.write_text(json.dumps(report))
    return path


def check(path, scenarios=("fbwa22", "two_fbwa"), *, run_id="run-1", cache="warm", status=None):
    return checker.check_report(path, run_id=run_id, cache=cache, scenarios=list(scenarios), tool_exit_status=status)


# --- report checks ----------------------------------------------------------------------

def test_a_complete_passing_report_passes(tmp_path):
    path = write(tmp_path / "report.json", make_report("run-1", "warm", ["fbwa22", "two_fbwa"]))
    code, lines = check(path, status=0)
    assert code == 0, lines
    assert lines[0].startswith("PASS functional") and any(line.startswith("PASS performance") for line in lines)


@pytest.mark.parametrize("content, message", [
    (None, "is missing"), ("", "is empty"), ("   \n", "is empty"), ('{"tool": ', "malformed JSON"),
    ("[1, 2]", "does not hold a JSON object")])
def test_missing_empty_and_malformed_reports_fail(tmp_path, content, message):
    path = tmp_path / "report.json"
    if content is not None:
        path.write_text(content)
    code, lines = check(path)
    assert code == 1 and message in lines[0]


def test_a_report_of_an_earlier_run_fails(tmp_path):
    path = write(tmp_path / "report.json", make_report("run-0", "warm", ["fbwa22", "two_fbwa"]))
    code, lines = check(path, run_id="run-1", status=0)
    assert code == 1 and any("stale or foreign report" in line for line in lines)


def test_an_unfinished_report_fails(tmp_path):
    report = make_report("run-1", "warm", ["fbwa22", "two_fbwa"])
    report["complete"] = False
    code, lines = check(write(tmp_path / "report.json", report), status=0)
    assert code == 1 and any("incomplete" in line for line in lines)


def test_missing_unexpected_and_duplicated_scenarios_fail(tmp_path):
    code, lines = check(write(tmp_path / "a.json", make_report("run-1", "warm", ["fbwa22"])), status=0)
    assert code == 1 and any("scenario two_fbwa is missing" in line for line in lines)
    code, lines = check(write(tmp_path / "b.json", make_report("run-1", "warm", ["fbwa22", "two_fbwa", "hover20"])),
                        status=0)
    assert code == 1 and any("unexpected scenario hover20" in line for line in lines)
    code, lines = check(write(tmp_path / "c.json", make_report("run-1", "warm", ["fbwa22", "two_fbwa", "fbwa22"])),
                        status=0)
    assert code == 1 and any("appears 2 times" in line for line in lines)


def test_a_missing_flight_fails(tmp_path):
    report = make_report("run-1", "warm", ["fbwa22", "two_fbwa"])
    report["scenarios"][1]["flights"].pop()
    report["verdict"] = pv.assess(report)
    code, lines = check(write(tmp_path / "report.json", report), status=report["verdict"]["exit_code"])
    assert code == 1 and any("flights ['fbwa22'], expected ['fbwa22', 'fbwa22']" in line for line in lines)


def test_missing_or_invalid_flight_fields_fail(tmp_path):
    report = make_report("run-1", "warm", ["fbwa22", "two_fbwa"])
    del report["scenarios"][0]["flights"][0]["sustained_real_time_factor"]
    report["scenarios"][1]["flights"][0]["exit_code"] = "0"
    code, lines = check(write(tmp_path / "report.json", report), status=0)
    assert code == 1
    assert any("'sustained_real_time_factor' is missing" in line for line in lines)
    assert any("'exit_code' has an invalid value" in line for line in lines)


@pytest.mark.parametrize("change, message", [
    (dict(passed=False), "runner did not pass"),
    (dict(exit_code=1), "runner exited with status 1"),
    (dict(completed_duration=False), "completed"),
    (dict(error="RuntimeError('Diagnostic attitude envelope exceeded')"), "runner error"),
    (dict(analysis={"ok": False, "error": "ValueError()"}), "end-of-flight analysis failed")])
def test_failed_flights_fail(tmp_path, change, message):
    report = make_report("run-1", "warm", ["fbwa22", "two_fbwa"])
    report["scenarios"][1]["flights"][1].update(change)
    report["verdict"] = pv.assess(report)
    assert report["verdict"]["functional"] == "failed"
    code, lines = check(write(tmp_path / "report.json", report), status=report["verdict"]["exit_code"])
    assert code == 1 and any(message in line for line in lines)


def test_a_timed_out_scenario_fails(tmp_path):
    report = make_report("run-1", "warm", ["fbwa22", "two_fbwa"])
    report["scenarios"][0]["timed_out"] = True
    report["verdict"] = pv.assess(report)
    code, lines = check(write(tmp_path / "report.json", report), status=1)
    assert code == 1 and any("timed out" in line for line in lines)


def test_a_failed_tool_process_fails_even_with_a_passing_report(tmp_path):
    path = write(tmp_path / "report.json", make_report("run-1", "warm", ["fbwa22", "two_fbwa"]))
    for status in (1, 137, 125):
        code, lines = check(path, status=status)
        assert code == 1 and any(f"exited with status {status}" in line for line in lines)


def test_a_verdict_that_disagrees_with_the_measurements_fails(tmp_path):
    report = make_report("run-1", "warm", ["fbwa22", "two_fbwa"], slice_rtf=0.5)
    report["verdict"].update(performance="passed", exit_code=0)
    code, lines = check(write(tmp_path / "report.json", report), status=0)
    assert code == 1 and any("disagrees with the measurements" in line for line in lines)


def test_warm_up_failure_fails_validation_although_flights_passed(tmp_path):
    report = make_report("run-1", "warm", ["fbwa22", "two_fbwa"], warmup_ok=False)
    assert all(f["passed"] for s in report["scenarios"] for f in s["flights"])
    code, lines = check(write(tmp_path / "report.json", report), status=report["verdict"]["exit_code"])
    assert code == 1 and any("warm-up" in line for line in lines)


def test_performance_failures_are_reported_with_measurements_and_thresholds(tmp_path):
    report = make_report("run-1", "warm", ["fbwa22", "two_fbwa"], rtf=0.97, slice_rtf=0.93)
    assert report["verdict"]["functional"] == "passed" and report["verdict"]["performance"] == "failed"
    code, lines = check(write(tmp_path / "report.json", report), status=2)
    assert code == 2
    assert any("failed  fbwa22: fbwa22#0 sustained real-time factor: measured 0.97, threshold 0.98" in line
               for line in lines)
    assert any("slowest 10-second slice: measured 0.93, threshold 0.95" in line for line in lines)


def test_unmeasurable_criteria_are_unverified_not_passed(tmp_path):
    report = make_report("run-1", "warm", ["fbwa22"], oom=None)
    assert report["verdict"]["performance"] == "not_measured"
    code, lines = check(write(tmp_path / "report.json", report), ["fbwa22"], status=3)
    assert code == 3 and any("unverified" in line and "no OOM events" in line for line in lines)


def test_oom_events_and_compilation_after_release_fail_performance(tmp_path):
    report = make_report("run-1", "warm", ["fbwa22"], oom=1)
    assert report["verdict"]["performance"] == "failed"
    report = make_report("run-1", "warm", ["fbwa22"], after_release=["index.nbi"])
    checks = report["verdict"]["scenarios"]["fbwa22"]["performance"]["checks"]
    assert [c for c in checks if c["name"] == "no kernel compilation after release"][0]["status"] == "failed"


def test_cold_cache_stress_tests_report_performance_without_applying_it(tmp_path):
    report = make_report("run-1", "cold", ["two_fbwa"], slice_rtf=0.4)
    assert report["verdict"]["performance"] == "not_applied"
    assert report["verdict"]["scenarios"]["two_fbwa"]["kind"] == "cold_start_stress"
    code, lines = check(write(tmp_path / "report.json", report), ["two_fbwa"], cache="cold", status=0)
    assert code == 0 and any("criteria not applied" in line for line in lines)
    assert any("failed  two_fbwa" in line for line in lines)  # measured and shown anyway


def test_criteria_are_configurable(tmp_path):
    criteria = tmp_path / "criteria.json"
    criteria.write_text(json.dumps({"min_sustained_real_time_factor": 0.9}))
    assert pv.load_criteria(criteria, {"min_slice_real_time_factor": 0.8}) == {
        **pv.DEFAULT_CRITERIA, "min_sustained_real_time_factor": 0.9, "min_slice_real_time_factor": 0.8}
    criteria.write_text(json.dumps({"min_rtf": 0.9}))
    with pytest.raises(SystemExit, match="unknown criteria"):
        pv.load_criteria(criteria, {})
    report = make_report("run-1", "warm", ["fbwa22"], rtf=0.95)
    assert report["verdict"]["performance"] == "failed"
    report["criteria"]["min_sustained_real_time_factor"] = 0.9
    assert pv.assess(report)["performance"] == "passed"


def test_healthz_and_jit_checks(tmp_path):
    good = {"ok": True, "kernels": {"state": "ready", "mode": "compiled"}}
    assert checker.check_healthz(write(tmp_path / "h.json", good))[0] == 0
    for bad in ({**good, "ok": False}, {"ok": True, "kernels": {"state": "preparing"}},
                {"ok": True, "kernels": {"state": "ready", "mode": "interpreted"}}):
        assert checker.check_healthz(write(tmp_path / "h.json", bad))[0] == 1
    assert checker.check_healthz(tmp_path / "absent.json")[0] == 1
    assert checker.check_jit(write(tmp_path / "j.json", {"mode": "compiled", "requested": "required"}))[0] == 0
    assert checker.check_jit(write(tmp_path / "j.json", {"mode": "interpreted", "requested": "auto"}))[0] == 1


def test_server_memory_log_summary(tmp_path):
    log = tmp_path / "memory.log"
    log.write_text("1 cold-startup v2 current=104857600 peak=110000000 max=4294967296 low=0 high=0 max=0 oom=0 oom_kill=0\n"
                   "2 cold-warmup v2 current=524288000 peak=600000000 max=4294967296 low=0 high=0 oom=0 oom_kill=0 anon=419430400 file=1\n"
                   "3 cold-ready v2 current=314572800 peak=600000000 max=4294967296 low=0 high=0 oom=0 oom_kill=0\n")
    code, lines = checker.check_memory(log, tmp_path / "summary.json")
    summary = json.loads((tmp_path / "summary.json").read_text())
    assert code == 0 and summary["phases"]["cold-warmup"]["max_current_mb"] == 500.0
    assert summary["phases"]["cold-warmup"]["max_anon_mb"] == 400.0
    assert summary["container_peak_mb"] == round(600000000/2**20, 1) and summary["oom_events"] == {"oom": 0, "oom_kill": 0}
    log.write_text("1 cold-startup v2 current=1 peak=1 max=max oom=0 oom_kill=0\n"
                   "2 cold-warmup v2 current=1 peak=1 max=max oom=1 oom_kill=1\n")
    assert checker.check_memory(log)[0] == 1
    log.write_text("1 cold-startup v1 current=1 peak=1 max=9223372036854771712 failcnt=0 oom_kill_disable=0 under_oom=0\n")
    assert checker.check_memory(log)[0] == 3  # this kernel has no oom_kill counter
    log.write_text("1 cold-startup unavailable\n")
    assert checker.check_memory(log)[0] == 3


# --- preview_validation pieces ---------------------------------------------------------

def test_warm_up_result_checks():
    done = {"warmup": "done", "ok": True, "mode": "compiled", "compiled_in_second_pass": 0}
    assert pv.check_warmup(0, done, required=True) == []
    assert "warm-up exited with status 1" in pv.check_warmup(1, done, required=True)
    assert "warm-up exited with status None" in pv.check_warmup(None, done, required=True)
    assert pv.check_warmup(0, None, required=False) == ["no successful warm-up summary"]
    assert pv.check_warmup(1, {"warmup": "failed", "error": "JitUnavailable: x"}, required=True)[-1] == \
        "no successful warm-up summary: JitUnavailable: x"
    assert any("compiled 3 kernels" in p for p in pv.check_warmup(0, {**done, "compiled_in_second_pass": 3}, required=True))
    assert any("ran interpreted" in p for p in pv.check_warmup(0, {**done, "mode": "interpreted"}, required=True))
    assert pv.check_warmup(0, {**done, "mode": "interpreted"}, required=False) == []
    assert "warm-up summary is not ok" in pv.check_warmup(0, {**done, "ok": False}, required=False)


def test_warm_up_runs_the_real_warmup_and_keeps_diagnostics(monkeypatch):
    calls = []

    def fake_run(command, **options):
        calls.append(command)
        lines = '{"warmup": "start"}\nnot json\n{"warmup": "done", "ok": true, "mode": "compiled", "compiled_in_second_pass": 2}\n'
        return subprocess.CompletedProcess(command, 1, stdout=lines, stderr="Traceback ...\nRuntimeError: boom\n")

    monkeypatch.setattr(pv.subprocess, "run", fake_run)
    result = pv.warm_up("warm", lambda message: None, required=True)
    assert calls == [[sys.executable, "-m", "spearhead.sitl.warmup"]]
    assert result["check"]["ok"] is False and result["exit_code"] == 1
    assert "RuntimeError: boom" in result["diagnostics"]["stderr_tail"]
    assert any("compiled 2 kernels" in p for p in result["check"]["problems"])

    def timeout(command, **options):
        raise subprocess.TimeoutExpired(command, options["timeout"], output=b"", stderr=b"")

    monkeypatch.setattr(pv.subprocess, "run", timeout)
    result = pv.warm_up("warm", lambda message: None, required=True, timeout_s=5)
    assert result["check"]["ok"] is False and "timed out after 5 s" in result["diagnostics"]["stderr_tail"]
    assert pv.warm_up("cold", lambda message: None, required=True)["warmup"] is None


@pytest.mark.skipif(not sys.platform.startswith("linux"), reason="the tool reads /proc and cgroup files")
def test_tool_fails_when_warm_up_fails_and_isolates_cold_caches(monkeypatch, tmp_path):
    configured = tmp_path / "configured-cache"
    configured.mkdir()
    (configured / "keep.nbi").write_text("x")
    monkeypatch.setenv("NUMBA_CACHE_DIR", str(configured))
    seen = []

    def fake_scenario(name, presets, *, duration, kernel_cache, **options):
        seen.append((name, os.environ.get("NUMBA_CACHE_DIR"), kernel_cache))
        return make_scenario(name, duration=duration)

    monkeypatch.setattr(pv, "run_scenario", fake_scenario)
    failing = {"mode": "warm", "exit_code": 1, "warmup": None, "check": {"ok": False, "problems": ["warm-up exited with status 1"]}}
    monkeypatch.setattr(pv, "warm_up", lambda *args, **kwargs: failing)
    output = tmp_path / "warm"
    assert pv.main(["--output", str(output), "--run-id", "r1", "--scenario", "fbwa22"]) == 1
    report = json.loads((output / "report.json").read_text())
    assert report["complete"] is True and report["verdict"]["functional"] == "failed"
    assert report["verdict"]["functional_reasons"] == ["warm-up: warm-up exited with status 1"]
    assert report["scenarios"][0]["flights"][0]["passed"] is True  # flights passed, validation did not

    seen.clear()
    monkeypatch.setattr(pv, "warm_up", lambda *args, **kwargs: {"mode": "cold", "warmup": None,
                                                                "check": {"ok": None, "problems": []}})
    output = tmp_path / "cold"
    assert pv.main(["--output", str(output), "--run-id", "r2", "--cache", "cold",
                    "--scenario", "fbwa22", "--scenario", "two_fbwa"]) == 0
    caches = [cache for _, cache, _ in seen]
    assert caches == [str((output / "cold-cache" / "fbwa22").resolve()), str((output / "cold-cache" / "two_fbwa").resolve())]
    assert os.environ["NUMBA_CACHE_DIR"] == str(output / "cold-cache" / "tool")  # the tool's own probe
    assert sorted(p.name for p in configured.iterdir()) == ["keep.nbi"]


@pytest.mark.skipif(not sys.platform.startswith("linux"), reason="the tool reads /proc and cgroup files")
def test_tool_refuses_a_used_output_directory(tmp_path):
    (tmp_path / "report.json").write_text("{}")
    with pytest.raises(SystemExit):
        pv.main(["--output", str(tmp_path)])


def _tree(root, files):
    for name, text in files.items():
        (root / name).parent.mkdir(parents=True, exist_ok=True)
        (root / name).write_text(text)
    return root


def test_cgroup_memory_v2_v1_and_unavailable(tmp_path):
    v2 = _tree(tmp_path / "v2", {"memory.current": "1048576\n", "memory.peak": "2097152\n", "memory.max": "max\n",
                                 "memory.events": "low 0\nhigh 0\nmax 3\noom 1\noom_kill 1\n",
                                 "memory.stat": "anon 524288\nfile 262144\nkernel 1\n"})
    reading = pv.cgroup_memory(v2)
    assert reading["version"] == 2 and reading["current_bytes"] == 1048576 and reading["peak_bytes"] == 2097152
    assert reading["max_bytes"] is None and reading["oom"] == 1 and reading["oom_kill"] == 1
    assert reading["anon_bytes"] == 524288 and reading["file_bytes"] == 262144
    old = _tree(tmp_path / "v2old", {"memory.current": "5\n", "memory.max": "4294967296\n", "memory.events": "oom 0\n"})
    reading = pv.cgroup_memory(old)  # kernel before 5.19: no memory.peak
    assert reading["peak_bytes"] is None and reading["max_bytes"] == 4294967296 and reading["oom_kill"] is None
    v1 = _tree(tmp_path / "v1", {"memory/memory.usage_in_bytes": "10\n", "memory/memory.max_usage_in_bytes": "20\n",
                                 "memory/memory.limit_in_bytes": "9223372036854771712\n", "memory/memory.failcnt": "0\n",
                                 "memory/memory.oom_control": "oom_kill_disable 0\nunder_oom 0\noom_kill 2\n",
                                 "memory/memory.stat": "cache 1\nrss 2\ntotal_cache 30\ntotal_rss 40\n"})
    reading = pv.cgroup_memory(v1)
    assert reading["version"] == 1 and reading["peak_bytes"] == 20 and reading["max_bytes"] is None
    assert reading["oom_kill"] == 2 and reading["oom"] is None
    assert reading["anon_bytes"] == 40 and reading["file_bytes"] == 30
    reading = pv.cgroup_memory(tmp_path / "none")
    assert reading["available"] is False and "neither" in reading["reason"]


def test_memory_monitor_phases_categories_and_peak_attribution():
    readings = iter([100, 100, 150, 400, 400, 900, 300, 300, 300, 300, 300, 300])

    def reader():
        current = next(readings, 300)
        reader.peak = max(getattr(reader, "peak", 0), current)
        return {"available": True, "version": 2, "current_bytes": current * 2**20, "peak_bytes": reader.peak * 2**20,
                "max_bytes": 4096 * 2**20, "oom": 0, "oom_kill": 0}

    monitor = pv.MemoryMonitor(60., reader=reader)   # no background thread: explicit samples
    monitor._sample()
    monitor.set_phase("warmup", "warmup")
    monitor._sample()
    monitor.set_phase("two_fbwa:released", "simultaneous_flights")
    monitor._sample()
    monitor.set_phase("two_fbwa:analysis", "end_of_flight")
    monitor._sample()
    monitor.stop()
    summary = monitor.summary()
    assert summary["available"] and summary["limit_mb"] == 4096 and summary["container_peak_mb"] == 900
    assert summary["by_category"]["simultaneous_flights"]["max_current_mb"] == 900
    assert summary["phases"]["two_fbwa:released"]["raised_container_peak"] is True
    assert summary["phases"]["two_fbwa:analysis"]["raised_container_peak"] is False
    assert summary["oom_events"] == {"oom": 0, "oom_kill": 0}
    # The time series behind "how long until memory is back": one entry per sample.
    trace = summary["trace"]
    assert [entry[3] for entry in trace] == ["startup", "warmup", "two_fbwa:released", "two_fbwa:analysis"]
    assert all(entry[1] in (100., 150., 400., 900., 300.) and entry[2] is None for entry in trace)
    assert [entry[0] for entry in trace] == sorted(entry[0] for entry in trace)
    unavailable = pv.MemoryMonitor(60., reader=lambda: {"available": False, "reason": "no controller"})
    unavailable._sample()
    unavailable.stop()
    assert unavailable.summary()["available"] is False and unavailable.summary()["unavailable_reason"] == "no controller"


def test_compilation_is_split_at_release():
    before = {"a.nbi": (10, 1_000_000_000_000), "b.nbc": (5, 1_000_000_000_000)}
    after = {**before, "a.nbi": (12, 1_500_000_000_000), "c.nbc": (7, 2_500_000_000_000)}
    assert pv.compilation_during(before, after, 2000.) == {"before_release": ["a.nbi"], "after_release": ["c.nbc"]}
    assert pv.compilation_during(before, before, 2000.) == {"before_release": [], "after_release": []}


def test_flight_phase_follows_the_samples():
    def flight(*samples):
        return {"samples": [{"sim_s": s, "hold": h} for s, h in samples]}
    assert pv._flight_state(flight((None, True), (1.0, True)), 60.) == "setup"
    assert pv._flight_state(flight((1.0, True), (10.0, False), (40.0, False)), 60.) == "released"
    # The runner stops at 60 s after its release; the first sample after release is late.
    assert pv._flight_state(flight((10.0, False), (69.6, False)), 60.) == "ending"
