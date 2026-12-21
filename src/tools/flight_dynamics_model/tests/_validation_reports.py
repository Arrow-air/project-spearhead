"""Synthetic preview_validation reports for the hosted-validation tests (no flights run)."""

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import preview_validation as pv  # noqa: E402


def make_flight(preset, *, duration=60., rtf=1.0, slice_rtf=1.0, exit_code=0, passed=True):
    slices = [{"from_sim_s": float(start), "to_sim_s": float(start + 10), "real_time_factor": slice_rtf}
              for start in range(0, int(duration) - 9, 10)]
    return {"preset": preset, "directory": f"/tmp/validation/runs/{preset}", "exit_code": exit_code, "passed": passed,
            "error": None, "completed_duration": True, "simulated_after_release_s": duration,
            "release_epoch_s": 1000.0, "startup_wall_s": {"to_first_frame": 2.0, "to_release": 40.0},
            "startup_cpu": {"fdm_cpu_s_to_first_frame": 1.5, "peak_fdm_cpu_rate_before_first_frame": 1.0},
            "sustained_real_time_factor": rtf,
            "window_real_time_factor": {"median": 1.0, "min": 0.9, "p5": 0.95, "max": 1.1, "windows": 120},
            "ten_second_slices": slices, "slowest_windows": [], "phases": {},
            "cpu_per_simulated_s": {"fdm_cpu_per_simulated_s": 0.35}, "peak_memory_mb": {"fdm": 500., "firmware": 9.},
            "analysis": {"ok": True, "seconds": 0.5, "figures": 6, "rows_seen": 20000}}


def make_scenario(name, *, duration=60., oom=0, after_release=(), **flight_options):
    duration = pv.scenario_duration(name, duration)
    return {"scenario": name, "duration_s": duration, "expected_flights": pv.scenario_flights(name),
            "flights": [make_flight(preset, duration=duration, **flight_options) for preset in pv.scenario_flights(name)],
            "timed_out": False, "cgroup_cpu": None,
            "memory": ({"available": True, "unavailable_reason": None, "oom_events": {"oom": oom, "oom_kill": oom},
                        "container_peak_mb_at_end": 1500.} if oom is not None else
                       {"available": False, "unavailable_reason": "no cgroup memory controller", "oom_events": None,
                        "container_peak_mb_at_end": None}),
            "compilation": {"measured": True, "cache_dir": "/var/cache/spearhead/spearhead-kernels/x",
                            "before_release": [], "after_release": list(after_release)}}


def make_report(run_id, cache, scenarios, *, warmup_ok=True, **scenario_options):
    report = {"tool": "preview_validation", "report_version": pv.REPORT_VERSION, "run_id": run_id, "complete": True,
              "context": "standalone", "environment": {}, "duration_s": 60., "criteria": dict(pv.DEFAULT_CRITERIA),
              "cache": ({"mode": "cold", "warmup": None, "check": {"ok": None, "problems": []}} if cache == "cold" else
                        {"mode": "warm", "exit_code": 0 if warmup_ok else 1,
                         "warmup": {"warmup": "done", "ok": warmup_ok, "mode": "compiled", "compiled_in_second_pass": 0},
                         "check": {"ok": warmup_ok, "problems": [] if warmup_ok else ["warm-up exited with status 1"]}}),
              "scenarios": [make_scenario(name, **scenario_options) for name in scenarios]}
    report["verdict"] = pv.assess(report)
    return report
