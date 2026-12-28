"""Kernel warm-up on the real FDM path (spearhead/sitl/warmup.py), in fresh processes."""

import json
import os
from pathlib import Path
import subprocess
import sys

import pytest

ROOT = Path(__file__).resolve().parents[1]


def warm_up(*arguments, env=None):
    environment = {key: value for key, value in os.environ.items() if not key.startswith(("SPEARHEAD_JIT", "NUMBA_"))}
    environment.update(env or {})
    completed = subprocess.run([sys.executable, "-m", "spearhead.sitl.warmup", *arguments], cwd=ROOT,
                               env=environment, capture_output=True, text=True, timeout=900)
    lines = [json.loads(line) for line in completed.stdout.splitlines() if line.startswith("{")]
    warm_up.output = completed.stdout + completed.stderr
    return completed.returncode, lines


def test_every_visitor_preset_flies_through_the_session():
    code, lines = warm_up("--frames", "20", env={"SPEARHEAD_JIT": "off"})
    assert code == 0, lines
    flown = [line["preset"] for line in lines if "preset" in line]
    assert flown == ["hover20_hold", "hover80_transition", "trim22_hold", "trim22_back_transition", "ground_takeoff"]
    summary = lines[-1]
    assert summary["warmup"] == "done" and summary["ok"] and summary["mode"] == "interpreted"


def test_required_mode_fails_the_warm_up_when_kernels_cannot_be_compiled_and_cached():
    code, _ = warm_up("--preset", "hover20_hold", "--frames", "5",
                      env={"SPEARHEAD_JIT": "required", "NUMBA_CACHE_DIR": "/dev/null/impossible"})
    assert code != 0 and "JitUnavailable: SPEARHEAD_JIT=required but" in warm_up.output


@pytest.mark.skipif(not __import__("spearhead._jit", fromlist=["ENABLED"]).ENABLED, reason="kernels are interpreted")
def test_a_later_process_loads_what_the_warm_up_compiled(tmp_path):
    env = {"NUMBA_CACHE_DIR": str(tmp_path), "SPEARHEAD_JIT": "required"}
    code, cold = warm_up("--frames", "40", env=env)
    assert code == 0 and cold[-1]["compiled"] > 0 and cold[-1]["compiled_in_second_pass"] == 0
    assert cold[-1]["kernels_used"] == cold[-1]["kernels_defined"]
    code, warm = warm_up("--frames", "40", env=env)
    assert code == 0 and warm[-1]["compiled"] == 0 and warm[-1]["loaded_from_cache"] > 0
    assert warm[-1]["cache_dir"] == cold[-1]["cache_dir"]
