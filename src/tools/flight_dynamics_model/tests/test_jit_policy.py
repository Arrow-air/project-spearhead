"""SPEARHEAD_JIT execution policy and kernel cache: every failure mode, in fresh processes.

Each case runs a new interpreter, because the mode is decided once when spearhead._jit
is imported. A case reports the decided status, any warnings and, where it gets that
far, the state derivative of one flight condition (as exact hex) so that results can be
compared between modes.
"""

import json
import os
from pathlib import Path
import subprocess
import sys
import textwrap

import pytest

from spearhead import _jit

ROOT = Path(__file__).resolve().parents[1]
try:
    import numba  # noqa: F401
    HAVE_NUMBA = True
except ImportError:
    HAVE_NUMBA = False
needs_numba = pytest.mark.skipif(not HAVE_NUMBA, reason="numba is not installed")

PRELUDE = """
import json, sys, warnings
warnings.simplefilter("always")
caught = []
warnings.showwarning = lambda message, *args, **kwargs: caught.append(str(message))
"""

DERIVATIVE = """
import numpy as np
from dataclasses import replace
from spearhead.aircraft import load_aircraft_config
from spearhead.dynamics import dynamics
from spearhead.propulsion import hover_trim_control
params = load_aircraft_config("pt15", aerodynamics="tail_update_2026_10_07")
control = replace(hover_trim_control(params), de=-0.05, da=0.03, dr=0.02, throttle=0.6)
x = np.r_[0., 0., -50., 22., 0.3, 1.0, 0.05, 0.04, 0.1, 0.01, -0.02, 0.03]
result["derivative"] = [float(v).hex() for v in dynamics(0., x, params, control)]
from spearhead import _jit
result["report"] = _jit.compilation_report()
"""


def run(code, *, env=None, derivative=True, check=True):
    """Run ``code`` (after PRELUDE) in a fresh interpreter; returns its JSON result."""
    body = PRELUDE + textwrap.dedent(code) + """
result = {}
try:
    from spearhead import _jit
    result["status"] = _jit.status()
"""
    if derivative:
        body += textwrap.indent(DERIVATIVE, "    ")
    body += """
except Exception as error:
    result["error"] = f"{type(error).__name__}: {error}"
result["warnings"] = caught
result["numba_imported"] = "numba" in sys.modules
print("RESULT " + json.dumps(result))
"""
    environment = {key: value for key, value in os.environ.items() if not key.startswith(("SPEARHEAD_JIT", "NUMBA_"))}
    environment.update(env or {})
    completed = subprocess.run([sys.executable, "-c", body], cwd=ROOT, env=environment, capture_output=True,
                               text=True, check=check, timeout=600)
    line = [line for line in completed.stdout.splitlines() if line.startswith("RESULT ")]
    assert line, completed.stderr[-2000:]
    return json.loads(line[-1][len("RESULT "):])


BLOCK_NUMBA = """
import importlib.abc
class Blocker(importlib.abc.MetaPathFinder):
    def find_spec(self, name, path, target=None):
        if name.split(".")[0] in ("numba", "llvmlite"):
            raise ModuleNotFoundError(f"No module named {name!r}", name=name)
sys.meta_path.insert(0, Blocker())
"""


def test_policy_values():
    assert [_jit.requested_mode(v) for v in ("0", "off", "", "auto", "1", "required", "ON")] == [
        "off", "off", "auto", "auto", "required", "required", "required"]
    with pytest.raises(ValueError, match="use off, auto or required"):
        _jit.requested_mode("fast")


def test_off_never_imports_numba():
    result = run("", env={"SPEARHEAD_JIT": "off"})
    assert result["status"]["mode"] == "interpreted" and result["status"]["reason"] == "SPEARHEAD_JIT=off"
    assert not result["numba_imported"] and not result["warnings"] and "derivative" in result


def test_numba_absent_is_silent_in_auto_and_fatal_when_required(tmp_path):
    result = run(BLOCK_NUMBA, env={"NUMBA_CACHE_DIR": str(tmp_path)})
    assert result["status"]["mode"] == "interpreted"
    assert result["status"]["reason"] == "numba is not installed" and not result["warnings"]
    required = run(BLOCK_NUMBA, env={"SPEARHEAD_JIT": "required"}, derivative=False)
    assert required["error"].startswith("JitUnavailable: SPEARHEAD_JIT=required but numba is not installed")


def test_incompatible_numba_warns_and_falls_back_before_any_flight(tmp_path):
    fake = tmp_path / "fake"
    (fake / "numba").mkdir(parents=True)
    (fake / "numba" / "__init__.py").write_text('raise ImportError("Numba needs NumPy 2.1 or less. Got NumPy 9.9.")\n')
    (fake / "llvmlite").mkdir()
    (fake / "llvmlite" / "__init__.py").write_text('__version__ = "0.0"\n')
    shadow = f"sys.path.insert(0, {str(fake)!r})\n"
    result = run(shadow)
    assert result["status"]["mode"] == "interpreted"
    assert "Numba needs NumPy" in result["status"]["reason"]
    assert any("run interpreted" in w for w in result["warnings"]) and "derivative" in result
    required = run(shadow, env={"SPEARHEAD_JIT": "required"}, derivative=False)
    assert "JitUnavailable" in required["error"] and "Numba needs NumPy" in required["error"]


@needs_numba
@pytest.mark.parametrize("where", ["NUMBA_CACHE_DIR", "HOME"])
def test_unusable_cache_directory(tmp_path, where):
    blocker = tmp_path / "not-a-directory"
    blocker.write_text("a file where the cache directory should be")
    env = {"NUMBA_CACHE_DIR": str(blocker)} if where == "NUMBA_CACHE_DIR" else {
        "HOME": str(blocker), "XDG_CACHE_HOME": ""}
    result = run("", env=env)
    assert result["status"]["mode"] == "interpreted"
    assert result["status"]["reason"].startswith("kernel cache directory is not usable")
    assert result["warnings"] and "derivative" in result
    required = run("", env={**env, "SPEARHEAD_JIT": "required"}, derivative=False)
    assert "JitUnavailable" in required["error"] and "cache directory is not usable" in required["error"]


@needs_numba
@pytest.mark.skipif(os.name != "posix" or os.geteuid() == 0, reason="needs a non-root POSIX user")
def test_read_only_cache_directory(tmp_path):
    tmp_path.chmod(0o555)
    try:
        result = run("", env={"NUMBA_CACHE_DIR": str(tmp_path / "cache")})
    finally:
        tmp_path.chmod(0o755)
    assert result["status"]["mode"] == "interpreted" and "not usable" in result["status"]["reason"]


@needs_numba
def test_compiled_results_cache_reuse_and_corruption_recovery(tmp_path):
    env = {"NUMBA_CACHE_DIR": str(tmp_path)}
    interpreted = run("", env={"SPEARHEAD_JIT": "off"})
    cold = run("", env=env)
    assert cold["status"]["mode"] == "compiled" and cold["status"]["cache_dir"].startswith(str(tmp_path))
    assert cold["derivative"] == interpreted["derivative"]
    files = sorted(Path(cold["status"]["cache_dir"]).rglob("*.nb[ic]"))
    assert files, "compiled kernels must be cached"
    assert sum(k["compiled"] for k in cold["report"].values()) > 0
    warm = run("", env=env)
    assert warm["derivative"] == interpreted["derivative"]
    # Everything comes from the cache (kernels called only from other kernels have no own entries).
    assert all(k["compiled"] == 0 for k in warm["report"].values())
    assert sum(k["cache_hits"] for k in warm["report"].values()) > 0
    for path in files:  # truncate or garble every cache file
        path.write_bytes(path.read_bytes()[:7] + b"garbage")
    repaired = run("", env=env)
    assert repaired["status"]["mode"] == "compiled" and repaired["derivative"] == interpreted["derivative"]
    assert sum(k["compiled"] for k in repaired["report"].values()) > 0  # recompiled, not loaded
    again = run("", env=env)
    assert all(k["compiled"] == 0 for k in again["report"].values())


@needs_numba
def test_cache_directory_changes_with_any_source_or_version_change(tmp_path, monkeypatch):
    import shutil
    copy = tmp_path / "spearhead"
    shutil.copytree(_jit.PACKAGE, copy, ignore=shutil.ignore_patterns("__pycache__"))
    monkeypatch.setattr(_jit, "PACKAGE", copy)
    versions = {"numba": "1", "numpy": "2"}
    first = _jit.source_fingerprint(versions)
    assert _jit.source_fingerprint(versions) == first
    simplex = copy / "_simplex.py"
    simplex.write_text(simplex.read_text().replace("INTERIOR_MARGIN = 1e-6", "INTERIOR_MARGIN = 2e-6"))
    changed_constant = _jit.source_fingerprint(versions)
    assert changed_constant != first
    assert _jit.source_fingerprint({**versions, "numpy": "3"}) != changed_constant


@needs_numba
def test_probe_compilation_failure_falls_back_or_fails_at_import(tmp_path):
    broken = """
import numba
_njit = numba.njit
def failing(*args, **kwargs):
    raise RuntimeError("simulated compiler failure")
numba.njit = failing
"""
    result = run(broken, env={"NUMBA_CACHE_DIR": str(tmp_path)})
    assert result["status"]["mode"] == "interpreted"
    assert "kernel compilation failed" in result["status"]["reason"] and "derivative" in result
    required = run(broken, env={"NUMBA_CACHE_DIR": str(tmp_path), "SPEARHEAD_JIT": "required"}, derivative=False)
    assert "JitUnavailable" in required["error"] and "simulated compiler failure" in required["error"]


@needs_numba
def test_a_later_compilation_failure_is_an_error_not_a_mode_switch(tmp_path):
    result = run("""
from spearhead import _jit
from numba.core.dispatcher import Dispatcher
def failing(self, sig):
    raise RuntimeError("simulated failure compiling a kernel")
Dispatcher.compile = failing
""", env={"NUMBA_CACHE_DIR": str(tmp_path / "empty")})
    assert result["status"]["mode"] == "compiled"
    assert "simulated failure compiling a kernel" in result["error"]


@needs_numba
def test_simultaneous_cold_starts_share_one_cache(tmp_path):
    env = {key: value for key, value in os.environ.items() if not key.startswith(("SPEARHEAD_JIT", "NUMBA_"))}
    env["NUMBA_CACHE_DIR"] = str(tmp_path)
    code = PRELUDE + "result = {}\n" + DERIVATIVE + """
from spearhead import _jit
result["status"] = _jit.status()
print("RESULT " + json.dumps(result))
"""
    processes = [subprocess.Popen([sys.executable, "-c", code], cwd=ROOT, env=env, stdout=subprocess.PIPE,
                                  stderr=subprocess.PIPE, text=True) for _ in range(3)]
    outputs = [process.communicate(timeout=600) for process in processes]
    results = [json.loads(out.splitlines()[-1][len("RESULT "):]) for out, _ in outputs]
    assert all(r["status"]["mode"] == "compiled" for r in results)
    assert len({json.dumps(r["derivative"]) for r in results}) == 1
    assert len({r["status"]["cache_dir"] for r in results}) == 1
    reuse = run("", env={"NUMBA_CACHE_DIR": str(tmp_path)})
    assert reuse["derivative"] == results[0]["derivative"]
