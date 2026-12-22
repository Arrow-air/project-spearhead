"""validate_hosted_image.sh with a stand-in for docker: fresh run directories, stale,
missing, empty, malformed and incomplete reports, failed Docker runs, missing or failed
flights, timeouts, performance failures, the bounded failure-policy wait and the
container memory sampler. No Docker daemon is needed."""

import os
from pathlib import Path
import stat
import subprocess
import sys

import pytest

FDM_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(FDM_ROOT / "scripts"))
import check_hosted_validation as checker  # noqa: E402

SCRIPT = FDM_ROOT / "scripts" / "validate_hosted_image.sh"


def _tree(root, files):
    for name, text in files.items():
        (root / name).parent.mkdir(parents=True, exist_ok=True)
        (root / name).write_text(text)
    return root



@pytest.fixture
def fake_docker(tmp_path):
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    docker = bin_dir / "docker"
    docker.write_text(f'#!/bin/sh\nexec "{sys.executable}" "{Path(__file__).with_name("_fake_docker.py")}" "$@"\n')
    docker.chmod(0o755)
    state = tmp_path / "state"
    state.mkdir()
    out = tmp_path / "out"
    out.mkdir()
    out.chmod(0o755)

    def run(mode, steps="cold warm", **env):
        result = subprocess.run(["sh", str(SCRIPT), "flight-deck:test"], capture_output=True, text=True, timeout=120,
                                env={**os.environ, "PATH": f"{bin_dir}{os.pathsep}{os.environ['PATH']}",
                                     "FAKE_DOCKER_STATE": str(state), "FAKE_DOCKER_MODE": mode, "OUT": str(out),
                                     "STEPS": steps, "PYTHON": sys.executable, **env})
        return result.returncode, result.stdout + result.stderr

    run.out = out
    return run


pytestmark_shell = pytest.mark.skipif(sys.platform.startswith("win"), reason="POSIX shell script")


@pytestmark_shell
def test_script_passes_only_complete_reports_of_its_own_run(fake_docker):
    code, output = fake_docker("ok")
    assert code == 0, output
    assert "PASS cold-fbwa22" in output and "PASS cold-two_fbwa" in output and "PASS warm" in output
    assert "0 functional failures, 0 performance failures, 0 unverified" in output
    runs = sorted(fake_docker.out.iterdir())
    assert len(runs) == 1 and (runs[0] / "warm" / "report.json").is_file()
    assert stat.S_IMODE(fake_docker.out.stat().st_mode) == 0o755  # no chmod 777


@pytestmark_shell
def test_script_ignores_earlier_successful_reports(fake_docker):
    assert fake_docker("ok")[0] == 0
    code, output = fake_docker("missing")  # the earlier run's passing reports are still there
    assert code == 1 and "report.json is missing" in output
    assert len(list(fake_docker.out.iterdir())) == 2  # a new directory for every run
    code, output = fake_docker("stale")
    assert code == 1 and "stale or foreign report" in output


@pytest.mark.parametrize("mode, message", [
    ("fail_exit", "exited with status 1"), ("empty", "report.json is empty"),
    ("malformed", "malformed JSON"), ("incomplete", "report is incomplete"),
    ("no_flight", "flights ['fbwa22'], expected ['fbwa22', 'fbwa22']"),
    ("failed", "runner did not pass"), ("timeout", "timed out")])
@pytestmark_shell
def test_script_fails_on_broken_runs(fake_docker, mode, message):
    code, output = fake_docker(mode)
    assert code == 1, output
    assert message in output and "FAIL" in output


@pytestmark_shell
def test_script_separates_performance_failures(fake_docker):
    code, output = fake_docker("slow")
    assert code == 2, output
    assert "FAIL warm" in output and "(performance)" in output
    assert "PASS cold-two_fbwa" in output  # stress tests report, but do not apply, the criteria


@pytestmark_shell
def test_failure_policy_wait_is_bounded(fake_docker):
    code, output = fake_docker("hang", steps="failure", FAILURE_POLICY_TIMEOUT_S="2")
    assert code == 1 and "still running after 2 s" in output
    code, output = fake_docker("ok", steps="failure", FAILURE_POLICY_TIMEOUT_S="2")
    assert code == 0 and "PASS unusable kernel cache stops the server" in output


@pytestmark_shell
@pytest.mark.parametrize("version", [2, 1])
def test_script_memory_sampler_reads_both_cgroup_versions(tmp_path, version):
    text = SCRIPT.read_text()
    snippet = text[text.index("MEMORY_SNAPSHOT='") + len("MEMORY_SNAPSHOT='"):text.index("\necho'") + len("\necho")]
    if version == 2:
        root = _tree(tmp_path, {"memory.current": "300\n", "memory.peak": "500\n", "memory.max": "4294967296\n",
                                "memory.events": "low 0\nhigh 0\nmax 0\noom 0\noom_kill 0\n",
                                "memory.stat": "anon 200\nfile 100\nkernel 5\n"})
    else:
        root = _tree(tmp_path, {"memory/memory.usage_in_bytes": "300\n", "memory/memory.max_usage_in_bytes": "500\n",
                                "memory/memory.limit_in_bytes": "4294967296\n", "memory/memory.failcnt": "0\n",
                                "memory/memory.oom_control": "oom_kill_disable 0\nunder_oom 0\noom_kill 0\n",
                                "memory/memory.stat": "cache 1\nrss 2\ntotal_cache 100\ntotal_rss 200\n"})
    line = subprocess.run(["sh", "-c", snippet], capture_output=True, text=True, check=True,
                          env={**os.environ, "CGROUP_ROOT": str(root)}).stdout.strip()
    log = tmp_path / "memory.log"
    log.write_text(f"1 startup {line}\n")
    sample = checker.parse_memory_log(log)[0]
    assert sample["version"] == f"v{version}" and sample["current"] == 300 and sample["peak"] == 500
    assert sample["anon"] == 200 and sample["file"] == 100 and sample["oom_kill"] == 0
    assert checker.check_memory(log)[0] == 0


def test_script_avoids_eval_and_world_writable_directories():
    text = SCRIPT.read_text()
    assert "eval " not in text and "chmod" not in text and "|| true" not in text
