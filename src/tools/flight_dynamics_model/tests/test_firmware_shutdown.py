"""Stopping the firmware child: no futile waits, no leaked processes, runners unwind on signals."""

import os
import signal
import subprocess
import sys
import textwrap
import time
from pathlib import Path
from types import SimpleNamespace

import pytest

from spearhead.sitl.lifecycle import stop_firmware

ROOT = Path(__file__).resolve().parents[1]
pytestmark = pytest.mark.skipif(os.name != "posix", reason="POSIX process groups and signals")

# Like the SITL firmware waiting for its stopped physics partner: SIGTERM changes nothing.
DEAF = "import signal, time; signal.signal(signal.SIGTERM, signal.SIG_IGN); time.sleep(60)"


def alive(pid):
    try:
        os.kill(pid, 0)
    except ProcessLookupError:
        return False
    return Path(f"/proc/{pid}").exists() and "zombie" not in Path(f"/proc/{pid}/status").read_text().lower() \
        if Path("/proc").exists() else True


def test_a_firmware_that_cannot_act_on_sigterm_is_stopped_without_waiting():
    process = subprocess.Popen([sys.executable, "-c", DEAF])
    time.sleep(.2)
    started = time.monotonic()
    result = stop_firmware(process)
    assert time.monotonic() - started < 2                     # previously a 5 s SIGTERM wait, then SIGKILL
    assert result["sent_signal"] == "SIGKILL" and result["exit_status"] == -signal.SIGKILL and result["reaped"]


def test_a_firmware_that_already_exited_is_reported_as_is():
    process = subprocess.Popen([sys.executable, "-c", "raise SystemExit(3)"])
    process.wait()
    assert stop_firmware(process) == {"sent_signal": None, "exit_status": 3, "duration_s": 0.0, "reaped": True}
    assert stop_firmware(None) is None


RUNNER = textwrap.dedent("""
    import subprocess, sys, time
    from pathlib import Path
    from spearhead.sitl.lifecycle import handle_stop_signals, stop_firmware
    handle_stop_signals()
    child = subprocess.Popen([sys.executable, "-c", {deaf!r}])
    Path(sys.argv[1]).write_text(str(child.pid))
    try:
        time.sleep(60)
    finally:
        Path(sys.argv[2]).write_text(repr(stop_firmware(child)))
""")


@pytest.mark.parametrize("sig, ignored", [(signal.SIGINT, False), (signal.SIGINT, True), (signal.SIGTERM, False)])
def test_the_runner_unwinds_on_stop_signals_and_stops_its_firmware(tmp_path, sig, ignored):
    """Stop (SIGINT, even when inherited as ignored) and its SIGTERM escalation both run the
    runner's finally: the firmware is stopped and the report can be written."""
    script = tmp_path / "runner.py"
    script.write_text(RUNNER.format(deaf=DEAF))
    pid_file, done_file = tmp_path / "child.pid", tmp_path / "done"
    previous = signal.signal(signal.SIGINT, signal.SIG_IGN if ignored else signal.SIG_DFL)
    try:
        runner = subprocess.Popen([sys.executable, str(script), str(pid_file), str(done_file)],
                                  env={**os.environ, "PYTHONPATH": str(ROOT)}, start_new_session=True)
    finally:
        signal.signal(signal.SIGINT, previous)
    deadline = time.monotonic() + 20
    while not pid_file.exists() and time.monotonic() < deadline:
        time.sleep(.05)
    child = int(pid_file.read_text())
    time.sleep(.2)
    runner.send_signal(sig)
    runner.wait(timeout=10)
    assert "SIGKILL" in done_file.read_text()                       # finally ran and stopped the child
    assert not alive(child)


def test_a_leftover_firmware_of_a_finished_runner_is_reaped():
    """A runner that ended without stopping its child (killed, crashed) leaves nothing running."""
    from spearhead.gui.sitl_session import SITLManager
    leader = subprocess.Popen([sys.executable, "-c",
                               f"import subprocess, sys; p = subprocess.Popen([sys.executable, '-c', {DEAF!r}]); print(p.pid, flush=True)"],
                              stdout=subprocess.PIPE, text=True, start_new_session=True)
    child = int(leader.stdout.readline())
    leader.wait(timeout=10)
    assert alive(child)
    SITLManager._reap_group(SimpleNamespace(process=leader))
    deadline = time.monotonic() + 5
    while alive(child) and time.monotonic() < deadline:
        time.sleep(.05)
    assert not alive(child)
