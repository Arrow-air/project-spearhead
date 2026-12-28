"""How a runner ends: markers it leaves for observers, and stopping the firmware child."""

import json
from pathlib import Path
import subprocess
import time

SIMULATION_ENDED = "simulation-ended.json"


def mark_simulation_ended(output, **data):
    """Record that the flight loop reached its planned end.

    Written once, right after the loop ends normally and before the physics log is closed. The
    runner then stops the firmware, analyses the flight and writes ``report.json``; the truth and
    MAVLink streams going quiet from here on are planned. Never written when a flight fails or is
    stopped. Replaced atomically so a reader never sees a partial file.
    """
    path = Path(output) / SIMULATION_ENDED
    temporary = path.with_name(path.name + ".tmp")
    temporary.write_text(json.dumps(data) + "\n")
    temporary.replace(path)


def stop_firmware(process, wait_s=5.0):
    """Stop the ArduPilot SITL child once the physics backend has stopped; return what happened.

    The firmware runs in lockstep with the JSON physics backend. With the physics stopped it sits
    in the JSON receive loop (``SITL::JSON::recv_fdm`` in the pinned ArduPilot release), which
    retries forever and never returns to the main loop where SIGTERM is acted on (``HAL_SITL::run``
    only sets a flag in the handler and calls ``exit(0)`` from the loop). SIGTERM therefore cannot
    end it, and even when it does, ``exit(0)`` does not write the logger's buffer: the DataFlash
    file holds exactly what the firmware had written in whole ``HAL_LOGGER_WRITE_CHUNK_SIZE``
    blocks before the physics stopped. The file cannot grow after that, so stopping the process
    with SIGKILL loses nothing that a graceful signal would keep, and it does not spend a futile
    wait. ``wait_s`` bounds the wait for the kernel to reap the process; a process that is still
    not reaped by then is reported, not waited for indefinitely.

    Returns ``{"sent_signal", "exit_status", "duration_s", "reaped"}``: the signal this call sent
    (None when the firmware had already been reaped) and the firmware's own exit status, which on
    Stop is usually the group's SIGINT (−2) that reached it first.
    """
    started = time.monotonic()
    if process is None:
        return None
    if process.poll() is not None:
        return {"sent_signal": None, "exit_status": process.returncode, "duration_s": 0.0, "reaped": True}
    try:
        process.kill()
    except ProcessLookupError:
        pass
    try:
        process.wait(timeout=wait_s)
    except subprocess.TimeoutExpired:
        pass
    return {"sent_signal": "SIGKILL", "exit_status": process.returncode, "reaped": process.returncode is not None,
            "duration_s": round(time.monotonic() - started, 4)}


def handle_stop_signals():
    """Make SIGINT and SIGTERM unwind the runner, so its ``finally`` stops the firmware and writes
    the report.

    SIGINT (the Flight Deck's Stop) raises KeyboardInterrupt even when the runner inherited it as
    ignored (a server started from a shell's background job passes SIGINT on ignored). SIGTERM, the
    Stop's escalation, would otherwise end Python at once, skipping ``finally`` and leaving the
    firmware child running on this slot's ports.
    """
    import signal

    def terminate(signum, frame):
        raise SystemExit(128 + signum)
    signal.signal(signal.SIGINT, signal.default_int_handler)
    signal.signal(signal.SIGTERM, terminate)
