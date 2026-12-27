"""Markers a runner leaves in its run directory so observers can follow its lifecycle."""

import json
from pathlib import Path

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
