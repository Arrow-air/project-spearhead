"""Reading a flight's truth.jsonl one record at a time.

A truth record holds the full state, forces, sensors and control data of one 200 Hz
physics frame, about 16 kB once parsed. The post-flight analyses only need a few
fields of each, so they read the log with these generators and keep just those fields
(in plain lists, turned into arrays exactly as before) instead of every parsed record.
"""

import json
from pathlib import Path


def records(path, *, skip_blank_lines=False):
    """Every record of ``path``, parsed one line at a time."""
    with Path(path).open() as stream:
        for line in stream:
            if skip_blank_lines and not line.strip():
                continue
            yield json.loads(line)


def free_records(path, *, skip_blank_lines=False):
    """The records of the released (hold-free) frames."""
    for row in records(path, skip_blank_lines=skip_blank_lines):
        if not row["hold"]:
            yield row
