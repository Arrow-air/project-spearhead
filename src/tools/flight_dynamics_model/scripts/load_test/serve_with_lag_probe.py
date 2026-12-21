"""Run the Flight Deck with an event-loop lag probe, for load tests (docs/hosting.md).

Takes the same arguments as ``python -m spearhead.gui``. Every ~5 s it appends
the median, 95th percentile and maximum delay of a 50 ms asyncio sleep to the
JSON-lines file named by LAG_LOG (default loop_lag.jsonl).
"""
import asyncio
import json
import os
from pathlib import Path
import sys
import time

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))  # the flight_dynamics_model folder

from nicegui import app, background_tasks  # noqa: E402

LOG = os.environ.get("LAG_LOG", "loop_lag.jsonl")


async def probe():
    lags = []
    while True:
        start = time.perf_counter()
        await asyncio.sleep(.05)
        lags.append(time.perf_counter() - start - .05)
        if len(lags) >= 100:
            lags.sort()
            with open(LOG, "a") as log:
                log.write(json.dumps({"t": round(time.time(), 1), "p50_ms": round(lags[50]*1e3, 1),
                                      "p95_ms": round(lags[95]*1e3, 1), "max_ms": round(lags[-1]*1e3, 1)}) + "\n")
            lags = []


if __name__ == "__main__":
    # Spawned CPU workers import this file as __mp_main__; only the real start runs the server.
    app.on_startup(lambda: background_tasks.create(probe()))
    from spearhead.gui.app import main
    raise SystemExit(main(sys.argv[1:]))
