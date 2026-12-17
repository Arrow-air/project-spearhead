"""Every 10 s, append CPU use (cores) and memory of a Flight Deck server to a JSON-lines file.

Usage: python sample_processes.py SERVER_PID OUTPUT.jsonl

"server" is the web server process, "fdm" the flight dynamics runners it
started, "firmware" the ArduPlane processes and "browser" any Chromium on this
machine (the load test's own browser, if it runs here). Needs psutil.
"""
import json
import sys
import time

import psutil


def groups(server):
    found = {"server": [server], "fdm": [], "firmware": [], "browser": []}
    for child in server.children(recursive=True):
        try:
            command = child.cmdline()
        except psutil.Error:
            continue
        found["firmware" if command and "arduplane" in command[0] else "fdm"].append(child)
    for process in psutil.process_iter(["name"]):
        if "chrom" in (process.info["name"] or "") or "headless_shell" in (process.info["name"] or ""):
            found["browser"].append(process)
    return found


def cpu_seconds(processes):
    total = 0.0
    for process in processes:
        try:
            times = process.cpu_times()
            total += times.user + times.system
        except psutil.Error:
            pass
    return total


def main(pid, path):
    server = psutil.Process(pid)
    previous, previous_t = None, time.time()
    with open(path, "a") as out:
        while server.is_running():
            found = groups(server)
            now, t = {name: cpu_seconds(procs) for name, procs in found.items()}, time.time()
            if previous is not None:
                # Processes that ended since the last sample can make a group briefly negative; clamp it.
                row = {name: round(max(0.0, (now[name] - previous[name])/(t - previous_t)), 3) for name in now}
                row.update(t=round(t), server_rss_mb=round(server.memory_info().rss/1e6), flights=len(found["firmware"]))
                out.write(json.dumps(row) + "\n")
                out.flush()
            previous, previous_t = now, t
            time.sleep(10)


if __name__ == "__main__":
    main(int(sys.argv[1]), sys.argv[2])
