"""Measure the Flight Deck's visitor scenarios inside a container of the hosted image.

A validation tool for the infrastructure team, separate from the server: it is never
imported by the Flight Deck. It starts flights the way the server does (SITLManager
with FlightSetup presets, the same runner command lines, firmware and port blocks) in
its own scratch directory, samples every flight's processes while they run, reads real
simulated time from each flight's truth.jsonl after release, and afterwards builds the
end-of-flight plots and reopens the recording with the server's own code.

Run it in a container started from the image to validate, with the limits to validate
(see docs/preview_validation.md and scripts/validate_hosted_image.sh):

    python scripts/preview_validation.py --output /tmp/preview-validation --run-id ID

Scenarios (60 simulated seconds of free flight each): PT1.5 default hover at 20 m;
forward trim 22 m/s with FBWA hold; hover to forward; forward to hover; two FBWA flights
at once; one FBWA and one hover-to-forward flight at once. ``two_fbwa_600`` (two FBWA
flights of 600 simulated seconds at once) is optional and only runs when named.

``--cache warm`` (the default) is the normal production path: it runs the kernel
warm-up first, as the server does at startup, and fails if the warm-up fails. ``--cache
cold`` is a deliberate stress test: every scenario's flights use their own new, empty
kernel cache directory under the output directory, so each scenario pays the full
compilation; the configured cache is never emptied or written.

Per flight it reports start-up wall time and CPU, the sustained post-release real-time
factor, the median, minimum and fifth-percentile real-time factor of the sampling
windows, every 10-second slice and flight phase, CPU per simulated second of the FDM and
the firmware, peak memory of each process, and the runner's result. Per scenario it
reports CPU throttling, container memory by phase (cgroup v2 or v1), OOM events, and
kernel cache files written during the flights. Two verdicts are kept apart:

* functional: every flight exited normally, passed and completed its duration, no
  timeouts, the warm-up (warm cache) and the end-of-flight analysis succeeded;
* performance (warm cache only; reported but not applied for cold-cache stress
  tests): the acceptance criteria (``--criteria``), each with the measured value, the
  threshold and a reason. A criterion that cannot be measured is "unverified" and
  makes the performance verdict "not_measured", never "passed".

Exit status: 0 functional and performance passed (or performance not applied), 1
functional failure, 2 performance failed, 3 performance not measured.
"""

import argparse
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import threading
import time

HERE = Path(__file__).resolve().parent
FDM = HERE.parent
sys.path.insert(0, str(FDM))
sys.path.insert(0, str(HERE))

REPORT_VERSION = 2
PRESETS = {
    "hover20": dict(),  # the Flight Deck default: PT1.5, hover at 20 m, interactive
    "fbwa22": dict(initial_point="trim22", maneuver="hold", speed_m_s=22, altitude_m=80),
    "hover_to_forward": dict(initial_point="hover80", maneuver="transition", altitude_m=80),
    "forward_to_hover": dict(initial_point="trim22", maneuver="back_transition", speed_m_s=22, altitude_m=80),
}
SCENARIOS = {
    "hover20": ["hover20"],
    "fbwa22": ["fbwa22"],
    "hover_to_forward": ["hover_to_forward"],
    "forward_to_hover": ["forward_to_hover"],
    "two_fbwa": ["fbwa22", "fbwa22"],
    "fbwa_and_transition": ["fbwa22", "hover_to_forward"],
}
# Run only when named: (flights, simulated seconds of free flight).
OPTIONAL_SCENARIOS = {"two_fbwa_600": (["fbwa22", "fbwa22"], 600.)}

DEFAULT_CRITERIA = {
    "min_sustained_real_time_factor": 0.98,   # per flight, post-release
    "min_slice_real_time_factor": 0.95,       # every complete slice
    "slice_width_s": 10.,
    "allow_timeouts": False,
    "allow_unexpected_exits": False,
    "allow_oom_events": False,
    "allow_compilation_after_release": False,
}
EXIT_CODES = {"functional_failed": 1, "performance_failed": 2, "performance_not_measured": 3}


def scenario_flights(name):
    return list(OPTIONAL_SCENARIOS[name][0] if name in OPTIONAL_SCENARIOS else SCENARIOS[name])


def scenario_duration(name, default):
    return OPTIONAL_SCENARIOS[name][1] if name in OPTIONAL_SCENARIOS else default


# --- container measurements ------------------------------------------------------------

def _cgroup_dir(controller, root):
    """This process's cgroup directory for ``controller`` ("" for v2), or the root
    (a container with its own cgroup namespace sees its cgroup at the root)."""
    try:
        for line in Path("/proc/self/cgroup").read_text().splitlines():
            _, controllers, path = line.split(":", 2)
            if controller in controllers.split(",") or (controller == "" and controllers == ""):
                candidate = root / path.lstrip("/")
                if candidate.is_dir():
                    return candidate
    except OSError:
        pass
    return root


def _read_int(path):
    try:
        text = path.read_text().strip()
    except OSError:
        return None
    if text == "max":
        return "max"
    try:
        return int(text)
    except ValueError:
        return None


def _key_values(path):
    try:
        return {key: int(value) for key, value in (line.split() for line in path.read_text().splitlines() if line.strip())}
    except (OSError, ValueError):
        return None


def cgroup_memory(root=Path("/sys/fs/cgroup")):
    """Container memory: current and peak usage, the limit and OOM counters.

    cgroup v2: memory.current, memory.peak (kernel 5.19 or later), memory.max and
    memory.events. cgroup v1: memory.usage_in_bytes, memory.max_usage_in_bytes,
    memory.limit_in_bytes, memory.failcnt and memory.oom_control (oom_kill, kernel 4.13
    or later). Usage includes the page cache (recordings being written); memory.stat
    gives the anonymous part (process memory) separately. A value that the kernel does
    not provide is None; without either interface the result says so instead of
    reporting numbers.
    """
    root = Path(root)
    v2 = _cgroup_dir("", root)
    if (v2 / "memory.current").is_file():
        events = _key_values(v2 / "memory.events")
        maximum = _read_int(v2 / "memory.max")
        peak = _read_int(v2 / "memory.peak")
        stat = _key_values(v2 / "memory.stat") or {}
        return {"available": True, "version": 2, "path": str(v2), "current_bytes": _read_int(v2 / "memory.current"),
                "anon_bytes": stat.get("anon"), "file_bytes": stat.get("file"),
                "peak_bytes": peak if isinstance(peak, int) else None,
                "max_bytes": None if maximum in ("max", None) else maximum, "events": events,
                "oom": None if events is None else events.get("oom"),
                "oom_kill": None if events is None else events.get("oom_kill")}
    v1 = _cgroup_dir("memory", root / "memory")
    if (v1 / "memory.usage_in_bytes").is_file():
        limit = _read_int(v1 / "memory.limit_in_bytes")
        control = _key_values(v1 / "memory.oom_control") or {}
        failcnt = _read_int(v1 / "memory.failcnt")
        stat = _key_values(v1 / "memory.stat") or {}
        return {"available": True, "version": 1, "path": str(v1), "current_bytes": _read_int(v1 / "memory.usage_in_bytes"),
                "anon_bytes": stat.get("total_rss", stat.get("rss")), "file_bytes": stat.get("total_cache", stat.get("cache")),
                "peak_bytes": _read_int(v1 / "memory.max_usage_in_bytes"),
                # v1 reports "unlimited" as a huge page-aligned number.
                "max_bytes": None if not isinstance(limit, int) or limit >= 1 << 62 else limit,
                "events": {"failcnt": failcnt, **control},
                "oom": None,  # v1 counts no OOM events, only kills
                "oom_kill": control.get("oom_kill")}
    return {"available": False, "reason": f"neither cgroup v2 memory.current nor the v1 memory controller under {root}"}


def _events_delta(before, after):
    if not (before.get("available") and after.get("available")):
        return None
    return {key: (None if before.get(key) is None or after.get(key) is None else after[key] - before[key])
            for key in ("oom", "oom_kill")}


def _mb(value):
    return None if value is None else round(value / 2**20, 1)


class MemoryMonitor:
    """Samples container memory in the background, labelled by the current phase.

    Sampling misses short spikes, so each phase also records the cgroup's cumulative
    peak at its start and end: a phase whose end peak is higher than its start peak
    raised the container's highest usage so far.
    """

    def __init__(self, interval, reader=cgroup_memory):
        self.interval, self.reader = interval, reader
        self.lock = threading.Lock()
        self.phases, self.current = {}, None
        self.unavailable = None
        self.started = time.monotonic()
        self.trace = []  # [seconds since start, container MiB, anonymous MiB, phase] per sample
        self.stopping = threading.Event()
        self.thread = None
        self.set_phase("startup", "startup")

    def start(self):
        self.thread = threading.Thread(target=self._run, daemon=True, name="memory-monitor")
        self.thread.start()
        return self

    def _sample(self):
        reading = self.reader()
        tool_rss = _status_kb(os.getpid(), "VmRSS:")
        with self.lock:
            phase = self.phases[self.current]
            phase["samples"] += 1
            if tool_rss is not None:
                phase["tool_rss_max_mb"] = max(phase["tool_rss_max_mb"] or 0., tool_rss/1024)
            if not reading.get("available"):
                self.unavailable = reading.get("reason")
                return reading
            for key in ("current_bytes", "anon_bytes"):
                if reading.get(key) is not None:
                    phase[f"max_{key}"] = max(phase[f"max_{key}"] or 0, reading[key])
            phase["last"] = reading
            self.trace.append([round(time.monotonic() - self.started, 2), _mb(reading.get("current_bytes")),
                               _mb(reading.get("anon_bytes")), self.current])
        return reading

    def _run(self):
        while not self.stopping.wait(self.interval):
            self._sample()

    def set_phase(self, name, category):
        if name == self.current:
            return
        reading = self.reader()
        with self.lock:
            if self.current is not None:
                self._close(self.current, reading)
            if name not in self.phases:
                self.phases[name] = {"category": category, "samples": 0, "max_current_bytes": None, "max_anon_bytes": None,
                                     "tool_rss_max_mb": None, "start": reading, "last": reading}
            else:
                self.phases[name]["last"] = reading
            self.current = name
        if not reading.get("available"):
            self.unavailable = reading.get("reason")

    def _close(self, name, reading):
        phase = self.phases[name]
        phase["end"] = reading
        if reading.get("available"):
            for key in ("current_bytes", "anon_bytes"):
                if reading.get(key) is not None:
                    phase[f"max_{key}"] = max(phase[f"max_{key}"] or 0, reading[key])

    def stop(self):
        self.stopping.set()
        if self.thread is not None:
            self.thread.join(timeout=5)
        with self.lock:
            self._close(self.current, self.reader())

    def summary(self):
        with self.lock:
            phases = {}
            for name, phase in self.phases.items():
                start, end = phase["start"], phase.get("end", phase["last"])
                entry = {"category": phase["category"], "samples": phase["samples"],
                         "max_current_mb": _mb(phase["max_current_bytes"]), "max_anon_mb": _mb(phase["max_anon_bytes"]),
                         "tool_rss_max_mb": phase["tool_rss_max_mb"]}
                if start.get("available") and end.get("available"):
                    entry.update(container_peak_mb_at_start=_mb(start.get("peak_bytes")),
                                 container_peak_mb_at_end=_mb(end.get("peak_bytes")),
                                 raised_container_peak=(None if start.get("peak_bytes") is None or end.get("peak_bytes") is None
                                                        else end["peak_bytes"] > start["peak_bytes"]),
                                 oom_events=_events_delta(start, end))
                phases[name] = entry
            by_category = {}
            for entry in phases.values():
                category = by_category.setdefault(entry["category"], {"max_current_mb": None, "max_anon_mb": None,
                                                                      "raised_container_peak": False, "tool_rss_max_mb": None})
                for key in ("max_current_mb", "max_anon_mb", "tool_rss_max_mb"):
                    if entry.get(key) is not None:
                        category[key] = max(category[key] or 0., entry[key])
                category["raised_container_peak"] = bool(category["raised_container_peak"] or entry.get("raised_container_peak"))
            last = next((p.get("end", p["last"]) for p in reversed(list(self.phases.values()))), {})
            first = next(iter(self.phases.values()))["start"]
            return {"available": self.unavailable is None and bool(last.get("available")),
                    "unavailable_reason": self.unavailable,
                    "cgroup_version": last.get("version"), "limit_mb": _mb(last.get("max_bytes")),
                    "container_peak_mb": _mb(last.get("peak_bytes")), "oom_events": _events_delta(first, last),
                    "by_category": by_category, "phases": phases, "trace": list(self.trace)}


def cgroup_cpu():
    """Cumulative CPU usage and throttling of this container (cgroup v2 or v1)."""
    v2 = _cgroup_dir("", Path("/sys/fs/cgroup")) / "cpu.stat"
    if v2.is_file() and "usage_usec" in v2.read_text():
        values = dict(line.split() for line in v2.read_text().splitlines())
        result = {"usage_s": int(values.get("usage_usec", 0))/1e6,
                  "nr_periods": int(values.get("nr_periods", 0)), "nr_throttled": int(values.get("nr_throttled", 0)),
                  "throttled_s": int(values.get("throttled_usec", 0))/1e6}
        limit = v2.parent / "cpu.max"
        if limit.is_file():
            quota, period = limit.read_text().split()
            result["cpu_limit"] = None if quota == "max" else int(quota)/int(period)
        return result
    v1 = Path("/sys/fs/cgroup/cpu,cpuacct/cpu.stat")
    if not v1.is_file():
        v1 = Path("/sys/fs/cgroup/cpu/cpu.stat")
    if v1.is_file():
        values = dict(line.split() for line in v1.read_text().splitlines())
        return {"nr_periods": int(values.get("nr_periods", 0)), "nr_throttled": int(values.get("nr_throttled", 0)),
                "throttled_s": int(values.get("throttled_time", 0))/1e9}
    return None


def _status_kb(pid, field):
    try:
        for line in Path(f"/proc/{pid}/status").read_text().splitlines():
            if line.startswith(field):
                return int(line.split()[1])
    except (OSError, ValueError):
        return None
    return None


def peak_memory_mb(pid):
    value = _status_kb(pid, "VmHWM:")
    return None if value is None else value/1024


def web_server_running():
    """Whether a Flight Deck server runs in this container (measurements then include it)."""
    for entry in Path("/proc").iterdir():
        if not entry.name.isdigit() or int(entry.name) == os.getpid():
            continue
        try:
            command = (entry / "cmdline").read_bytes().replace(b"\0", b" ")
        except OSError:
            continue
        if b"spearhead.gui" in command and b"preview_validation" not in command:
            return True
    return False


def cache_files(directory):
    """``{relative path: (size, mtime_ns)}`` of the kernel cache files under ``directory``."""
    if directory is None or not Path(directory).is_dir():
        return None
    result = {}
    for path in Path(directory).rglob("*"):
        if path.is_file():
            stat = path.stat()
            result[str(path.relative_to(directory))] = (stat.st_size, stat.st_mtime_ns)
    return result


def compilation_during(before, after, release_epoch_s):
    """Cache files written between two snapshots, split at the earliest release."""
    changed = sorted(name for name, value in after.items() if before.get(name) != value)
    late = [name for name in changed if release_epoch_s is not None and after[name][1]/1e9 >= release_epoch_s]
    return {"before_release": [name for name in changed if name not in late], "after_release": late}


# --- flight measurements ---------------------------------------------------------------

def slices(samples, width_s=10.):
    """Real-time factor in consecutive complete slices of ``width_s`` simulated seconds."""
    if len(samples) < 2:
        return []
    start = samples[0]["sim_s"]
    result, first = [], samples[0]
    for sample in samples[1:]:
        if sample["sim_s"] - first["sim_s"] >= width_s - 1e-9:
            result.append({"from_sim_s": round(first["sim_s"] - start, 1), "to_sim_s": round(sample["sim_s"] - start, 1),
                           "real_time_factor": (sample["sim_s"]-first["sim_s"])/(sample["wall_s"]-first["wall_s"])})
            first = sample
    return result


def _slowest(samples, count=3):
    """The slowest sampling windows after release with the windows around them: a slow
    window followed by a fast one is the truth record being written in bursts, not lag."""
    rates = [(b["sim_s"]-a["sim_s"])/(b["wall_s"]-a["wall_s"]) for a, b in zip(samples, samples[1:])
             if b["wall_s"] > a["wall_s"]]
    order = sorted(range(len(rates)), key=rates.__getitem__)[:count]
    return [{"sim_s_after_release": round(samples[i]["sim_s"] - samples[0]["sim_s"], 2),
             "real_time_factor": round(rates[i], 3),
             "previous": round(rates[i-1], 3) if i > 0 else None,
             "next": round(rates[i+1], 3) if i+1 < len(rates) else None} for i in order]


def _startup_cpu(samples):
    """FDM CPU seconds until the first physics frame (setup, including any kernel
    compilation) and the highest CPU rate of a sampling interval in that time."""
    before = []
    for sample in samples:
        before.append(sample)
        if sample["sim_s"] is not None:
            break
    rates = [(b["fdm_cpu_s"]-a["fdm_cpu_s"])/(b["wall_s"]-a["wall_s"]) for a, b in zip(before, before[1:])
             if a["fdm_cpu_s"] is not None and b["fdm_cpu_s"] is not None and b["wall_s"] > a["wall_s"]]
    return {"fdm_cpu_s_to_first_frame": before[-1]["fdm_cpu_s"] if before else None,
            "peak_fdm_cpu_rate_before_first_frame": max(rates) if rates else None}


def _flight_state(flight, duration):
    """setup, released or ending: the simulated duration reached (within the 2 s that
    completed_duration allows, as the first sample after release is up to one interval
    late) and the runner analysing its record and writing its report."""
    released = [s for s in flight["samples"] if s["sim_s"] is not None and not s["hold"]]
    if not released:
        return "setup"
    if released[-1]["sim_s"] - released[0]["sim_s"] >= duration - 2.:
        return "ending"
    return "released"


def end_of_flight_analysis(flight, log):
    """What the server does when a flight ends and when a visitor opens the recording:
    the final plots from the live snapshot, then the recording reopened from disk
    (``SITLManager.load_completed``) and plotted again."""
    from spearhead.gui.sitl_page import sitl_figures
    manager = flight["manager"]
    started = time.monotonic()
    try:
        deadline = time.monotonic() + 30
        while manager.snapshot(include_history=False).get("active") and time.monotonic() < deadline:
            time.sleep(.1)
        final = manager.snapshot()
        figures = sitl_figures(final, fast=True)
        manager.load_completed(Path(flight["directory"]).name)
        reopened = manager.snapshot()
        sitl_figures(reopened, fast=True)
        return {"ok": True, "seconds": round(time.monotonic() - started, 2), "figures": len(figures),
                "rows_seen": reopened.get("rows_seen")}
    except Exception as error:  # reported as a functional failure, not raised
        log(f"end-of-flight analysis of {flight['directory']} failed: {error!r}")
        return {"ok": False, "seconds": round(time.monotonic() - started, 2), "error": repr(error)}


def run_scenario(name, presets, *, root, binary, duration, interval, log, monitor, kernel_cache):
    import fdm_benchmark as bench
    from spearhead.gui.flight_setup import FlightSetup
    from spearhead.gui.session_pool import PORT_STRIDE
    from spearhead.gui.sitl_session import SITLManager
    category = "single_flight" if len(presets) == 1 else "simultaneous_flights"
    monitor.set_phase(f"{name}:setup", category)
    memory_before = cgroup_memory()
    cache_before = cache_files(kernel_cache)
    flights = []
    throttling_before = cgroup_cpu()
    for slot, preset in enumerate(presets):
        setup = FlightSetup(**{**PRESETS[preset], "duration_s": duration}).validate()
        manager = SITLManager(binary=binary, root=root / name / f"slot{slot}",
                              port=19602 + slot*PORT_STRIDE, mavlink_port=16360 + slot*PORT_STRIDE,
                              rc_in_port=17501 + slot*PORT_STRIDE)
        started, started_epoch = time.monotonic(), time.time()
        directory = manager.start_configured(setup)
        flights.append({"preset": preset, "manager": manager, "directory": directory, "started": started,
                        "started_epoch": started_epoch, "process": manager.process, "samples": [], "peak_mb": {}})
        log(f"{name}: started {preset} in {directory}")
    deadline = time.monotonic() + 10*duration + 600
    while any(f["process"].poll() is None for f in flights) and time.monotonic() < deadline:
        time.sleep(interval)
        now = time.monotonic()
        for flight in flights:
            process = flight["process"]
            if process.poll() is not None:
                flight.setdefault("exit_wall_s", now - flight["started"])
                continue
            pid = process.pid
            if "ending_wall_s" not in flight and _flight_state(flight, duration) == "ending":
                flight["ending_wall_s"] = now - flight["started"]  # simulated duration reached
            firmware = [child for child in bench._children(pid) if bench._proc_cpu_s(child) is not None]
            sim, hold = bench._last_sim_time(flight["directory"] / "truth.jsonl")
            main, other = bench._thread_cpu_s(pid)
            flight["samples"].append({"wall_s": now - flight["started"], "sim_s": sim, "hold": hold,
                                      "fdm_cpu_s": bench._proc_cpu_s(pid), "fdm_main_thread_cpu_s": main,
                                      "fdm_other_threads_cpu_s": other,
                                      "firmware_cpu_s": sum(bench._proc_cpu_s(c) or 0 for c in firmware)})
            for key, ids in (("fdm", [pid]), ("firmware", firmware)):
                for process_id in ids:
                    memory = peak_memory_mb(process_id)
                    if memory is not None:
                        flight["peak_mb"][key] = max(flight["peak_mb"].get(key, 0.), memory)
        states = {_flight_state(f, duration) for f in flights if f["process"].poll() is None}
        if states:
            state = "setup" if "setup" in states else "released" if "released" in states else "ending"
            monitor.set_phase(f"{name}:{state}", "end_of_flight" if state == "ending" else category)
    timed_out = any(f["process"].poll() is None for f in flights)
    for flight in flights:
        if flight["process"].poll() is not None:
            flight.setdefault("exit_wall_s", time.monotonic() - flight["started"])
    for flight in flights:
        if flight["process"].poll() is None:
            flight["manager"].stop()
    throttling_after = cgroup_cpu()
    monitor.set_phase(f"{name}:analysis", "end_of_flight")
    results = []
    for flight in flights:
        startup = _startup_cpu(flight["samples"])
        result = bench._closed_loop_result(flight, interval)
        free = [s for s in result.pop("samples") if s["sim_s"] is not None and not s["hold"]]
        advancing = bench._advancing(free)
        report = {}
        report_path = Path(flight["directory"]) / "report.json"
        if report_path.is_file():
            try:
                report = json.loads(report_path.read_text())
            except json.JSONDecodeError:
                report = {"error": "the runner's report.json is not valid JSON"}
        simulated_after_release = (advancing[-1]["sim_s"] - advancing[0]["sim_s"]) if len(advancing) >= 2 else 0.
        release = result["wall_s_to_release"]
        results.append({
            "preset": flight["preset"], "directory": str(flight["directory"]), "exit_code": result["exit_code"],
            "passed": result["passed"], "error": report.get("error"),
            "completed_duration": bool(report.get("simulated_s") and simulated_after_release >= duration - 2.),
            "simulated_after_release_s": round(simulated_after_release, 2),
            "release_epoch_s": None if release is None else flight["started_epoch"] + release,
            "startup_wall_s": {"to_first_frame": result["wall_s_to_first_frame"], "to_release": release},
            "startup_cpu": startup,
            "sustained_real_time_factor": result["free_flight_sustained_real_time_factor"],
            "window_real_time_factor": result["free_flight_real_time_factor"],
            "ten_second_slices": slices(advancing),
            "slowest_windows": _slowest(advancing),
            "phases": result["phases"],
            # From the simulated duration being reached to the runner's exit: its end-of-flight
            # analysis and report (resolution: the sampling interval).
            "post_flight_s": (round(flight["exit_wall_s"] - flight["ending_wall_s"], 2)
                              if "ending_wall_s" in flight and "exit_wall_s" in flight else None),
            "cpu_per_simulated_s": result["free_flight_integrated"],
            "peak_memory_mb": flight["peak_mb"],
            "analysis": None if timed_out else end_of_flight_analysis(flight, log),
        })
    memory_after = cgroup_memory()
    cache_after = cache_files(kernel_cache)
    releases = [f["release_epoch_s"] for f in results if f["release_epoch_s"] is not None]
    if cache_before is None or cache_after is None:
        compilation = {"measured": False, "cache_dir": None if kernel_cache is None else str(kernel_cache),
                       "reason": "kernels run interpreted" if kernel_cache is None else "the kernel cache directory is missing"}
    else:
        compilation = {"measured": True, "cache_dir": str(kernel_cache),
                       **compilation_during(cache_before, cache_after, min(releases) if releases else None)}
    throttled = None
    if throttling_before and throttling_after:
        throttled = {key: throttling_after[key] - throttling_before[key] for key in throttling_after
                     if key in throttling_before and key != "cpu_limit"}
        throttled["cpu_limit"] = throttling_after.get("cpu_limit")
    return {"scenario": name, "duration_s": duration, "expected_flights": list(presets), "flights": results,
            "timed_out": timed_out, "cgroup_cpu": throttled,
            "memory": {"available": bool(memory_before.get("available") and memory_after.get("available")),
                       "unavailable_reason": memory_after.get("reason"),
                       "oom_events": _events_delta(memory_before, memory_after),
                       "container_peak_mb_at_end": _mb(memory_after.get("peak_bytes"))},
            "compilation": compilation}


# --- warm-up -----------------------------------------------------------------------------

def check_warmup(completed_code, summary, *, required):
    """Problems with a warm-up run (empty when it succeeded)."""
    problems = []
    if completed_code != 0:
        problems.append(f"warm-up exited with status {completed_code}")
    if not isinstance(summary, dict) or summary.get("warmup") != "done":
        problems.append("no successful warm-up summary" + (f": {summary.get('error')}" if isinstance(summary, dict)
                                                           and summary.get("error") else ""))
        return problems
    if summary.get("ok") is not True:
        problems.append("warm-up summary is not ok")
    if summary.get("compiled_in_second_pass") != 0:
        problems.append(f"second warm-up pass compiled {summary.get('compiled_in_second_pass')} kernels (expected 0)")
    if required and summary.get("mode") != "compiled":
        problems.append(f"SPEARHEAD_JIT=required but the warm-up ran {summary.get('mode')}")
    return problems


def warm_up(cache_mode, log, *, required, timeout_s=900):
    if cache_mode == "cold":
        return {"mode": "cold", "warmup": None,
                "check": {"ok": None, "problems": [], "note": "no warm-up: cold-cache stress test"}}
    started = time.monotonic()
    command = [sys.executable, "-m", "spearhead.sitl.warmup"]
    try:
        completed = subprocess.run(command, cwd=FDM, capture_output=True, text=True, timeout=timeout_s)
        code, stdout, stderr = completed.returncode, completed.stdout, completed.stderr
    except subprocess.TimeoutExpired as error:
        code, stdout, stderr = None, error.stdout or "", f"warm-up timed out after {timeout_s} s\n{error.stderr or ''}"
        if isinstance(stdout, bytes):
            stdout = stdout.decode(errors="replace")
        if isinstance(stderr, bytes):
            stderr = stderr.decode(errors="replace")
    lines = []
    for line in stdout.splitlines():
        if line.startswith("{"):
            try:
                lines.append(json.loads(line))
            except json.JSONDecodeError:
                pass
    summary = next((line for line in reversed(lines) if line.get("warmup") in ("done", "failed")), None)
    problems = check_warmup(code, summary, required=required)
    result = {"mode": "warm", "exit_code": code, "process_wall_s": round(time.monotonic() - started, 2),
              "warmup": summary, "check": {"ok": not problems, "problems": problems}}
    if problems:
        result["diagnostics"] = {"stdout_tail": stdout[-4000:], "stderr_tail": stderr[-4000:]}
    log(f"warm-up: {'ok' if not problems else 'FAILED: ' + '; '.join(problems)} "
        f"{json.dumps(summary) if summary else ''}")
    return result


# --- verdicts ------------------------------------------------------------------------------

def _check(name, status, measured=None, threshold=None, reason=None):
    return {"name": name, "status": status, "measured": measured, "threshold": threshold, "reason": reason}


def flight_functional_problems(flight, duration):
    problems = []
    label = flight.get("preset")
    if flight.get("exit_code") != 0:
        problems.append(f"{label}: runner exited with status {flight.get('exit_code')}")
    if flight.get("passed") is not True:
        problems.append(f"{label}: runner did not pass")
    if flight.get("error"):
        problems.append(f"{label}: runner error {flight['error']}")
    if flight.get("completed_duration") is not True:
        problems.append(f"{label}: completed {flight.get('simulated_after_release_s')} of {duration} simulated seconds")
    analysis = flight.get("analysis")
    if not isinstance(analysis, dict) or analysis.get("ok") is not True:
        problems.append(f"{label}: end-of-flight analysis " +
                        ("not run" if not isinstance(analysis, dict) else f"failed: {analysis.get('error')}"))
    return problems


def scenario_performance_checks(scenario, criteria):
    """Every performance criterion of a scenario: measured value, threshold, status."""
    checks = []
    for index, flight in enumerate(scenario.get("flights") or []):
        label = f"{flight.get('preset')}#{index}"
        sustained = flight.get("sustained_real_time_factor")
        threshold = criteria["min_sustained_real_time_factor"]
        if not isinstance(sustained, (int, float)):
            checks.append(_check(f"{label} sustained real-time factor", "unverified", None, threshold,
                                 "no sustained real-time factor was measured"))
        else:
            checks.append(_check(f"{label} sustained real-time factor", "passed" if sustained >= threshold else "failed",
                                 round(sustained, 4), threshold,
                                 None if sustained >= threshold else f"{sustained:.4f} < {threshold}"))
        threshold = criteria["min_slice_real_time_factor"]
        rates = [s.get("real_time_factor") for s in flight.get("ten_second_slices") or []]
        if not rates or not all(isinstance(r, (int, float)) for r in rates):
            checks.append(_check(f"{label} slowest {criteria['slice_width_s']:g}-second slice", "unverified", None,
                                 threshold, "no complete slice was measured"))
        else:
            slow = [s for s in flight["ten_second_slices"] if s["real_time_factor"] < threshold]
            checks.append(_check(f"{label} slowest {criteria['slice_width_s']:g}-second slice",
                                 "failed" if slow else "passed", round(min(rates), 4), threshold,
                                 _slow_slices(slow)))
        if not criteria["allow_unexpected_exits"]:
            code = flight.get("exit_code")
            checks.append(_check(f"{label} process exit", "passed" if code == 0 else "failed", code, 0,
                                 None if code == 0 else f"exit status {code}"))
    if not criteria["allow_timeouts"]:
        timed_out = scenario.get("timed_out")
        checks.append(_check("no timeouts", "passed" if timed_out is False else "failed", timed_out, False,
                             None if timed_out is False else "a flight did not end before the deadline"))
    if not criteria["allow_oom_events"]:
        events = (scenario.get("memory") or {}).get("oom_events")
        kills = None if not events else events.get("oom_kill")
        if kills is None:
            checks.append(_check("no OOM events", "unverified", None, 0,
                                 (scenario.get("memory") or {}).get("unavailable_reason")
                                 or "the cgroup OOM counters are not available"))
        else:
            count = kills + (events.get("oom") or 0)
            checks.append(_check("no OOM events", "passed" if count == 0 else "failed", events, 0,
                                 None if count == 0 else f"{count} OOM events"))
    if not criteria["allow_compilation_after_release"]:
        compilation = scenario.get("compilation") or {}
        if not compilation.get("measured"):
            interpreted = compilation.get("reason") == "kernels run interpreted"
            checks.append(_check("no kernel compilation after release", "not_applicable" if interpreted else "unverified",
                                 None, 0, compilation.get("reason")))
        else:
            late = compilation.get("after_release") or []
            checks.append(_check("no kernel compilation after release", "failed" if late else "passed", len(late), 0,
                                 None if not late else "cache files written in released flight: " + ", ".join(late[:5])))
    return checks


def _slow_slices(slow, shown=4):
    if not slow:
        return None
    text = "; ".join(f"{s['from_sim_s']}-{s['to_sim_s']} s: {s['real_time_factor']:.4f}" for s in slow[:shown])
    return text + (f"; {len(slow) - shown} more" if len(slow) > shown else "")


def _status(checks):
    statuses = {check["status"] for check in checks}
    if "failed" in statuses:
        return "failed"
    if "unverified" in statuses or not checks:
        return "not_measured"
    return "passed"


def assess(report):
    """Functional and performance verdicts from the measurements of a report.

    Pure: the tool calls it before writing the report and the hosted-image checker
    calls it again on the report it reads, so a verdict cannot disagree with the data.
    """
    criteria = {**DEFAULT_CRITERIA, **(report.get("criteria") or {})}
    cache = report.get("cache") or {}
    stress = cache.get("mode") == "cold"
    functional = []
    if report.get("setup_error"):
        functional.append(f"setup: {report['setup_error']}")
    if not stress:
        check = cache.get("check") or {}
        if check.get("ok") is not True:
            functional += [f"warm-up: {problem}" for problem in check.get("problems") or ["no warm-up result"]]
    performance_checks = []
    scenarios = {}
    for scenario in report.get("scenarios") or []:
        problems = []
        duration = scenario.get("duration_s", report.get("duration_s"))
        flights = scenario.get("flights") or []
        if len(flights) != len(scenario.get("expected_flights") or []):
            problems.append(f"{len(flights)} flights, expected {len(scenario.get('expected_flights') or [])}")
        if scenario.get("timed_out") is not False:
            problems.append("timed out")
        for flight in flights:
            problems += flight_functional_problems(flight, duration)
        checks = scenario_performance_checks(scenario, criteria)
        if not stress:
            performance_checks += [{**c, "name": f"{scenario['scenario']}: {c['name']}"} for c in checks]
        scenarios[scenario.get("scenario")] = {
            "kind": "cold_start_stress" if stress else "production_path",
            "functional": {"status": "failed" if problems else "passed", "reasons": problems},
            "performance": {"status": "not_applied" if stress else _status(checks), "checks": checks,
                            **({"note": "cold-cache stress test: measurements are reported, criteria not applied"}
                               if stress else {})}}
        functional += [f"{scenario.get('scenario')}: {problem}" for problem in problems]
    if not scenarios:
        functional.append("no scenarios were run")
    performance = "not_applied" if stress else _status(performance_checks)
    if functional:
        code = EXIT_CODES["functional_failed"]
    elif performance == "failed":
        code = EXIT_CODES["performance_failed"]
    elif performance == "not_measured":
        code = EXIT_CODES["performance_not_measured"]
    else:
        code = 0
    return {"functional": "failed" if functional else "passed", "functional_reasons": functional,
            "performance": performance,
            "performance_reasons": [f"{c['name']}: {c['status']}" + (f" ({c['reason']})" if c.get("reason") else "")
                                    for c in performance_checks if c["status"] in ("failed", "unverified")],
            "criteria": criteria, "scenarios": scenarios, "exit_code": code}


# --- report ------------------------------------------------------------------------------

def environment():
    import platform
    info = {"python": platform.python_version(), "machine": platform.machine(), "cpus": os.cpu_count(),
            "cgroup_cpu_at_start": cgroup_cpu(), "cgroup_memory_at_start": cgroup_memory()}
    for module in ("numpy", "scipy", "numba", "llvmlite"):
        try:
            info[module] = __import__(module).__version__
        except ImportError:
            info[module] = None
    for key in ("MAX_FLIGHTS", "MAX_FLIGHT_MINUTES", "SPEARHEAD_JIT", "NUMBA_CACHE_DIR", "OPENBLAS_NUM_THREADS",
                "FLIGHT_DECK_VERSION"):
        info[key] = os.environ.get(key)
    try:
        meminfo = dict(line.split(":", 1) for line in Path("/proc/meminfo").read_text().splitlines())
        info["memory_total"] = meminfo["MemTotal"].strip()
    except (OSError, KeyError):
        pass
    return info


def _fmt(value, digits=3):
    return "-" if value is None else f"{value:.{digits}f}" if isinstance(value, float) else str(value)


def summary_table(report):
    """Markdown for people. Machines read report.json (scripts/check_hosted_validation.py)."""
    verdict = report.get("verdict") or {}
    lines = [f"Run `{report.get('run_id')}`, cache {report.get('cache', {}).get('mode')}, "
             f"context {report.get('context')}: functional **{verdict.get('functional')}**, "
             f"performance **{verdict.get('performance')}**.", ""]
    for reason in verdict.get("functional_reasons", []) + verdict.get("performance_reasons", []):
        lines.append(f"- {reason}")
    lines += ["", "| Scenario | Flight | Start-up to release s | Sustained RTF | Slowest 10-s slice | Median / min / P5 window RTF "
              "| FDM CPU per sim s | Peak MB (FDM / firmware) | Completed | Passed |",
              "|---|---|---|---|---|---|---|---|---|---|"]
    for scenario in report.get("scenarios", []):
        for flight in scenario["flights"]:
            windows = flight["window_real_time_factor"] or {}
            rates = [s["real_time_factor"] for s in flight["ten_second_slices"]]
            memory = flight["peak_memory_mb"]
            lines.append("| {} | {} | {} | {} | {} | {} | {} | {} / {} | {} | {} |".format(
                scenario["scenario"], flight["preset"], _fmt(flight["startup_wall_s"]["to_release"], 1),
                _fmt(flight["sustained_real_time_factor"]), _fmt(min(rates) if rates else None),
                " / ".join(_fmt(windows.get(k)) for k in ("median", "min", "p5")),
                _fmt(flight["cpu_per_simulated_s"].get("fdm_cpu_per_simulated_s")),
                round(memory.get("fdm", 0)), round(memory.get("firmware", 0)),
                flight["completed_duration"], flight["passed"]))
    memory = report.get("memory") or {}
    if memory.get("available"):
        lines += ["", f"Container memory (cgroup v{memory['cgroup_version']}, {report.get('context')}): "
                  f"peak {memory['container_peak_mb']} MB, limit {memory['limit_mb']} MB, OOM events {memory['oom_events']}.",
                  "", "| Phase category | Highest sampled MB (all / anonymous) | Raised the container peak |", "|---|---|---|"]
        for name, category in memory["by_category"].items():
            lines.append(f"| {name} | {category['max_current_mb']} / {category['max_anon_mb']} | "
                         f"{category['raised_container_peak']} |")
    else:
        lines += ["", f"Container memory: not available ({memory.get('unavailable_reason')})."]
    return "\n".join(lines) + "\n"


def write_json(path, value):
    temporary = path.with_name(path.name + ".partial")
    temporary.write_text(json.dumps(value, indent=2) + "\n")
    temporary.replace(path)


def load_criteria(path, overrides):
    criteria = dict(DEFAULT_CRITERIA)
    if path is not None:
        loaded = json.loads(Path(path).read_text())
        unknown = set(loaded) - set(DEFAULT_CRITERIA)
        if unknown:
            raise SystemExit(f"unknown criteria: {', '.join(sorted(unknown))}")
        criteria.update(loaded)
    criteria.update({key: value for key, value in overrides.items() if value is not None})
    return criteria


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--output", type=Path, required=True, help="new or empty directory for the runs and the report")
    parser.add_argument("--run-id", default=None, help="identifier written into report.json (the checker requires it)")
    parser.add_argument("--scenario", action="append", choices=sorted(SCENARIOS) + sorted(OPTIONAL_SCENARIOS),
                        help=f"only these (default: {', '.join(SCENARIOS)})")
    parser.add_argument("--cache", choices=("warm", "cold"), default="warm")
    parser.add_argument("--duration", type=float, default=60., help="free-flight seconds per flight (default 60)")
    parser.add_argument("--interval", type=float, default=0.5, help="sampling interval in wall seconds")
    parser.add_argument("--binary", type=Path, default=FDM / ".sitl" / "arduplane", help="ArduPlane SITL executable")
    parser.add_argument("--criteria", type=Path, help="JSON file overriding the performance criteria")
    parser.add_argument("--min-sustained-rtf", type=float, help="default %(default)s from DEFAULT_CRITERIA")
    parser.add_argument("--min-slice-rtf", type=float)
    parser.add_argument("--context", choices=("auto", "standalone", "with-web-server"), default="auto",
                        help="whether a Flight Deck server shares the container (default: detect)")
    parser.add_argument("--keep-runs", action="store_true", help="keep each flight's directory (truth.jsonl etc.)")
    args = parser.parse_args(argv)
    if not sys.platform.startswith("linux"):
        parser.error("reads /proc and the cgroup files: run it on Linux, inside the container")
    if args.output.exists() and any(args.output.iterdir()):
        parser.error(f"{args.output} is not empty: every run needs a new output directory")
    args.output.mkdir(parents=True, exist_ok=True)
    log_path = args.output / "validation.log"

    def log(message):
        line = f"{time.strftime('%H:%M:%S')} {message}"
        print(line, flush=True)
        with log_path.open("a") as stream:
            stream.write(line + "\n")

    monitor = MemoryMonitor(args.interval).start()
    context = args.context if args.context != "auto" else "with-web-server" if web_server_running() else "standalone"
    criteria = load_criteria(args.criteria, {"min_sustained_real_time_factor": args.min_sustained_rtf,
                                             "min_slice_real_time_factor": args.min_slice_rtf})
    report = {"tool": "preview_validation", "report_version": REPORT_VERSION, "run_id": args.run_id,
              "complete": False, "context": context, "started": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
              "environment": environment(), "duration_s": args.duration, "criteria": criteria, "scenarios": []}
    if args.cache == "cold":
        # The tool's own kernel probe goes to its own directory too, so a cold run never
        # writes into the configured cache.
        tool_cache = (args.output / "cold-cache" / "tool").resolve()
        tool_cache.mkdir(parents=True)
        os.environ["NUMBA_CACHE_DIR"] = str(tool_cache)
    try:
        from spearhead import _jit
        report["environment"]["kernels"] = _jit.status()
        required, kernel_cache = _jit.REQUESTED == "required", _jit.CACHE_DIR if _jit.ENABLED else None
    except Exception as error:  # SPEARHEAD_JIT=required and the kernels are unusable
        report["setup_error"] = f"kernel policy: {type(error).__name__}: {error}"
        required, kernel_cache = True, None
    write_json(args.output / "report.json", report)
    names = args.scenario or list(SCENARIOS)
    if "setup_error" not in report:
        monitor.set_phase("warmup", "warmup")
        report["cache"] = warm_up(args.cache, log, required=required)
        write_json(args.output / "report.json", report)
        for name in names:
            flight_cache = kernel_cache
            saved = os.environ.get("NUMBA_CACHE_DIR")
            if args.cache == "cold":
                # A new empty cache per scenario: the deliberate cold start. The configured
                # cache (and any cache another process uses) is left alone.
                isolated = (args.output / "cold-cache" / name).resolve()
                isolated.mkdir(parents=True)
                os.environ["NUMBA_CACHE_DIR"] = str(isolated)
                flight_cache = isolated if kernel_cache is not None else None
            try:
                result = run_scenario(name, scenario_flights(name), root=args.output / "runs", binary=args.binary,
                                      duration=scenario_duration(name, args.duration), interval=args.interval,
                                      log=log, monitor=monitor, kernel_cache=flight_cache)
            finally:
                if saved is None:
                    os.environ.pop("NUMBA_CACHE_DIR", None)
                else:
                    os.environ["NUMBA_CACHE_DIR"] = saved
            if args.cache == "cold":
                result["isolated_kernel_cache"] = str(flight_cache) if flight_cache else None
            report["scenarios"].append(result)
            log(f"{name}: " + ", ".join(f"{f['preset']} sustained {f['sustained_real_time_factor']}, "
                                        f"passed {f['passed']}, completed {f['completed_duration']}"
                                        for f in result["flights"]))
            write_json(args.output / "report.json", report)
            if not args.keep_runs:
                shutil.rmtree(args.output / "runs" / name, ignore_errors=True)
    else:
        report["cache"] = {"mode": args.cache, "warmup": None, "check": {"ok": False, "problems": [report["setup_error"]]}}
        log(report["setup_error"])
    monitor.set_phase("report", "report_generation")
    report["verdict"] = assess(report)
    (args.output / "summary.md").write_text(summary_table(report))
    monitor.stop()
    report["memory"] = monitor.summary()
    report["tool_process_peak_mb"] = peak_memory_mb(os.getpid())
    report["finished"] = time.strftime("%Y-%m-%dT%H:%M:%S%z")
    report["complete"] = True
    write_json(args.output / "report.json", report)
    (args.output / "summary.md").write_text(summary_table(report))
    print(summary_table(report))
    return report["verdict"]["exit_code"]


if __name__ == "__main__":
    raise SystemExit(main())
