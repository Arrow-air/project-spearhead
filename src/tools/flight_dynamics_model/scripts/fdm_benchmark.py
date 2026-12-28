"""Measure FDM frame cost, unpaced throughput and closed-loop real-time speed.

Three commands, all uninstrumented (no profiler) and without network access:

``frames``  Times every physics frame of one FDM source tree in this process (Linux,
            macOS, Windows). ``--mode`` selects what a frame includes:
              physics  A: ``Physics.advance`` only (RK4, sensor loads, battery)
              session  B: ``Session.process`` (adds PWM decoding, failures, sensor JSON
                       encoding and the truth record dictionary)
              record   C/D: B plus serializing and writing the truth record, as the
                       Flight Deck does (B and record together show the cost of recording)
            The inputs are either a recorded Flight Deck run (``--recording``; the
            recorded PWM, bootstrap air-start and release are replayed) or a built-in
            open-loop scenario (``--scenario``, below).
``compare`` Runs ``frames`` alternately for several source trees (``--source A --source B``)
            in fresh processes, so that slow drift of a shared or virtual CPU affects
            every tree alike, and reports each tree and the speed ratios.
``closed-loop``  E/F: runs real Flight Deck flights headless (official ArduPlane SITL in
            lockstep with the FDM, wall-clock paced with --speedup 1), one or several at
            once, and samples the real-time factor and the CPU time of the FDM and the
            firmware process of each flight (Linux only: reads /proc).

Built-in scenarios (``frames``; open loop, no firmware). Each starts from the same trim
the Flight Deck uses and is released at the first frame; doublets add PWM pulses. Without
a controller the aircraft slowly departs from trim, so keep them short (the default 2000
frames = 10 s); a run that diverges stops there and says so. Transitions need the
firmware's controller, so measure them with ``--recording`` or ``closed-loop``.

    hover_trim, hover_pitch_doublet, hover_roll_doublet, hover_wind_gust,
    hover_motor_failure, forward_trim, forward_pitch_doublet, forward_roll_doublet,
    forward_wind_gust, ground_start

Examples (from src/tools/flight_dynamics_model):

    python scripts/fdm_benchmark.py frames --scenario hover_trim --mode record --repeat 5
    python scripts/fdm_benchmark.py frames --recording .sitl/flight-deck/<run> --start 12000 --frames 4000
    python scripts/fdm_benchmark.py compare --source ../baseline/src/tools/flight_dynamics_model \\
        --source . --scenario forward_trim --repeat 5
    python scripts/fdm_benchmark.py closed-loop --scenario quad_hover --flights 2 --duration 120

Statistics: mean, median, P95, P99 and maximum frame time; the share of frames over
the frame budget (1/physics rate, 5 ms at 200 Hz); CPU and wall time per simulated
second; unpaced throughput (simulated seconds per wall second: the real-time factor the
FDM alone could sustain); peak memory. Results are printed as JSON with the host,
Python and library versions and the source commit.
"""

import argparse
import gc
import json
import math
import os
from pathlib import Path
import platform
import statistics
import struct
import subprocess
import sys
import tempfile
import time

SCENARIOS = ("hover_trim", "hover_pitch_doublet", "hover_roll_doublet", "hover_wind_gust", "hover_motor_failure",
             "forward_trim", "forward_pitch_doublet", "forward_roll_doublet", "forward_wind_gust", "ground_start")
CHILD = "SPEARHEAD_BENCHMARK_CHILD"
# The FDM directory whose spearhead package is measured: --source, or this script's tree.
SOURCE = Path(__file__).resolve().parents[1]


# ---------------------------------------------------------------------------- environment

def environment(source):
    info = {"python": platform.python_version(), "implementation": platform.python_implementation(),
            "platform": platform.platform(), "machine": platform.machine(), "processor": _cpu_model(),
            "logical_cpus": os.cpu_count()}
    if hasattr(os, "sched_getaffinity"):
        info["usable_cpus"] = len(os.sched_getaffinity(0))
    for name in ("numpy", "scipy"):
        try:
            info[name] = __import__(name).__version__
        except ImportError:
            info[name] = None
    info["source"] = str(source)
    info["source_commit"] = _commit(source)
    return info


def _cpu_model():
    try:
        for line in Path("/proc/cpuinfo").read_text().splitlines():
            if line.startswith("model name"):
                return line.split(":", 1)[1].strip()
    except OSError:
        pass
    if sys.platform == "darwin":
        try:
            return subprocess.check_output(["sysctl", "-n", "machdep.cpu.brand_string"], text=True).strip()
        except (OSError, subprocess.CalledProcessError):
            pass
    return platform.processor() or "unknown"


def _commit(source):
    built = os.environ.get("FLIGHT_DECK_VERSION", "")
    if built and built != "unknown":
        return built
    try:
        commit = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=source, text=True,
                                         stderr=subprocess.DEVNULL).strip()
        dirty = subprocess.call(["git", "diff", "--quiet", "HEAD", "--", "."], cwd=source,
                                stderr=subprocess.DEVNULL) != 0
        return commit + ("+uncommitted changes" if dirty else "")
    except (OSError, subprocess.CalledProcessError):
        return "unknown"


# ---------------------------------------------------------------------------- inputs

def servo_packet(count, pwm, rate=200):
    pwm = list(pwm) + [0]*(16-len(pwm))
    return struct.pack("<HHI16H", 18458, rate, count & 0xffffffff, *pwm)


def _motor_pwm(channel, throttle):
    return round(channel.minimum + throttle*(channel.maximum-channel.minimum))


def _setup_config(scenario):
    from spearhead.gui.flight_setup import FlightSetup
    hover = FlightSetup(initial_point="hover20", maneuver="hold", duration_s=60, altitude_m=20, speed_m_s=0)
    forward = FlightSetup(initial_point="trim22", maneuver="hold", duration_s=60, altitude_m=80, speed_m_s=22)
    ground = FlightSetup(initial_point="ground", maneuver="takeoff_hover_land", duration_s=30, altitude_m=10, speed_m_s=0)
    if scenario.startswith("hover"):
        config = hover.config()
    elif scenario.startswith("forward"):
        config = forward.config()
    else:
        config = ground.config()
    if scenario.endswith("wind_gust"):
        steady, gust = (3., 2.) if scenario.startswith("hover") else (8., 5.)
        config["wind"] = {"speed_m_s": steady, "from_deg": 90.,
                          "gusts": [{"start_s": 2., "duration_s": 3., "speed_m_s": gust, "from_deg": 90.}]}
    if scenario == "hover_motor_failure":
        config["failure"] = {"kind": "lift_fr_out", "start_s": 2.}
    return config


def scenario_inputs(scenario, frames, rate=200):
    """(session factory, [(packet, release_before)]) for a built-in scenario."""
    import yaml
    from spearhead.sitl.backend import Session, load_setup
    from spearhead.sitl.flight import surface_pwm
    config = _setup_config(scenario)
    with tempfile.TemporaryDirectory(prefix="spearhead-benchmark-") as temporary:
        path = Path(temporary) / "setup.yaml"
        path.write_text(yaml.safe_dump(config))
        physics, mapping, manifest = load_setup(path)
        setup_text = path.read_text()

    def session():
        with tempfile.TemporaryDirectory(prefix="spearhead-benchmark-") as temporary:
            path = Path(temporary) / "setup.yaml"
            path.write_text(setup_text)
            return Session(*load_setup(path)[:2])

    trim = manifest["trim_control"]
    pwm = [0]*16
    for name, field in (("aileron", "da"), ("elevator", "de"), ("rudder", "dr")):
        channel = getattr(mapping, name)
        pwm[channel.number-1] = surface_pwm(channel, trim[field])
    pwm[mapping.pusher.number-1] = _motor_pwm(mapping.pusher, trim["throttle"])
    lift = trim.get("lift_motor_throttles") or ((trim["lift_throttle"],)*len(mapping.lift) if mapping.lift else ())
    for channel, throttle in zip(mapping.lift, lift):
        pwm[channel.number-1] = _motor_pwm(channel, throttle)
    if scenario == "ground_start":
        # Climb away from the ground on a little more than the hover command.
        for channel, throttle in zip(mapping.lift, lift):
            pwm[channel.number-1] = _motor_pwm(channel, min(1., throttle*1.02))
    items = []
    for frame in range(frames):
        t = frame/rate
        command = list(pwm)
        pulse = 0 if t < 1 else 1 if t < 1.5 else -1 if t < 2 else 0
        if pulse and scenario in ("hover_pitch_doublet", "hover_roll_doublet"):
            # Front (FR, FL) against rear (RR, RL), or right (FR, RR) against left (RL, FL).
            sign = (1, -1, -1, 1) if scenario == "hover_pitch_doublet" else (1, 1, -1, -1)
            for channel, s in zip(mapping.lift, sign):
                command[channel.number-1] += 4*pulse*s
        if pulse and scenario in ("forward_pitch_doublet", "forward_roll_doublet"):
            channel = mapping.elevator if scenario == "forward_pitch_doublet" else mapping.aileron
            command[channel.number-1] += 40*pulse
        items.append((servo_packet(frame, command, rate), frame == 0 and scenario != "ground_start"))
    return session, items, config


def recording_inputs(directory, start, frames):
    import yaml
    from spearhead.sitl.backend import Session, load_setup
    directory = Path(directory)
    manifest = json.loads((directory / "manifest.json").read_text())
    with (directory / "truth.jsonl").open() as stream:
        rows = [json.loads(line) for line in stream]
    end = len(rows) if frames is None else min(len(rows), start+frames)
    setup_text = yaml.safe_dump(manifest["config"])

    def session():
        with tempfile.TemporaryDirectory(prefix="spearhead-benchmark-") as temporary:
            path = Path(temporary) / "setup.yaml"
            path.write_text(setup_text)
            return Session(*load_setup(path)[:2])

    items = []
    for row in rows[:end]:
        packet = (struct.pack("<HHI16H", 18458, row["advertised_rate_hz"], row["frame"], *row["pwm"])
                  if len(row["pwm"]) == 16 else
                  struct.pack("<HHI32H", 29569, row["advertised_rate_hz"], row["frame"], *row["pwm"]))
        air_start = manifest.get("bootstrap_air_start_state") if row.get("bootstrap_air_start") else None
        items.append((packet, bool(row.get("release_applied")), air_start))
    return session, items, start, manifest["config"]


# ---------------------------------------------------------------------------- frames

def run_frames(session_factory, items, *, timed_from, mode, warmup):
    """Time each frame from ``timed_from + warmup`` on; returns times (s) and totals."""
    from spearhead._paths import frozen_data_files
    from spearhead.sitl.protocol import ServoFrame
    session = session_factory()
    physics = session.physics
    dt = 1/getattr(physics, "rate_hz", 200)
    peer = ("127.0.0.1", 9002)
    times = []
    stopped = None
    gc_before = [stat["collections"] for stat in gc.get_stats()]
    with frozen_data_files(), tempfile.TemporaryDirectory(prefix="spearhead-benchmark-") as temporary, \
            (Path(temporary) / "truth.jsonl").open("x") as log:
        wall_start = cpu_start = None
        first_timed = timed_from + warmup
        for index, item in enumerate(items):
            packet, release, *rest = item
            air_start = rest[0] if rest else None
            if index == first_timed:
                wall_start, cpu_start = time.perf_counter(), time.process_time()
            start = time.perf_counter()
            try:
                if air_start is not None:
                    session.air_start(air_start)
                if release:
                    session.release()
                if mode == "physics":
                    # What Session.process does around the physics, minus decoding and records.
                    control = session.mapping.control(ServoFrame.decode(packet).pwm)
                    if physics.hold and session.release_requested.is_set():
                        physics.hold = False
                    failure = getattr(physics, "failure", None)
                    if failure is not None:
                        control = failure.apply(control, physics)
                    physics.advance(dt, control)
                else:
                    session.process(packet, peer)
                    if mode == "record":
                        log.write(json.dumps(session.last_record, allow_nan=False) + "\n")
            except ValueError as error:
                stopped = {"frame": index, "error": str(error)}
                break
            if index >= first_timed:
                times.append(time.perf_counter()-start)
        wall = None if wall_start is None else time.perf_counter()-wall_start
        cpu = None if cpu_start is None else time.process_time()-cpu_start
    gc_after = [stat["collections"] for stat in gc.get_stats()]
    return {"times": times, "wall_s": wall, "cpu_s": cpu, "dt": dt, "stopped": stopped,
            "gc_collections": [b-a for a, b in zip(gc_before, gc_after)]}


def summarize(times, dt, wall=None, cpu=None):
    if not times:
        return {"frames": 0}
    ordered = sorted(times)
    simulated = len(times)*dt
    wall = sum(times) if wall is None else wall

    def pct(q):
        return ordered[min(len(ordered)-1, math.ceil(q*len(ordered))-1)]*1e3

    result = {"frames": len(times), "simulated_s": simulated,
              "mean_ms": statistics.fmean(times)*1e3, "median_ms": statistics.median(times)*1e3,
              "p95_ms": pct(.95), "p99_ms": pct(.99), "max_ms": ordered[-1]*1e3,
              "over_budget_percent": 100*sum(t > dt for t in times)/len(times), "budget_ms": dt*1e3,
              "wall_s_per_simulated_s": wall/simulated, "unpaced_real_time_factor": simulated/wall}
    if cpu is not None:
        result["cpu_s_per_simulated_s"] = cpu/simulated
    return result


def _peak_memory_mb():
    try:
        import resource
        peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        return peak/1024/1024 if sys.platform == "darwin" else peak/1024
    except ImportError:
        return None


def frames_command(args):
    if args.recording:
        factory, items, timed_from, config = recording_inputs(args.recording, args.start, args.warmup + args.frames)
        label = {"recording": str(args.recording), "start": args.start, "frames": args.frames}
    else:
        factory, items, config = scenario_inputs(args.scenario, args.frames + args.warmup)
        timed_from = 0
        label = {"scenario": args.scenario, "frames": args.frames}
    runs = []
    for _ in range(args.repeat):
        gc.collect()
        result = run_frames(factory, items, timed_from=timed_from, mode=args.mode, warmup=args.warmup)
        runs.append(result)
    pooled = [t for run in runs for t in run["times"]]
    dt = runs[0]["dt"]
    report = {"command": "frames", "mode": args.mode, "inputs": label, "warmup_frames": args.warmup,
              "repeats": args.repeat, "environment": environment(SOURCE),
              "pooled": summarize(pooled, dt, sum(r["wall_s"] or 0 for r in runs), sum(r["cpu_s"] or 0 for r in runs)),
              "runs": [{**summarize(r["times"], dt, r["wall_s"], r["cpu_s"]), "stopped": r["stopped"],
                        "gc_collections": r["gc_collections"]} for r in runs],
              "peak_memory_mb": _peak_memory_mb()}
    if args.keep_times:
        report["frame_times_ms"] = [[t*1e3 for t in r["times"]] for r in runs]
    return report


# ---------------------------------------------------------------------------- compare

def compare_command(args):
    sources = [Path(s).resolve() for s in args.source]
    child_args = ["frames", "--repeat", "1", "--mode", args.mode, "--frames", str(args.frames),
                  "--warmup", str(args.warmup), "--start", str(args.start)]
    child_args += ["--scenario", args.scenario] if args.scenario else ["--recording", str(args.recording.resolve())]
    results = {str(s): [] for s in sources}
    for repeat in range(args.repeat):
        order = sources if repeat % 2 == 0 else list(reversed(sources))
        for source in order:
            command = [sys.executable, "-I", str(Path(__file__).resolve()), *child_args]
            env = {**os.environ, CHILD: str(source), "PYTHONDONTWRITEBYTECODE": "1", "OPENBLAS_NUM_THREADS": "1"}
            output = subprocess.run(command, cwd=source, env=env, check=True, capture_output=True, text=True).stdout
            results[str(source)].append(json.loads(output))
    summary = {}
    for source, reports in results.items():
        runs = [r["runs"][0] for r in reports]
        summary[source] = {"commit": reports[0]["environment"]["source_commit"],
                           "median_of_run_means_ms": statistics.median(r["mean_ms"] for r in runs),
                           "median_of_run_medians_ms": statistics.median(r["median_ms"] for r in runs),
                           "median_p95_ms": statistics.median(r["p95_ms"] for r in runs),
                           "median_p99_ms": statistics.median(r["p99_ms"] for r in runs),
                           "max_ms": max(r["max_ms"] for r in runs),
                           "median_over_budget_percent": statistics.median(r["over_budget_percent"] for r in runs),
                           "median_unpaced_real_time_factor": statistics.median(r["unpaced_real_time_factor"] for r in runs),
                           "median_cpu_s_per_simulated_s": statistics.median(r["cpu_s_per_simulated_s"] for r in runs),
                           "stopped": runs[0]["stopped"], "runs": runs}
    first = str(sources[0])
    for source in summary:
        summary[source]["throughput_vs_first"] = (summary[source]["median_unpaced_real_time_factor"]
                                                  / summary[first]["median_unpaced_real_time_factor"])
        summary[source]["mean_frame_time_vs_first"] = (summary[source]["median_of_run_means_ms"]
                                                       / summary[first]["median_of_run_means_ms"])
    return {"command": "compare", "inputs": results[first][0]["inputs"], "mode": results[first][0]["mode"],
            "repeats_per_source": args.repeat, "order": "alternating", "environment": results[first][0]["environment"],
            "sources": summary}


# ---------------------------------------------------------------------------- closed loop

CLOSED_LOOP = {
    # Flight Deck scenario -> FlightSetup fields
    "quad_hover": dict(initial_point="hover20", maneuver="hold"),
    "quad_pitch_doublet": dict(initial_point="hover20", maneuver="pitch_doublet"),
    "quad_transition": dict(initial_point="hover80", maneuver="transition", altitude_m=80),
    "fbwa": dict(initial_point="trim22", maneuver="hold", altitude_m=80, speed_m_s=22),
    "pitch_doublet": dict(initial_point="trim22", maneuver="pitch_doublet", altitude_m=80, speed_m_s=22),
    "back_transition": dict(initial_point="trim22", maneuver="back_transition", altitude_m=80, speed_m_s=22),
    "quad_ground": dict(initial_point="ground", maneuver="takeoff_hover_land", altitude_m=10),
}


def _proc_cpu_s(pid):
    try:
        fields = Path(f"/proc/{pid}/stat").read_text().rsplit(")", 1)[1].split()
        return (int(fields[11]) + int(fields[12]))/os.sysconf("SC_CLK_TCK")
    except (OSError, IndexError, ValueError):
        return None


def _thread_cpu_s(pid):
    """CPU seconds of the process's main thread and of all its other threads.

    In the Flight Deck runners the main thread handles MAVLink and the run's logic;
    the lockstep physics loop runs in another thread of the same process.
    """
    main = other = 0.
    try:
        for task in Path(f"/proc/{pid}/task").iterdir():
            cpu = _proc_cpu_s(f"{pid}/task/{task.name}")
            if cpu is None:
                continue
            if task.name == str(pid):
                main += cpu
            else:
                other += cpu
    except OSError:
        return None, None
    return main, other


def _children(pid):
    found = []
    for entry in Path("/proc").iterdir():
        if entry.name.isdigit():
            try:
                fields = (entry / "stat").read_text().rsplit(")", 1)[1].split()
                if int(fields[1]) == pid:
                    found.append(int(entry.name))
            except (OSError, IndexError, ValueError):
                continue
    return found


def _last_sim_time(path):
    try:
        with open(path, "rb") as stream:
            stream.seek(0, os.SEEK_END)
            size = stream.tell()
            stream.seek(max(0, size-65536))
            lines = stream.read().splitlines()
        for line in reversed(lines):
            try:
                row = json.loads(line)
                return row["time_s"], row.get("hold", True)
            except (ValueError, KeyError):
                continue
    except OSError:
        pass
    return None, None


def closed_loop_command(args):
    if not sys.platform.startswith("linux"):
        raise SystemExit("closed-loop reads /proc and needs Linux")
    import yaml
    from spearhead.gui.flight_setup import FlightSetup
    from spearhead.sitl.backend import CONFIG_ROOT
    from spearhead.sitl import FIRMWARE_BINARY
    binary = Path(args.binary or CONFIG_ROOT.parent / ".sitl" / FIRMWARE_BINARY).resolve()
    root = Path(args.output or tempfile.mkdtemp(prefix="spearhead-closed-loop-")).resolve()
    root.mkdir(parents=True, exist_ok=True)
    flights = []
    for index in range(args.flights):
        setup = FlightSetup(**{"duration_s": args.duration, **CLOSED_LOOP[args.scenario]})
        directory = root / f"flight{index}"
        config_path = root / f"flight{index}.setup.yaml"
        config_path.write_text(yaml.safe_dump(setup.config(), sort_keys=False))
        scenario = setup.scenario
        port, mavlink, rc_in = 19800+10*index, 16800+10*index, 17800+10*index
        module = ("spearhead.sitl.quad" if scenario.startswith("quad_") and scenario != "quad_ground" else
                  "spearhead.sitl.ground_flight" if scenario == "quad_ground" else "spearhead.sitl.flight")
        command = [sys.executable, "-m", module]
        if module == "spearhead.sitl.flight":
            command.append(scenario)
        command += ["--binary", str(binary), "--output", str(directory), "--port", str(port),
                    "--mavlink-port", str(mavlink), "--rc-in-port", str(rc_in),
                    "--config", str(config_path), "--duration", str(args.duration)]
        if module == "spearhead.sitl.flight":
            command += ["--instance", str(index)]
        if scenario.endswith("_doublet") and module == "spearhead.sitl.quad":
            command += ["--doublet", scenario.removeprefix("quad_")]
        if scenario == "quad_transition":
            command += ["--transition", "--transition-parameters", setup.transition_parameters]
        if setup.is_forward:
            command += ["--forward-parameters", setup.transition_parameters]
        env = {**os.environ, "PYTHONDONTWRITEBYTECODE": "1", "OPENBLAS_NUM_THREADS": "1",
               "PYTHONPATH": str(CONFIG_ROOT.parent)+os.pathsep+os.environ.get("PYTHONPATH", "")}
        log = (root / f"flight{index}.console.log").open("wb")
        process = subprocess.Popen(command, cwd=CONFIG_ROOT.parent, env=env, stdout=log, stderr=subprocess.STDOUT)
        flights.append({"process": process, "log": log, "directory": directory, "command": command,
                        "samples": [], "started": time.monotonic()})
    try:
        while any(f["process"].poll() is None for f in flights):
            time.sleep(args.interval)
            now = time.monotonic()
            for flight in flights:
                if flight["process"].poll() is not None:
                    continue
                pid = flight["process"].pid
                firmware = [child for child in _children(pid) if _proc_cpu_s(child) is not None]
                sim, hold = _last_sim_time(flight["directory"] / "truth.jsonl")
                main, other = _thread_cpu_s(pid)
                flight["samples"].append({"wall_s": now-flight["started"], "sim_s": sim, "hold": hold,
                                          "fdm_cpu_s": _proc_cpu_s(pid), "fdm_main_thread_cpu_s": main,
                                          "fdm_other_threads_cpu_s": other,
                                          "firmware_cpu_s": sum(_proc_cpu_s(c) or 0 for c in firmware)})
    finally:
        for flight in flights:
            if flight["process"].poll() is None:
                flight["process"].terminate()
            flight["log"].close()
    return {"command": "closed-loop", "scenario": args.scenario, "flights": args.flights,
            "duration_s": args.duration, "binary": str(binary), "output": str(root),
            "environment": environment(CONFIG_ROOT.parent),
            "results": [_closed_loop_result(flight, args.interval) for flight in flights]}


def _closed_loop_result(flight, interval):
    samples = [s for s in flight["samples"] if s["sim_s"] is not None]
    report_path = flight["directory"] / "report.json"
    report = json.loads(report_path.read_text()) if report_path.is_file() else {}
    windows = []
    for before, after in zip(samples, samples[1:]):
        wall = after["wall_s"]-before["wall_s"]
        if wall > 0 and after["sim_s"] > before["sim_s"]:
            entry = {"wall_s": after["wall_s"], "real_time_factor": (after["sim_s"]-before["sim_s"])/wall,
                     "free_flight": not after["hold"]}
            if before["fdm_cpu_s"] is not None and after["fdm_cpu_s"] is not None:
                entry["fdm_cpu_per_wall_s"] = (after["fdm_cpu_s"]-before["fdm_cpu_s"])/wall
                entry["firmware_cpu_per_wall_s"] = (after["firmware_cpu_s"]-before["firmware_cpu_s"])/wall
            if before.get("fdm_main_thread_cpu_s") is not None and after.get("fdm_main_thread_cpu_s") is not None:
                entry["fdm_main_thread_cpu_per_wall_s"] = (after["fdm_main_thread_cpu_s"]-before["fdm_main_thread_cpu_s"])/wall
                entry["fdm_other_threads_cpu_per_wall_s"] = (after["fdm_other_threads_cpu_s"]
                                                             - before["fdm_other_threads_cpu_s"])/wall
            windows.append(entry)
    free = [w for w in windows if w["free_flight"]]

    def stats(values):
        values = sorted(values)
        if not values:
            return None
        return {"median": statistics.median(values), "p5": values[int(.05*(len(values)-1))],
                "min": values[0], "max": values[-1], "windows": len(values)}

    free_samples = [s for s in samples if not s["hold"]]
    sustained = sustained_to_final = None
    integrated = {}
    if len(free_samples) >= 2:
        # Sustained RTF: from the first free-flight sample to the last one after which the
        # simulated time still advanced. The run ends when the simulated duration is reached;
        # a sample taken after that (up to one interval later) only sees the runner writing
        # its report and would understate the rate by up to interval/duration.
        first = free_samples[0]
        advancing = [a for a, b in zip(free_samples, free_samples[1:]) if b["sim_s"] > a["sim_s"]]
        last = advancing[-1] if advancing else free_samples[-1]
        if last["wall_s"] > first["wall_s"]:
            sustained = (last["sim_s"]-first["sim_s"])/(last["wall_s"]-first["wall_s"])
        final = max(s["sim_s"] for s in free_samples)
        at_final = next(s for s in free_samples if s["sim_s"] == final)
        if at_final["wall_s"] > first["wall_s"]:
            sustained_to_final = (at_final["sim_s"]-first["sim_s"])/(at_final["wall_s"]-first["wall_s"])
        # Primary CPU cost: CPU seconds integrated over the same span, per simulated second.
        simulated = last["sim_s"]-first["sim_s"]
        for key in ("fdm_cpu_s", "fdm_other_threads_cpu_s", "fdm_main_thread_cpu_s", "firmware_cpu_s"):
            if simulated > 0 and first.get(key) is not None and last.get(key) is not None:
                integrated[key.replace("_cpu_s", "_cpu_per_simulated_s")] = (last[key]-first[key])/simulated
        integrated["span"] = {"first_sim_s": first["sim_s"], "last_sim_s": last["sim_s"],
                              "first_wall_s": first["wall_s"], "last_wall_s": last["wall_s"]}
    started = next((s["wall_s"] for s in samples), None)
    released = next((s["wall_s"] for s in free_samples), None)
    return {"exit_code": flight["process"].returncode, "directory": str(flight["directory"]),
            "passed": report.get("passed"), "wall_s": report.get("wall_s"), "simulated_s": report.get("simulated_s"),
            "overall_real_time_factor": (report["simulated_s"]/report["wall_s"]
                                         if report.get("wall_s") and report.get("simulated_s") else None),
            "free_flight_sustained_real_time_factor": sustained,
            "free_flight_sustained_real_time_factor_to_final_sample": sustained_to_final,
            "free_flight_integrated": integrated,
            "wall_s_to_first_frame": started, "wall_s_to_release": released,
            "phases": _phases(flight["directory"] / "truth.jsonl", _advancing(free_samples)),
            "free_flight_real_time_factor": stats([w["real_time_factor"] for w in free]),
            "free_flight_fdm_cpu_per_wall_s": stats([w["fdm_cpu_per_wall_s"] for w in free if "fdm_cpu_per_wall_s" in w]),
            "free_flight_firmware_cpu_per_wall_s": stats([w["firmware_cpu_per_wall_s"] for w in free
                                                          if "firmware_cpu_per_wall_s" in w]),
            "free_flight_fdm_main_thread_cpu_per_wall_s": stats([w["fdm_main_thread_cpu_per_wall_s"] for w in free
                                                                 if "fdm_main_thread_cpu_per_wall_s" in w]),
            "free_flight_fdm_physics_thread_cpu_per_wall_s": stats([w["fdm_other_threads_cpu_per_wall_s"] for w in free
                                                                    if "fdm_other_threads_cpu_per_wall_s" in w]),
            "sample_interval_s": interval, "samples": flight["samples"]}


def _advancing(samples):
    """Samples after which the simulated time still advanced (drops the end-of-run plateau)."""
    return [a for a, b in zip(samples, samples[1:]) if b["sim_s"] > a["sim_s"]]


def _phases(truth, samples, minimum_s=1.0):
    """Flight phases from the truth record, with the real-time factor and FDM CPU per
    simulated second within each: hover (lift motors only, airspeed at most 3 m/s),
    braking (lift motors only, faster: the forward-to-hover deceleration), transition
    (lift motors and pusher), forward (pusher only) and unpowered."""
    segments = []
    try:
        with open(truth) as stream:
            for line in stream:
                row = json.loads(line)
                if row.get("hold", True):
                    continue
                control = row["control"]
                lift = max(control.get("lift_motor_throttles") or [0.]) > .05
                pusher = control["throttle"] > .05
                label = {(True, False): "hover", (True, True): "transition", (False, True): "forward",
                         (False, False): "unpowered"}[(lift, pusher)]
                if label == "hover" and row.get("true_airspeed_m_s", 0.) > 3.:
                    label = "braking"
                if segments and segments[-1]["phase"] == label:
                    segments[-1]["end_sim_s"] = row["time_s"]
                else:
                    segments.append({"phase": label, "start_sim_s": row["time_s"], "end_sim_s": row["time_s"]})
    except OSError:
        return None
    merged = []  # absorb flickers shorter than minimum_s into a neighbouring phase
    for segment in segments:
        short = segment["end_sim_s"]-segment["start_sim_s"] < minimum_s
        if merged and (short or merged[-1]["phase"] == segment["phase"]):
            merged[-1]["end_sim_s"] = segment["end_sim_s"]
        elif merged and merged[-1]["end_sim_s"]-merged[-1]["start_sim_s"] < minimum_s:
            merged[-1].update(phase=segment["phase"], end_sim_s=segment["end_sim_s"])
        else:
            merged.append(dict(segment))
    for phase in merged:
        inside = [s for s in samples if phase["start_sim_s"] <= s["sim_s"] <= phase["end_sim_s"]]
        if len(inside) >= 2 and inside[-1]["wall_s"] > inside[0]["wall_s"] and inside[-1]["sim_s"] > inside[0]["sim_s"]:
            first, last = inside[0], inside[-1]
            phase["real_time_factor"] = (last["sim_s"]-first["sim_s"])/(last["wall_s"]-first["wall_s"])
            if first.get("fdm_cpu_s") is not None and last.get("fdm_cpu_s") is not None:
                phase["fdm_cpu_per_simulated_s"] = (last["fdm_cpu_s"]-first["fdm_cpu_s"])/(last["sim_s"]-first["sim_s"])
            phase["samples"] = len(inside)
    return merged


# ---------------------------------------------------------------------------- main

def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    commands = parser.add_subparsers(dest="command", required=True)
    for name in ("frames", "compare"):
        sub = commands.add_parser(name)
        if name == "compare":
            sub.add_argument("--source", action="append", required=True,
                             help="FDM directory (src/tools/flight_dynamics_model) to measure; repeat for each tree")
        inputs = sub.add_mutually_exclusive_group(required=True)
        inputs.add_argument("--scenario", choices=SCENARIOS)
        inputs.add_argument("--recording", type=Path, help="Flight Deck run directory (truth.jsonl, manifest.json)")
        sub.add_argument("--start", type=int, default=0,
                         help="recording frame where the warm-up starts (earlier frames run untimed, to reach the state)")
        sub.add_argument("--frames", type=int, default=2000, help="timed frames")
        sub.add_argument("--warmup", type=int, default=200, help="untimed frames before timing starts")
        sub.add_argument("--mode", choices=("physics", "session", "record"), default="record")
        sub.add_argument("--repeat", type=int, default=3)
        sub.add_argument("--keep-times", action="store_true", help="include every frame time in the output")
        sub.add_argument("--output", type=Path)
    loop = commands.add_parser("closed-loop")
    loop.add_argument("--scenario", choices=sorted(CLOSED_LOOP), default="quad_hover")
    loop.add_argument("--flights", type=int, default=1, help="flights run at the same time")
    loop.add_argument("--duration", type=float, default=120, help="free-flight seconds per flight")
    loop.add_argument("--binary", help="ArduPlane SITL executable (default .sitl/arduplane-<version>)")
    loop.add_argument("--interval", type=float, default=1., help="sampling interval in wall seconds")
    loop.add_argument("--output", type=Path, help="directory for the runs (default: a new temporary directory)")
    loop.add_argument("--report", type=Path, help="write the JSON report here as well")
    for sub in (commands.choices["frames"], loop):
        sub.add_argument("--source", type=Path, help="FDM directory to measure (default: this script's tree)")
    args = parser.parse_args(argv)
    global SOURCE
    if os.environ.get(CHILD):
        SOURCE = Path(os.environ[CHILD])
    elif args.command != "compare" and args.source is not None:
        SOURCE = args.source.resolve()
    if args.command != "compare":
        sys.path.insert(0, str(SOURCE))
    if args.command == "frames":
        report = frames_command(args)
    elif args.command == "compare":
        report = compare_command(args)
    else:
        report = closed_loop_command(args)
    text = json.dumps(report, indent=2)
    output = getattr(args, "output", None) if args.command != "closed-loop" else args.report
    if output:
        Path(output).write_text(text + "\n")
    print(text)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
