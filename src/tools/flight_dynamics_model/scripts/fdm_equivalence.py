"""Compare FDM outputs of two source trees bit for bit on recorded firmware inputs.

``trace`` replays the PWM of a recorded Flight Deck run through ``Session.process``
of the FDM source tree given by ``--source`` (the explicit bootstrap air-start and
the release are applied at the recorded frames; nothing else is reset), and writes
every output of every frame as exact float hex: the 12-state, the sensor JSON sent
to the firmware, the truth record, the derivative of every RK4 stage, and, at the
end of each frame, the derivative, every force/moment component, the lift and pusher
loads, each lift motor's thrust, torque and current, and the battery state.
``compare`` reports, per quantity, whether two traces are identical and otherwise
the first differing frame and the largest absolute, relative and RMS difference; the
difference per 5-second window (drift), the final state of both, every flag, mode or
other non-numeric value that differs (branch and event changes), and a classification:
``exact``, ``roundoff`` or ``behaviour change``. ``slim`` writes a small replay input
from a recording (manifest and recorded PWM) for running the same comparison elsewhere,
for example on another platform; ``digest`` writes a compact reference of a trace (exact
states, sparse after the first 2000 frames, flag changes and the end), and ``against``
compares a trace made on one machine with a digest made on another.

    python scripts/fdm_equivalence.py trace --source ../baseline/src/tools/flight_dynamics_model \\
        --recording .sitl/flight-deck/<run> --output /tmp/baseline.jsonl.gz
    python scripts/fdm_equivalence.py trace --source . --recording .sitl/flight-deck/<run> \\
        --output /tmp/optimized.jsonl.gz
    python scripts/fdm_equivalence.py compare /tmp/baseline.jsonl.gz /tmp/optimized.jsonl.gz

``--wind``, ``--failure`` and ``--cg`` replace those settings of the recorded setup, so
the same inputs also exercise wind, gusts, motor failures and other CG positions. The
trajectory then departs from the recorded flight (the inputs stay open loop), which
does not matter for comparing two source trees; a run that diverges is traced up to
the error, and the error is part of the trace.

Only public functions present in both trees are used. The trace runs in a separate
process per source tree, so the two trees never share imported modules.
"""

import argparse
import gzip
import json
import math
import os
from pathlib import Path
import struct
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent


def _hex(value):
    """Exact representation of every float (and nested lists/dicts of floats)."""
    if isinstance(value, float):
        return value.hex()
    if isinstance(value, dict):
        return {key: _hex(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [_hex(item) for item in value]
    if hasattr(value, "tolist"):
        return _hex(value.tolist())
    return value


def load_recording(directory):
    directory = Path(directory)
    manifest = json.loads((directory / "manifest.json").read_text())
    truth = directory / "truth.jsonl"
    opener = (lambda: truth.open()) if truth.exists() else (lambda: gzip.open(directory / "truth.jsonl.gz", "rt"))
    with opener() as stream:
        rows = [json.loads(line) for line in stream]
    return manifest, rows


REPLAY_FIELDS = ("frame", "advertised_rate_hz", "pwm", "bootstrap_air_start", "release_applied")


def slim(recording, output):
    """Copy only what ``trace`` reads (manifest, and per frame the PWM and the two
    bootstrap flags) into a small portable replay input: truth.jsonl.gz."""
    manifest, rows = load_recording(recording)
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    (output / "manifest.json").write_text(json.dumps(manifest))
    with gzip.open(output / "truth.jsonl.gz", "wt") as stream:
        for row in rows:
            stream.write(json.dumps({key: row[key] for key in REPLAY_FIELDS if key in row}) + "\n")
    return len(rows)


def servo_packet(row):
    pwm = row["pwm"]
    if len(pwm) == 16:
        return struct.pack("<HHI16H", 18458, row["advertised_rate_hz"], row["frame"], *pwm)
    return struct.pack("<HHI32H", 29569, row["advertised_rate_hz"], row["frame"], *pwm)


def build_session(manifest, *, wind=None, failure=None, cg=None):
    """A Session from the recorded setup, with optional replaced settings."""
    import yaml
    from spearhead.sitl.backend import Session, load_setup
    config = dict(manifest["config"])
    if wind is not None:
        config["wind"] = wind
    if failure is not None:
        config["failure"] = failure
    if cg is not None:
        config["cg_body_xyz_m"] = cg
    with tempfile.TemporaryDirectory(prefix="spearhead-equivalence-") as temporary:
        path = Path(temporary) / "setup.yaml"
        path.write_text(yaml.safe_dump(config))
        physics, mapping, _ = load_setup(path)
    return Session(physics, mapping)


def _end_of_frame(session, control):
    """Standalone evaluation of every load at the state the frame ended in."""
    import numpy as np
    from spearhead.dynamics import dynamics
    from spearhead.force_moment import compute_force_moment_breakdown
    from spearhead.propulsion import lift_propulsion, pusher_performance, pusher_propulsion
    physics = session.physics
    x = physics.state
    wind = physics.wind_ned(physics.time)
    loads = compute_force_moment_breakdown(physics.time, x, physics.params, control, wind_ned=wind)
    lift_force, lift_moment, lift_samples = lift_propulsion(control, physics.params)
    v_air = x[3:6] if wind is None else x[3:6] - _rotation(x).T @ np.asarray(wind, dtype=float)
    pusher_force, pusher_moment = pusher_propulsion(control, physics.params, float(v_air[0]))
    battery = physics.battery
    return {
        "derivative": dynamics(physics.time, x, physics.params, control, wind_ned=wind),
        "loads": {name: [entry["force_b"], entry["moment_b"]] for name, entry in loads.items()},
        "lift": [lift_force, lift_moment],
        "lift_motors": [{key: sample[key] for key in ("thrust_n", "torque_nm", "current_a")} for sample in lift_samples],
        "pusher": [pusher_force, pusher_moment],
        "pusher_performance": pusher_performance(control, physics.params, float(v_air[0])),
        "battery": None if battery is None else {"consumed_ah": battery.consumed_ah,
                                                  "open_circuit_v": battery.open_circuit_voltage()},
    }


def _rotation(x):
    from spearhead.rotations import euler_body_to_ned
    return euler_body_to_ned(*x[6:9])


def trace(recording, output, *, frames=None, start=0, wind=None, failure=None, cg=None):
    from spearhead._paths import frozen_data_files
    manifest, rows = load_recording(recording)
    session = build_session(manifest, wind=wind, failure=failure, cg=cg)
    stages = []
    original = session.physics.derivative

    def recorded_derivative(*args, **kwargs):
        result = original(*args, **kwargs)
        stages.append(result.copy())
        return result

    session.physics.derivative = recorded_derivative
    peer = ("127.0.0.1", 9002)
    end = len(rows) if frames is None else min(len(rows), start + frames)
    written = 0
    with frozen_data_files(), gzip.open(output, "wt") as stream:
        stream.write(json.dumps({"header": {"recording": str(recording), "start": start, "end": end,
                                            "wind": wind, "failure": failure, "cg": cg}}) + "\n")
        for index, row in enumerate(rows[:end]):
            if row.get("bootstrap_air_start"):
                session.air_start(manifest["bootstrap_air_start_state"])
            if row.get("release_applied"):
                session.release()
            stages.clear()
            try:
                reply = session.process(servo_packet(row), peer)
            except ValueError as error:
                stream.write(json.dumps({"frame": index, "error": str(error)}) + "\n")
                break
            if index < start:
                continue
            control = _control_used(session)
            record = json.dumps(session.last_record, allow_nan=False)
            stream.write(json.dumps({"frame": index, "state": _hex(session.physics.state),
                                     "reply": reply.decode(), "record": record,
                                     "stages": _hex(stages), **_hex(_end_of_frame(session, control))},
                                    allow_nan=False) + "\n")
            written += 1
    return written


def _control_used(session):
    """The control the physics received in the last frame (after any failure)."""
    from spearhead.controls import as_control
    return as_control(session.last_record["control"])


def _numbers(value, path=""):
    """Flatten a trace entry into (path, float) pairs; strings are compared whole."""
    if isinstance(value, str):
        try:
            yield path, float.fromhex(value)
        except ValueError:
            yield path, value
    elif isinstance(value, dict):
        for key, item in value.items():
            yield from _numbers(item, f"{path}.{key}" if path else key)
    elif isinstance(value, list):
        for i, item in enumerate(value):
            yield from _numbers(item, f"{path}[{i}]")
    else:
        yield path, value


def _group(path):
    return path.split("[")[0].split(".")[0] if not path.startswith("loads.") else ".".join(path.split(".")[:2]).split("[")[0]


def _json_numbers(text, prefix):
    for path, value in _numbers(json.loads(text), prefix):
        yield path, value


STATE_NAMES = ("north_m", "east_m", "down_m", "u_m_s", "v_m_s", "w_m_s", "roll_rad", "pitch_rad", "yaw_rad",
               "p_rad_s", "q_rad_s", "r_rad_s")
STATE_GROUPS = {"position_m": slice(0, 3), "velocity_m_s": slice(3, 6), "attitude_rad": slice(6, 9),
                "rates_rad_s": slice(9, 12)}


def compare(first, second, *, window=1000, events=20):
    """Per-quantity report; identical means every frame's value has the same bits.

    For each quantity: identical, values compared, first differing frame and path,
    largest absolute and relative difference and RMS difference. ``drift`` gives, per
    window of ``window`` frames, the largest absolute difference of each state group and
    of each quantity; ``final_state`` the last common frame's states and differences;
    ``discrete`` every non-numeric value that differs (flags, modes, strings: branch and
    event changes) with its first frames; ``classification`` is ``exact``, ``roundoff``
    (numbers differ, no flag, event, error or length differs) or ``behaviour change``.
    """
    summary, drift, discrete = {}, {}, {}
    squares = {}
    frames = 0
    ends = []
    last = None
    with gzip.open(first, "rt") as a, gzip.open(second, "rt") as b:
        header_a, header_b = json.loads(next(a))["header"], json.loads(next(b))["header"]
        for line_a, line_b in zip(a, b):
            row_a, row_b = json.loads(line_a), json.loads(line_b)
            if "error" in row_a or "error" in row_b:
                ends.append({"frame": row_a.get("frame"), "first": row_a.get("error"), "second": row_b.get("error")})
                if row_a.get("error") != row_b.get("error"):
                    summary.setdefault("error", {"identical": False, "first_difference_frame": row_a["frame"]})
                break
            frames += 1
            frame = row_a["frame"]
            bucket = drift.setdefault(frame // window * window, {})
            for side in (row_a, row_b):
                side["reply"] = side["reply"].strip()
            state_a = [float.fromhex(v) for v in row_a["state"]]
            state_b = [float.fromhex(v) for v in row_b["state"]]
            last = (frame, state_a, state_b)
            for name, part in STATE_GROUPS.items():
                diff = max(abs(x - y) for x, y in zip(state_a[part], state_b[part]))
                bucket[f"state.{name}"] = max(bucket.get(f"state.{name}", 0.), diff)
            pairs_a = dict(_flatten(row_a))
            pairs_b = dict(_flatten(row_b))
            for path in pairs_a.keys() | pairs_b.keys():
                group = _group(path)
                entry = summary.setdefault(group, {"identical": True, "values_compared": 0,
                                                   "first_difference_frame": None, "max_abs_difference": 0.,
                                                   "max_rel_difference": 0., "rms_difference": 0.})
                entry["values_compared"] += 1
                va, vb = pairs_a.get(path), pairs_b.get(path)
                numeric = isinstance(va, float) and isinstance(vb, float)
                if numeric and math.isfinite(va) and math.isfinite(vb):
                    total = squares.setdefault(group, [0., 0])
                    total[0] += (va - vb)**2
                    total[1] += 1
                if _same(va, vb):
                    continue
                entry["identical"] = False
                if entry["first_difference_frame"] is None:
                    entry["first_difference_frame"] = frame
                    entry["first_difference_path"] = path
                if numeric and math.isfinite(va) and math.isfinite(vb):
                    diff = abs(va - vb)
                    entry["max_abs_difference"] = max(entry["max_abs_difference"], diff)
                    bucket[group] = max(bucket.get(group, 0.), diff)
                    scale = max(abs(va), abs(vb))
                    if scale > 0:
                        entry["max_rel_difference"] = max(entry["max_rel_difference"], diff/scale)
                else:
                    event = discrete.setdefault(path, {"frames_different": 0, "first_frames": []})
                    event["frames_different"] += 1
                    if len(event["first_frames"]) < events:
                        event["first_frames"].append({"frame": frame, "first": va, "second": vb})
    for group, (total, count) in squares.items():
        summary[group]["rms_difference"] = math.sqrt(total/count) if count else 0.
    lengths_match = _count(first) == _count(second)
    identical = lengths_match and all(entry["identical"] for entry in summary.values())
    same_ends = ends == [] or all(end["first"] == end["second"] for end in ends)
    if identical:
        classification = "exact"
    elif lengths_match and same_ends and not discrete:
        classification = "roundoff"
    else:
        classification = "behaviour change"
    final = None
    if last is not None:
        frame, state_a, state_b = last
        final = {"frame": frame, "first": dict(zip(STATE_NAMES, state_a)), "second": dict(zip(STATE_NAMES, state_b)),
                 "difference": {name: b - a for name, a, b in zip(STATE_NAMES, state_a, state_b)}}
    return {"first": header_a, "second": header_b, "frames_compared": frames, "trace_lengths_match": lengths_match,
            "end": ends, "identical": identical, "classification": classification,
            "quantities": dict(sorted(summary.items())), "discrete": discrete, "final_state": final,
            "drift_window_frames": window,
            "drift": {str(start): dict(sorted(values.items())) for start, values in sorted(drift.items())}}


def _discrete(record_text):
    """The flags, modes and other non-numeric outputs of a truth record, by path (booleans,
    strings and nulls; integers there are inputs and counters, such as PWM and frame)."""
    return {path: value for path, value in _json_numbers(record_text, "record")
            if isinstance(value, (bool, str)) or value is None}


def digest(trace_path, output, *, dense=2000, every=20):
    """A compact reference of a trace for comparison on another machine: the exact state
    of every one of the first ``dense`` frames, then of every ``every``-th frame and the
    last one, each frame's flags and modes where they change, and how the trace ended."""
    import platform
    rows = []
    previous = None
    last = None
    with gzip.open(trace_path, "rt") as stream:
        header = json.loads(next(stream))["header"]
        for index, line in enumerate(stream):
            row = json.loads(line)
            if "error" in row:
                rows.append({"frame": row["frame"], "error": row["error"]})
                break
            flags = _discrete(row["record"])
            changed = flags != previous
            if index < dense or index % every == 0 or changed:
                rows.append({"frame": row["frame"], "state": row["state"], **({"flags": flags} if changed else {})})
            previous, last = flags, {"frame": row["frame"], "state": row["state"]}
    if last is not None and (not rows or rows[-1].get("frame") != last["frame"]):
        rows.append(last)
    info = {"machine": platform.machine(), "system": platform.system(), "python": platform.python_version()}
    for module in ("numpy", "scipy", "numba"):
        try:
            info[module] = __import__(module).__version__
        except ImportError:
            info[module] = None
    with gzip.open(output, "wt") as stream:
        stream.write(json.dumps({"digest": {"trace": header, "platform": info, "dense": dense, "every": every}}) + "\n")
        for row in rows:
            stream.write(json.dumps(row) + "\n")
    return len(rows)


def against(trace_path, digest_path, *, window=1000):
    """Compare a trace with a digest made elsewhere (``digest``), like ``compare``."""
    with gzip.open(digest_path, "rt") as stream:
        meta = json.loads(next(stream))["digest"]
        reference = [json.loads(line) for line in stream]
    by_frame = {row["frame"]: row for row in reference}
    end_reference = next((row for row in reference if "error" in row), None)
    groups = {name: {"max_abs_difference": 0., "max_rel_difference": 0., "first_difference_frame": None}
              for name in STATE_GROUPS}
    drift, flag_changes, flags_seen = {}, {}, None
    compared, last, end = 0, None, None
    flags_reference = None
    with gzip.open(trace_path, "rt") as stream:
        json.loads(next(stream))
        for line in stream:
            row = json.loads(line)
            if "error" in row:
                end = {"frame": row["frame"], "error": row["error"]}
                break
            ref = by_frame.get(row["frame"])
            flags = _discrete(row["record"])
            if ref is not None and "flags" in ref:
                flags_reference = ref["flags"]
            if flags != flags_seen:
                flags_seen = flags
            if flags_reference is not None and flags != flags_reference:
                for path in flags.keys() | flags_reference.keys():
                    if flags.get(path) != flags_reference.get(path):
                        entry = flag_changes.setdefault(path, {"frames_different": 0, "first_frames": []})
                        entry["frames_different"] += 1
                        if len(entry["first_frames"]) < 20:
                            entry["first_frames"].append({"frame": row["frame"], "reference": flags_reference.get(path),
                                                          "this": flags.get(path)})
            if ref is None or "state" not in ref:
                continue
            compared += 1
            mine = [float.fromhex(v) for v in row["state"]]
            theirs = [float.fromhex(v) for v in ref["state"]]
            last = (row["frame"], theirs, mine)
            bucket = drift.setdefault(str(row["frame"] // window * window), {})
            for name, part in STATE_GROUPS.items():
                for a, b in zip(theirs[part], mine[part]):
                    if a.hex() == b.hex():
                        continue
                    diff = abs(a - b)
                    group = groups[name]
                    if group["first_difference_frame"] is None:
                        group["first_difference_frame"] = row["frame"]
                    group["max_abs_difference"] = max(group["max_abs_difference"], diff)
                    scale = max(abs(a), abs(b))
                    if scale > 0:
                        group["max_rel_difference"] = max(group["max_rel_difference"], diff/scale)
                    bucket[name] = max(bucket.get(name, 0.), diff)
    expected_frames = sum(1 for row in reference if "state" in row)
    identical = (compared == expected_frames and all(g["first_difference_frame"] is None for g in groups.values())
                 and not flag_changes and end == (None if end_reference is None else
                                                  {"frame": end_reference["frame"], "error": end_reference["error"]}))
    same_end = (end is None) == (end_reference is None) and (end is None or end["error"] == end_reference["error"])
    classification = "exact" if identical else (
        "roundoff" if compared == expected_frames and not flag_changes and same_end else "behaviour change")
    final = None
    if last is not None:
        frame, theirs, mine = last
        final = {"frame": frame, "difference": {name: b - a for name, a, b in zip(STATE_NAMES, theirs, mine)}}
    return {"reference_platform": meta["platform"], "frames_compared": compared, "reference_frames": expected_frames,
            "classification": classification, "state": groups, "flags": flag_changes,
            "end": {"reference": end_reference, "this": end}, "final_state": final, "drift_window_frames": window,
            "drift": dict(sorted(drift.items(), key=lambda item: int(item[0])))}


def _flatten(row):
    for key, value in row.items():
        if key in ("frame",):
            continue
        if key == "reply":
            yield from _json_numbers(value, "sensor")
        elif key == "record":
            yield from _json_numbers(value, "record")
        else:
            yield from _numbers(value, key)


def _same(a, b):
    if isinstance(a, float) and isinstance(b, float):
        return a.hex() == b.hex()
    return a == b


def _count(path):
    with gzip.open(path, "rt") as stream:
        return sum(1 for _ in stream)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    commands = parser.add_subparsers(dest="command", required=True)
    run = commands.add_parser("trace", help="replay a recording and write every output")
    run.add_argument("--source", type=Path, required=True,
                     help="FDM directory (src/tools/flight_dynamics_model) whose spearhead package to run")
    run.add_argument("--recording", type=Path, required=True, help="Flight Deck run directory (truth.jsonl, manifest.json)")
    run.add_argument("--output", type=Path, required=True)
    run.add_argument("--start", type=int, default=0, help="first frame to write (earlier frames still run)")
    run.add_argument("--frames", type=int, help="frames to write from --start (default: to the end)")
    run.add_argument("--wind", type=json.loads, help='replacement wind setting, e.g. \'{"speed_m_s": 6, "from_deg": 90}\'')
    run.add_argument("--failure", type=json.loads, help='replacement failure, e.g. \'{"kind": "lift_fr_out", "start_s": 10}\'')
    run.add_argument("--cg", type=json.loads, help="replacement CG [x, y, z] in m")
    check = commands.add_parser("compare", help="compare two traces")
    check.add_argument("first", type=Path)
    check.add_argument("second", type=Path)
    check.add_argument("--output", type=Path)
    check.add_argument("--window", type=int, default=1000, help="frames per drift window (default 1000 = 5 s)")
    check.add_argument("--summary", action="store_true", help="print one line instead of the full report")
    reference = commands.add_parser("digest", help="write a compact reference of a trace for another machine")
    reference.add_argument("trace", type=Path)
    reference.add_argument("output", type=Path)
    elsewhere = commands.add_parser("against", help="compare a trace with a digest made on another machine")
    elsewhere.add_argument("trace", type=Path)
    elsewhere.add_argument("digest", type=Path)
    elsewhere.add_argument("--output", type=Path)
    small = commands.add_parser("slim", help="write a small portable replay input from a Flight Deck run")
    small.add_argument("recording", type=Path)
    small.add_argument("output", type=Path)
    args = parser.parse_args(argv)
    if args.command == "slim":
        print(json.dumps({"frames": slim(args.recording, args.output), "output": str(args.output)}))
        return 0
    if args.command == "digest":
        print(json.dumps({"rows": digest(args.trace, args.output), "output": str(args.output)}))
        return 0
    if args.command == "against":
        result = against(args.trace, args.digest)
        text = json.dumps(result, indent=2)
        if args.output:
            args.output.write_text(text + "\n")
        worst = max(result["state"].items(), key=lambda item: item[1]["max_abs_difference"])
        print(f"{result['classification']}: {result['frames_compared']}/{result['reference_frames']} reference frames, "
              f"largest state difference {worst[1]['max_abs_difference']:.3g} in {worst[0]}, "
              f"{len(result['flags'])} flags differ")
        return 0 if result["classification"] != "behaviour change" else 1
    if args.command == "trace":
        if os.environ.get("SPEARHEAD_EQUIVALENCE_CHILD") != "1":
            # A fresh interpreter, so that only --source's spearhead package is imported.
            env = {**os.environ, "SPEARHEAD_EQUIVALENCE_CHILD": "1", "PYTHONDONTWRITEBYTECODE": "1",
                   "OPENBLAS_NUM_THREADS": "1"}
            return subprocess.call([sys.executable, "-I", str(Path(__file__).resolve()), *(argv or sys.argv[1:])],
                                   env=env)
        sys.path.insert(0, str(args.source.resolve()))
        written = trace(args.recording.resolve(), args.output.resolve(), frames=args.frames, start=args.start,
                        wind=args.wind, failure=args.failure, cg=args.cg)
        print(json.dumps({"frames_written": written, "output": str(args.output)}))
        return 0
    result = compare(args.first, args.second, window=args.window)
    text = json.dumps(result, indent=2)
    if args.output:
        args.output.write_text(text + "\n")
    if args.summary:
        worst = max(result["quantities"].items(), key=lambda item: item[1].get("max_abs_difference", 0.),
                    default=(None, {}))
        print(f"{result['classification']}: {result['frames_compared']} frames, "
              f"largest difference {worst[1].get('max_abs_difference', 0.):.3g} in {worst[0]}, "
              f"{len(result['discrete'])} discrete fields differ")
    else:
        print(text)
    return 0 if result["identical"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
