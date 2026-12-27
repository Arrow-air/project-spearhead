"""Post-flight analysis of a completed SITL recording: bounded, lazy and owner-scoped by the caller.

A recording directory holds ``truth.jsonl`` (FDM truth at the physics rate), ``telemetry.jsonl``
(ArduPilot MAVLink as received), ``events.json``, ``report.json``, ``manifest.json`` and the
firmware's own DataFlash log under ``logs/``. Nothing here starts, stops or changes a flight.

Two index stages, each built once per recording in a worker process and stored next to the
recording (``analysis/v1``), so the server never keeps decoded JSON rows in memory and a second
look costs only a file read:

* stage ``fdm`` (Overview): FDM truth channels as a float64 column file, the byte offset of
  every truth line (exact row lookup for View in Fly), confirmed modes from HEARTBEAT, requested
  modes and messages from ``events.json``, the recorded outcome and checks, metrics and flags.
* stage ``dataflash`` (Data Explorer only): per-message record offsets of each ``.BIN`` log
  (``spearhead.dataflash``), its numeric field catalog and the clock alignment with FDM truth.

Queries (plot data, exact cursor values, interval statistics, CSV rows) read memory-mapped
columns and decode one DataFlash message type at a time. The analysis clock is simulation time
minus ``t0``: the release time of air starts, otherwise the first truth sample outside the
bootstrap hold. Callers resolve run ids through the owner's own recording list; this module never
accepts a path from a browser.
"""

from __future__ import annotations

import gzip
import json
import math
import os
import re
import threading
import time
from collections import OrderedDict
from pathlib import Path

import numpy as np

INDEX_VERSION = 1
INDEX_DIR = Path("analysis") / f"v{INDEX_VERSION}"
MODE_NAMES = {16: "INITIALISING", 0: "MANUAL", 1: "CIRCLE", 2: "STABILIZE", 3: "TRAINING", 4: "ACRO", 5: "FBWA", 6: "FBWB", 7: "CRUISE",
              8: "AUTOTUNE", 10: "AUTO", 11: "RTL", 12: "LOITER", 13: "TAKEOFF", 15: "GUIDED", 17: "QSTABILIZE",
              18: "QHOVER", 19: "QLOITER", 20: "QLAND", 21: "QRTL", 22: "QAUTOTUNE", 23: "QACRO", 24: "THERMAL"}
MAV_MODE_FLAG_SAFETY_ARMED = 128

# FDM channels: (name, unit, source, kind, description). Sources: "FDM truth" is the simulated
# state; "FDM model estimate" a quantity the model computes but nothing measures; "FDM input" the
# model's virtual control inputs; "FDM flag" a recorded boolean.
FDM_CHANNELS = (
    ("TAS", "m/s", "FDM truth", "value", "recorded true airspeed"),
    ("Altitude", "m", "FDM truth", "value", "height above the origin (−down)"),
    ("Climb", "m/s", "FDM truth", "value", "−NED down velocity"),
    ("Groundspeed", "m/s", "FDM truth", "value", "horizontal earth-relative speed"),
    ("Inertial speed", "m/s", "FDM truth", "value", "magnitude of the 3-D inertial velocity"),
    ("Roll", "°", "FDM truth", "value", "ZYX Euler roll"),
    ("Pitch", "°", "FDM truth", "value", "ZYX Euler pitch"),
    ("Heading", "°", "FDM truth", "circular", "ZYX Euler yaw, 0–360"),
    ("Roll rate", "°/s", "FDM truth", "value", "body p"),
    ("Pitch rate", "°/s", "FDM truth", "value", "body q"),
    ("Yaw rate", "°/s", "FDM truth", "value", "body r"),
    ("Angle of attack", "°", "FDM truth", "value", "recorded alpha"),
    ("Sideslip", "°", "FDM truth", "value", "recorded beta"),
    ("Wind N", "m/s", "FDM truth", "value", "wind NED north (empty when the run has no wind field)"),
    ("Wind E", "m/s", "FDM truth", "value", "wind NED east"),
    ("Wind D", "m/s", "FDM truth", "value", "wind NED down"),
    ("Lift M1 FR command", "", "FDM input", "value", "delivered lift command 0–1"),
    ("Lift M4 RR command", "", "FDM input", "value", "delivered lift command 0–1"),
    ("Lift M2 RL command", "", "FDM input", "value", "delivered lift command 0–1"),
    ("Lift M3 FL command", "", "FDM input", "value", "delivered lift command 0–1"),
    ("Pusher command", "", "FDM input", "value", "delivered pusher command 0–1"),
    ("Aileron input", "°", "FDM input", "value", "virtual aileron input"),
    ("Elevator input", "°", "FDM input", "value", "virtual elevator input"),
    ("Rudder input", "°", "FDM input", "value", "virtual rudder input"),
    ("Pusher current", "A", "FDM model estimate", "value", "from the run's static pusher curve"),
    ("Pusher thrust", "N", "FDM model estimate", "value", "from the run's static pusher curve"),
    ("Battery voltage", "V", "FDM model estimate", "value", "simulated sensor voltage"),
    ("Battery current", "A", "FDM model estimate", "value", "simulated sensor current"),
    ("Failure active", "", "FDM flag", "state", "injected failure acting on the model"),
    ("Control extrapolation", "", "FDM flag", "state", "inputs outside measured aerodynamic coverage"),
    ("Pusher over rating", "", "FDM flag", "state", "pusher current above its sustainable rating"),
)
FDM_NAMES = [c[0] for c in FDM_CHANNELS]
TIME_COLUMN = len(FDM_CHANNELS)          # analysis columns, then simulation time
FLAGS = (("Control extrapolation", "Model coverage"), ("Pusher over rating", "Model coverage"),
         ("Failure active", "Failure onset (FDM)"))
OVERVIEW_GROUPS = {"Flight": ("TAS", "Altitude", "Climb"), "Attitude": ("Roll", "Pitch", "Heading"),
                   "Rates": ("Roll rate", "Pitch rate", "Yaw rate"),
                   "Propulsion": ("Pusher current", "Pusher thrust", "Pusher command")}
METRICS = (("Max TAS", "TAS", "max"), ("Min altitude", "Altitude", "min"), ("Peak |roll|", "Roll", "absmax"),
           ("Peak |pitch|", "Pitch", "absmax"), ("Peak pusher current", "Pusher current", "max"))


# --------------------------------------------------------------------------------------- files

def _open_text(path):
    path = Path(path)
    if path.exists():
        return open(path, "rb")
    gz = path.with_name(path.name + ".gz")
    if gz.exists():
        return gzip.open(gz, "rb")
    return None


def _source_stamp(directory, names):
    stamp = {}
    for name in names:
        for candidate in (directory / name, directory / (name + ".gz")):
            if candidate.exists():
                st = candidate.stat()
                stamp[candidate.name] = [st.st_size, int(st.st_mtime)]
    return stamp


def _finite(value):
    return isinstance(value, (int, float)) and not isinstance(value, bool) and math.isfinite(value)


def _num(value):
    return float(value) if _finite(value) else math.nan


def _read_json(path):
    try:
        return json.loads(Path(path).read_text())
    except (OSError, ValueError):
        return None


def recording_outcome(directory):
    """The recorded outcome, never inferred from flags or recomputed thresholds.

    ``status``: "passed", "not_passed" (the runner's checks failed), "failed" (the runner reported
    an error in the report or recorded a ``failed`` event), "stopped" (the visitor pressed Stop), "completed" (interactive session),
    "incomplete" (the run ended without a full report) or "unavailable" (no readable report).
    """
    directory = Path(directory)
    report = _read_json(directory / "report.json")
    session = _read_json(directory.parent / (directory.name + ".session.json")) or {}
    ended = _read_json(directory / "simulation-ended.json")
    stopped = bool(session.get("cancelled"))
    if not isinstance(report, dict):
        status = "stopped" if stopped else "unavailable"
        return {"status": status, "label": "Stopped · no report" if stopped else "Report unavailable",
                "passed": None, "checks": {}, "errors": [], "acceptance": None, "ended": ended}
    passed = report.get("passed")
    errors = [str(e) for e in report.get("errors") or []]
    events = _read_json(directory / "events.json")
    for event in events if isinstance(events, list) else []:
        if isinstance(event, dict) and event.get("event") == "failed" and event.get("error"):
            text = str(event["error"])
            match = re.match(r"^\w+\((['\"])(.*)\1\)$", text, re.S)       # RuntimeError('...') -> ...
            when = event.get("time_s")
            errors.append((match.group(2) if match else text) + (f" (recorded at {when - report['release_at_s']:.2f} s)"
                                                                 if _finite(when) and _finite(report.get("release_at_s")) else ""))
    checks = {k: v for k, v in (report.get("checks") or {}).items() if isinstance(v, bool)}
    if stopped:
        status, label = "stopped", "Stopped by user"
    elif report.get("test_kind") == "interactive_session" and passed is True:
        status, label = "completed", "Completed · interactive"
    elif passed is True:
        status, label = "passed", "Passed"
    elif errors:
        status, label = "failed", "Failed · " + errors[0][:140]
    elif passed is False:
        status, label = "not_passed", "Not passed"
    else:
        status, label = "incomplete", "Incomplete · no verdict"
    return {"status": status, "label": label, "passed": passed if isinstance(passed, bool) else None,
            "checks": checks, "errors": errors, "acceptance": report.get("acceptance"),
            "test_kind": report.get("test_kind"), "ended": ended,
            "release_at_s": report.get("release_at_s") if _finite(report.get("release_at_s")) else None}


# ---------------------------------------------------------------------------------- stage: fdm

def _truth_values(row):
    """One truth row -> the FDM_CHANNELS values (nan where not recorded)."""
    state = row.get("state") or ()
    control = row.get("control") or {}
    pusher = row.get("pusher") or {}
    sensor = (row.get("sensor") or {}).get("battery") or {}
    out = [math.nan]*len(FDM_CHANNELS)
    out[0] = _num(row.get("true_airspeed_m_s"))
    if len(state) >= 12 and all(_finite(v) for v in state[:12]):
        u, v, w, phi, theta, psi = state[3:9]
        cf, sf, ct, st, cp, sp = math.cos(phi), math.sin(phi), math.cos(theta), math.sin(theta), math.cos(psi), math.sin(psi)
        north = ct*cp*u + (sf*st*cp - cf*sp)*v + (cf*st*cp + sf*sp)*w
        east = ct*sp*u + (sf*st*sp + cf*cp)*v + (cf*st*sp - sf*cp)*w
        down = -st*u + sf*ct*v + cf*ct*w
        out[1], out[2] = -state[2], -down
        out[3], out[4] = math.hypot(north, east), math.sqrt(u*u + v*v + w*w)
        out[5], out[6], out[7] = math.degrees(phi), math.degrees(theta), math.degrees(psi) % 360
        out[8], out[9], out[10] = (math.degrees(x) for x in state[9:12])
    out[11], out[12] = _num(row.get("alpha_deg")), _num(row.get("beta_deg"))
    wind = row.get("wind_ned_m_s")
    if isinstance(wind, (list, tuple)) and len(wind) == 3:
        out[13], out[14], out[15] = (_num(x) for x in wind)
    lift = control.get("lift_motor_throttles")
    if isinstance(lift, (list, tuple)) and len(lift) == 4:
        out[16], out[17], out[18], out[19] = (_num(x) for x in lift)   # FDM order FR, RR, RL, FL
    out[20] = _num(control.get("throttle"))
    for i, key in ((21, "da"), (22, "de"), (23, "dr")):
        value = control.get(key)
        out[i] = math.degrees(value) if _finite(value) else math.nan
    out[24], out[25] = _num(pusher.get("current_a")), _num(pusher.get("thrust_n"))
    out[26], out[27] = _num(sensor.get("voltage")), _num(sensor.get("current"))
    for i, value in ((28, row.get("failure_active")), (29, row.get("control_coverage_exceeded")),
                     (30, pusher.get("above_sustainable_current"))):
        out[i] = float(value) if isinstance(value, bool) else math.nan
    return out


def _segments(times, values):
    """[(start_time, value)] for each change of a step signal."""
    out, last = [], object()
    for t, v in zip(times, values):
        if v != last:
            out.append((t, v))
            last = v
    return out


def build_fdm_index(directory):
    """Stage ``fdm``: stream truth and telemetry once; write columns, offsets and meta.json.

    Runs in a worker process. Memory stays bounded by the column arrays (8 bytes per value):
    lines are parsed one at a time and never kept.
    """
    from array import array
    directory = Path(directory)
    out = directory / INDEX_DIR
    out.mkdir(parents=True, exist_ok=True)
    started = time.monotonic()
    columns = [array("d") for _ in range(len(FDM_CHANNELS) + 1)]
    offsets, holds = array("Q"), array("b")
    truth = _open_text(directory / "truth.jsonl")
    if truth is None:
        raise FileNotFoundError("this recording has no FDM truth")
    position = 0
    bad_lines = 0
    first_free = None
    with truth:
        for line in truth:
            start, position = position, position + len(line)
            if not line.strip():
                continue
            try:
                row = json.loads(line)
                t = float(row["time_s"])
            except (ValueError, KeyError, TypeError):
                bad_lines += 1
                continue
            values = _truth_values(row)
            for column, value in zip(columns, values):
                column.append(value)
            columns[TIME_COLUMN].append(t)
            offsets.append(start)
            hold = bool(row.get("hold"))
            holds.append(1 if hold else 0)
            if first_free is None and not hold:
                first_free = t
    # Written column by column into a file-backed array: the peak is the parsed columns, not a copy.
    data = np.lib.format.open_memmap(out / "fdm.npy.tmp", mode="w+", dtype=np.float64, shape=(len(offsets), len(columns)))
    for i in range(len(columns)):
        data[:, i] = np.frombuffer(columns[i], dtype=np.float64)
        columns[i] = None
    data.flush()
    del columns
    os.replace(out / "fdm.npy.tmp", out / "fdm.npy")
    data = np.load(out / "fdm.npy", mmap_mode="r")
    np.save(out / "fdm_offsets.npy", np.frombuffer(offsets, dtype=np.uint64))
    hold_mask = np.frombuffer(holds, dtype=np.int8).astype(bool)
    # Confirmed modes and arming from HEARTBEAT; the firmware sends about one per second.
    heartbeats, gaps_tm = [], 0
    telemetry = _open_text(directory / "telemetry.jsonl")
    if telemetry is not None:
        with telemetry:
            for line in telemetry:
                if b'"HEARTBEAT"' not in line:
                    continue
                try:
                    item = json.loads(line)
                    message = item["message"]
                    heartbeats.append((float(item["fdm_time_s"]), int(message["custom_mode"]),
                                       bool(int(message["base_mode"]) & MAV_MODE_FLAG_SAFETY_ARMED)))
                except (ValueError, KeyError, TypeError):
                    gaps_tm += 1
    events = _read_json(directory / "events.json") or []
    outcome = recording_outcome(directory)
    t_sim = data[:, TIME_COLUMN]
    release = outcome.get("release_at_s")
    t0 = release if release is not None else first_free if first_free is not None else (float(t_sim[0]) if len(t_sim) else 0.)
    origin = ("release (report)" if release is not None else
              "first sample outside the bootstrap hold" if first_free is not None else "first truth sample")
    meta = {"version": INDEX_VERSION, "stage": "fdm", "source": _source_stamp(directory, ["truth.jsonl", "telemetry.jsonl",
                                                                                         "report.json", "events.json"]),
            "built_s": round(time.monotonic() - started, 3), "samples": int(len(t_sim)), "bad_lines": bad_lines,
            "t0_s": t0, "time_origin": origin, "outcome": outcome,
            "channels": [{"name": n, "unit": u, "source": s, "kind": k, "description": d} for n, u, s, k, d in FDM_CHANNELS]}
    if len(t_sim):
        rel = t_sim - t0
        dt = np.diff(t_sim)
        median = float(np.median(dt)) if len(dt) else 0.
        gap = max(3*median, median + 1e-3)
        meta.update(start_s=float(rel[0]), end_s=float(rel[-1]), window={"start_s": 0. if rel[-1] >= 0 else float(rel[0]),
                                                                          "end_s": float(rel[-1])},
                    sample_interval_s=median, gaps=[[float(rel[i]), float(rel[i+1])] for i in np.flatnonzero(dt > gap)[:200]],
                    backwards=int(np.count_nonzero(dt <= 0)), hold_samples=int(hold_mask.sum()))
        window = rel >= meta["window"]["start_s"]
        metrics = []
        for label, name, how in METRICS:
            column = data[window, FDM_NAMES.index(name)]
            valid = np.flatnonzero(np.isfinite(column))
            if not len(valid):
                metrics.append({"label": label, "signal": name, "value": None, "time_s": None, "samples": 0,
                                "unit": FDM_CHANNELS[FDM_NAMES.index(name)][1]})
                continue
            values = column[valid]
            pick = int(np.argmax(values) if how == "max" else np.argmin(values) if how == "min" else np.argmax(np.abs(values)))
            value = float(abs(values[pick]) if how == "absmax" else values[pick])
            metrics.append({"label": label, "signal": name, "value": value,
                            "time_s": float(rel[window][valid[pick]]), "samples": int(len(valid)),
                            "unit": FDM_CHANNELS[FDM_NAMES.index(name)][1],
                            "source": FDM_CHANNELS[FDM_NAMES.index(name)][2]})
        meta["metrics"] = metrics
        flags = []
        for name, group in FLAGS:
            column = data[:, FDM_NAMES.index(name)]
            recorded = np.isfinite(column)
            on = np.flatnonzero((column > .5) & window)
            before = np.flatnonzero((column > .5) & ~window)
            flags.append({"name": name, "group": group, "recorded": bool(recorded[window].any()),
                          "first_s": float(rel[on[0]]) if len(on) else None, "samples_on": int(len(on)),
                          "before_window": bool(len(before))})
        meta["flags"] = flags
    meta["modes"] = [{"time_s": t - t0, "mode": m, "name": MODE_NAMES.get(m, f"Mode {m}")}
                     for t, m in _segments([h[0] for h in heartbeats], [h[1] for h in heartbeats])]
    meta["armed"] = [{"time_s": t - t0, "armed": a} for t, a in _segments([h[0] for h in heartbeats], [h[2] for h in heartbeats])]
    meta["heartbeats"] = {"count": len(heartbeats), "unreadable": gaps_tm,
                          "median_interval_s": float(np.median(np.diff([h[0] for h in heartbeats]))) if len(heartbeats) > 2 else None}
    meta["requested_modes"] = [{"time_s": float(e["time_s"]) - t0, "mode": int(e["mode"]),
                                "name": MODE_NAMES.get(int(e["mode"]), f"Mode {e['mode']}")}
                               for e in events if isinstance(e, dict) and e.get("event") == "mode_requested"
                               and _finite(e.get("time_s")) and isinstance(e.get("mode"), int)]
    meta["messages"] = [{"time_s": float(e["time_s"]) - t0, "severity": e.get("severity"), "text": str(e.get("text"))[:120]}
                        for e in events if isinstance(e, dict) and e.get("event") == "firmware_message" and _finite(e.get("time_s"))][:300]
    manifest = _read_json(directory / "manifest.json") or {}
    aircraft = manifest.get("aircraft") or {}
    meta["recording"] = {"aircraft": aircraft.get("label") or aircraft.get("id"), "scenario": (manifest.get("config") or {}).get("scenario")
                         or outcome.get("test_kind"),
                         "firmware": (manifest.get("config") or {}).get("firmware"),
                         "physics_rate_hz": (manifest.get("config") or {}).get("physics_rate_hz")}
    tmp = out / "meta.json.tmp"
    tmp.write_text(json.dumps(meta))
    tmp.replace(out / "meta.json")
    return str(out / "meta.json")


# ------------------------------------------------------------------------------ stage: dataflash

def _logs(directory):
    return sorted((Path(directory) / "logs").glob("*.BIN"))


def build_dataflash_index(directory):
    """Stage ``dataflash``: scan every .BIN once; offsets, catalog and clock alignment.

    Runs in a worker process. Several logs are indexed separately (a firmware restart writes a new
    file); a corrupt or empty log is reported, not guessed around.
    """
    from . import dataflash
    directory = Path(directory)
    out = directory / INDEX_DIR
    out.mkdir(parents=True, exist_ok=True)
    meta_path = out / "meta.json"
    meta = json.loads(meta_path.read_text())
    t0 = meta["t0_s"]
    logs = []
    for number, path in enumerate(_logs(directory)):
        entry = {"file": path.name, "number": number, "bytes": path.stat().st_size}
        try:
            scanned = dataflash.scan_log(path)
        except (OSError, ValueError) as exc:
            logs.append({**entry, "status": "unreadable", "error": str(exc)[:200]})
            continue
        scanned["path"] = str(path)
        catalog = dataflash.field_catalog(scanned)
        offsets, table = [], {}
        position = 0
        for kind, spec in scanned["types"].items():
            array = spec["offsets"].astype(np.uint64)
            table[str(kind)] = {"name": spec["name"], "format": spec["format"], "columns": spec["columns"],
                                "length": spec["length"], "start": position, "count": int(len(array))}
            offsets.append(array)
            position += len(array)
        np.save(out / f"df{number}_offsets.npy", np.concatenate(offsets) if offsets else np.zeros(0, np.uint64))
        reader = dataflash.DataFlashLog(path, scanned)
        time_info = _time_checks(reader, scanned)
        alignment = _alignment(reader, scanned, directory / INDEX_DIR, t0)
        reader.close()
        logs.append({**entry, "status": "truncated" if scanned["truncated"] else "ok", "records": scanned["records"],
                     "skipped_bytes": scanned["skipped_bytes"], "truncated": scanned["truncated"],
                     "types": table, "units": scanned["units"], "mults": scanned["mults"],
                     "fmtu": {str(k): list(v) for k, v in scanned["fmtu"].items()},
                     "catalog": catalog, "time": time_info, "alignment": alignment})
    meta["dataflash"] = {"logs": logs, "built_s": None}
    meta["source"].update(_source_stamp(directory, [f"logs/{p.name}" for p in _logs(directory)]))
    tmp = out / "meta.json.tmp"
    tmp.write_text(json.dumps(meta))
    tmp.replace(meta_path)
    return str(meta_path)


def _time_checks(reader, scanned):
    """Monotonicity, restarts and span of TimeUS over all records with a TimeUS field."""
    spans, backwards = [], 0
    for kind, spec in scanned["types"].items():
        if "TimeUS" not in spec["columns"].split(","):
            continue
        times = reader.decode(kind)["TimeUS"]
        if not len(times):
            continue
        spans.append((int(times[0]), int(times[-1])))
        backwards += int(np.count_nonzero(np.diff(times) < 0))
    if not spans:
        return {"status": "no time base"}
    return {"first_us": min(s[0] for s in spans), "last_us": max(s[1] for s in spans), "backwards_steps": backwards,
            "status": "monotonic" if backwards == 0 else "restarts or reordering"}


def _alignment(reader, scanned, index_dir, t0):
    """Offset between DataFlash TimeUS and the FDM clock, verified with the SIM message.

    SITL's SIM message logs the simulator's attitude as the firmware received it, i.e. FDM truth.
    Candidate lags ±0.25 s are tested; the alignment is "verified" only when roll and pitch agree to
    within 0.5° RMS over at least 100 samples. Otherwise the DataFlash clock is labelled and
    cross-source overlays are disabled.
    """
    kind = next((k for k, s in scanned["types"].items() if s["name"] == "SIM"), None)
    base = {"method": "DataFlash TimeUS/1e6 − t0 compared with SIM.Roll/SIM.Pitch against FDM truth"}
    if kind is None:
        return {**base, "status": "unverified", "reason": "no SIM message in this log", "lag_s": 0.}
    sim = reader.decode(kind)
    if "Roll" not in sim or "Pitch" not in sim or len(sim["TimeUS"]) < 100:
        return {**base, "status": "unverified", "reason": "SIM has too few samples", "lag_s": 0.}
    data = np.load(index_dir / "fdm.npy", mmap_mode="r")
    t_truth = np.asarray(data[:, TIME_COLUMN])
    roll, pitch = np.asarray(data[:, FDM_NAMES.index("Roll")]), np.asarray(data[:, FDM_NAMES.index("Pitch")])
    t_df = sim["TimeUS"]/1e6
    keep = (t_df >= t_truth[0] + .3) & (t_df <= t_truth[-1] - .3) & np.isfinite(sim["Roll"])
    if np.count_nonzero(keep) < 100 or np.any(np.diff(sim["TimeUS"]) < 0):
        return {**base, "status": "unverified", "reason": "too little overlap or a non-monotonic clock", "lag_s": 0.}
    best = None
    for lag in np.arange(-.25, .2501, .0025):
        r = np.interp(t_df[keep] + lag, t_truth, roll) - sim["Roll"][keep]
        p = np.interp(t_df[keep] + lag, t_truth, pitch) - sim["Pitch"][keep]
        rms = float(np.sqrt(np.mean(np.concatenate([r, p])**2)))
        if best is None or rms < best[1]:
            best = (float(lag), rms)
    lag, rms = best
    verified = rms <= .5 and abs(lag) < .2
    return {**base, "status": "verified" if verified else "unverified", "lag_s": round(lag, 4), "rms_deg": round(rms, 4),
            "samples": int(np.count_nonzero(keep)),
            "reason": None if verified else f"SIM and FDM attitude differ by {rms:.2f}° RMS at the best lag"}


# ---------------------------------------------------------------------------------- queries

def _gap_threshold(times):
    if len(times) < 3:
        return math.inf
    dt = np.diff(times)
    dt = dt[dt > 0]
    if not len(dt):
        return math.inf
    median = float(np.median(dt))
    return max(3*median, median + 1e-4)


def reduce_series(t, y, left, right, width, *, step=False):
    """Peak-preserving reduction to about two points per pixel; gaps become ``None`` breaks.

    Every pixel column keeps its minimum and maximum sample (in time order) so peaks survive; no
    value is interpolated or invented. NaN samples and time gaps longer than three median sample
    intervals break the line. ``step`` signals keep only their change points.
    """
    t, y = np.asarray(t, dtype=np.float64), np.asarray(y, dtype=np.float64)
    if not len(t) or right <= left:
        return {"t": [], "y": [], "native": 0}
    i0 = max(0, int(np.searchsorted(t, left, "left")) - 1)
    i1 = min(len(t), int(np.searchsorted(t, right, "right")) + 1)
    tt, yy = t[i0:i1], y[i0:i1]
    gap = _gap_threshold(t)
    native = int(np.count_nonzero((tt >= left) & (tt <= right)))
    if step:
        keep = np.ones(len(yy), bool)
        keep[1:] = (yy[1:] != yy[:-1]) & ~(np.isnan(yy[1:]) & np.isnan(yy[:-1]))
        keep[-1] = True
        idx = np.flatnonzero(keep)
    elif len(tt) <= 2*width:
        idx = np.arange(len(tt))
    else:
        valid = np.flatnonzero(np.isfinite(yy))
        bucket = np.clip(((tt[valid] - left)/(right - left)*width).astype(np.int64), -1, width)
        order = np.lexsort((yy[valid], bucket))
        b_sorted = bucket[order]
        firsts = np.flatnonzero(np.r_[True, b_sorted[1:] != b_sorted[:-1]])
        lasts = np.r_[firsts[1:] - 1, len(order) - 1]
        picks = np.unique(np.concatenate([valid[order[firsts]], valid[order[lasts]]]))
        nan_idx = np.flatnonzero(~np.isfinite(yy))
        idx = np.unique(np.concatenate([picks, nan_idx[:4*width]]))
    ts, ys = tt[idx], yy[idx]
    breaks = np.zeros(len(idx), bool)
    if len(idx) > 1:
        # A break wherever the raw samples from one kept point to the next contain a time gap
        # (judged on native spacing, never on the reduced spacing) or a NaN sample.
        gap_after = np.cumsum(np.r_[0, np.diff(tt) > gap])          # gaps before each raw index
        nan_before = np.cumsum(np.r_[0, ~np.isfinite(yy)])          # NaNs before each raw index
        p, q = idx[:-1], idx[1:]
        breaks[1:] = ((gap_after[q] - gap_after[p]) > 0) | ((nan_before[q] - nan_before[p + 1]) > 0)
    out_t, out_y = [], []
    for k in range(len(idx)):
        if breaks[k] and out_t:
            out_t.append(None)
            out_y.append(None)
        if math.isfinite(ys[k]):
            out_t.append(round(float(ts[k]), 6))
            out_y.append(float(ys[k]))
    return {"t": out_t, "y": out_y, "native": native, "gap_s": None if math.isinf(gap) else gap}


def nearest(t, y, at, *, tolerance=None):
    """Nearest native sample to ``at`` within ``tolerance`` (default 1.5 median intervals), else None."""
    t = np.asarray(t)
    if not len(t):
        return None
    j = int(np.searchsorted(t, at))
    candidates = [k for k in (j-1, j) if 0 <= k < len(t)]
    k = min(candidates, key=lambda k: abs(t[k] - at))
    if tolerance is None:
        gap = _gap_threshold(t)
        tolerance = math.inf if math.isinf(gap) else gap/2
    if abs(t[k] - at) > tolerance or not math.isfinite(y[k]):
        return None
    return {"index": k, "time_s": float(t[k]), "value": float(y[k])}


def interval_stats(t, y, a, b, kind="value"):
    """Native-sample statistics over [min(a, b), max(a, b)] (inclusive), NaN excluded.

    Circular signals report a circular mean and no RMS; state signals report the number of changes
    and no mean or RMS. ``samples`` counts finite native samples; ``duplicates`` repeated times.
    """
    lo, hi = min(a, b), max(a, b)
    t, y = np.asarray(t), np.asarray(y)
    i0, i1 = int(np.searchsorted(t, lo, "left")), int(np.searchsorted(t, hi, "right"))
    window = y[i0:i1]
    finite = window[np.isfinite(window)]
    out = {"samples": int(len(finite)), "missing": int(len(window) - len(finite)),
           "duplicates": int(np.count_nonzero(np.diff(t[i0:i1]) == 0)), "min": None, "max": None, "mean": None,
           "rms": None, "changes": None, "kind": kind}
    if not len(finite):
        return out
    out["min"], out["max"] = float(finite.min()), float(finite.max())
    if kind == "circular":
        radians = np.radians(finite)
        out["mean"] = float(np.degrees(math.atan2(np.mean(np.sin(radians)), np.mean(np.cos(radians)))) % 360)
    elif kind == "state":
        out["changes"] = int(np.count_nonzero(np.diff(finite) != 0))
    else:
        out["mean"] = float(np.mean(finite))
        out["rms"] = float(np.sqrt(np.mean(finite*finite)))
    return out


class _LRU:
    def __init__(self, limit_bytes):
        self.limit, self.items, self.size, self.lock = limit_bytes, OrderedDict(), 0, threading.Lock()

    def get(self, key, make, size_of):
        with self.lock:
            if key in self.items:
                self.items.move_to_end(key)
                return self.items[key]
        value = make()
        size = size_of(value)
        with self.lock:
            if key not in self.items:
                self.items[key] = value
                self.size += size
                while self.size > self.limit and len(self.items) > 1:
                    _, old = self.items.popitem(last=False)
                    self.size -= size_of(old)
            return self.items[key]

    def drop(self, prefix):
        with self.lock:
            for key in [k for k in self.items if k[0] == prefix]:
                self.size -= _series_bytes(self.items.pop(key))


def _series_bytes(series):
    return sum(v.nbytes for v in series.values() if isinstance(v, np.ndarray))


# Decoded DataFlash message types are shared by all pages of the process and bounded in bytes.
SERIES_CACHE = _LRU(int(os.environ.get("FLIGHT_DECK_ANALYSIS_CACHE_MB", "48"))*1_000_000)


class RunAnalysis:
    """Read access to one indexed recording. Cheap to create: columns are memory-mapped."""

    def __init__(self, directory):
        self.directory = Path(directory).resolve()
        self.index_dir = self.directory / INDEX_DIR
        self.meta = json.loads((self.index_dir / "meta.json").read_text())
        self.t0 = self.meta["t0_s"]
        self._fdm = np.load(self.index_dir / "fdm.npy", mmap_mode="r")
        self._time = np.asarray(self._fdm[:, TIME_COLUMN]) - self.t0

    # ---------------------------------------------------------------- state
    @staticmethod
    def stage_ready(directory, stage):
        meta = _read_json(Path(directory) / INDEX_DIR / "meta.json")
        if not isinstance(meta, dict) or meta.get("version") != INDEX_VERSION:
            return False
        names = ["truth.jsonl", "telemetry.jsonl", "report.json", "events.json"]
        if stage == "dataflash":
            if "dataflash" not in meta:
                return False
            names += [f"logs/{p.name}" for p in _logs(directory)]
        current = _source_stamp(Path(directory), names)
        recorded = meta.get("source") or {}
        return all(recorded.get(k) == v for k, v in current.items())

    def overview(self):
        keys = ("samples", "t0_s", "time_origin", "outcome", "metrics", "flags", "modes", "requested_modes", "armed",
                "start_s", "end_s", "window", "sample_interval_s", "gaps", "backwards", "recording", "heartbeats",
                "bad_lines", "channels")
        out = {k: self.meta.get(k) for k in keys}
        out["outcome"] = recording_outcome(self.directory)       # read again: Stop may be recorded later
        return out

    # --------------------------------------------------------------- catalog
    def catalog(self):
        """Signals of this recording: FDM channels, then each DataFlash group (with alignment)."""
        groups = [{"source": "FDM", "group": "FDM", "fields": [{"name": c["name"], "unit": c["unit"], "kind": c["kind"],
                                                                 "origin": c["source"], "description": c["description"]}
                                                                for c in self.meta["channels"]], "count": self.meta["samples"]}]
        logs = (self.meta.get("dataflash") or {}).get("logs", [])
        for log in logs:
            if log.get("status") not in ("ok", "truncated"):
                continue
            prefix = "" if len(logs) == 1 else f"{log['file']}:"
            for group in log["catalog"]:
                groups.append({"source": "DataFlash", "group": prefix + group["group"], "log": log["number"],
                               "fields": [{**f, "origin": "ArduPilot DataFlash"} for f in group["fields"]],
                               "count": group["count"]})
        return {"groups": groups, "logs": [{k: log.get(k) for k in ("file", "status", "records", "skipped_bytes", "truncated",
                                                                       "time", "alignment", "error", "bytes")} for log in logs],
                "dataflash_indexed": "dataflash" in self.meta}

    def _log(self, number):
        return next(log for log in self.meta["dataflash"]["logs"] if log["number"] == number)

    def _parse_signal(self, signal):
        """'FDM.TAS' or '[file:]GROUP.Field' -> (source, group, field, log)."""
        group, _, field = signal.rpartition(".")
        if group == "FDM":
            if field not in FDM_NAMES:
                raise KeyError(signal)
            return "FDM", group, field, None
        logs = self.meta.get("dataflash", {}).get("logs", [])
        file, sep, bare = group.partition(":")
        if sep:
            log = next((l for l in logs if l["file"] == file), None)
        else:
            bare, log = group, (logs[0] if len(logs) == 1 else None)
        if log is None or log.get("status") not in ("ok", "truncated"):
            raise KeyError(signal)
        entry = next((g for g in log["catalog"] if g["group"] == bare), None)
        if entry is None or not any(f["name"] == field for f in entry["fields"]):
            raise KeyError(signal)
        return "DataFlash", entry, field, log

    def series(self, signal):
        """Native samples of one signal: ``{"t": analysis seconds, "y", "unit", "kind", "origin",
        "source_t", "source_unit", "aligned"}``. DataFlash types are decoded on demand and cached."""
        source, group, field, log = self._parse_signal(signal)
        if source == "FDM":
            column = FDM_NAMES.index(field)
            channel = FDM_CHANNELS[column]
            return {"t": self._time, "y": np.asarray(self._fdm[:, column]), "unit": channel[1], "kind": channel[3],
                    "origin": channel[2], "source_t": np.asarray(self._fdm[:, TIME_COLUMN]), "source_unit": "s (simulation)",
                    "aligned": True}
        decoded = self._decode(log, group)
        spec = next(f for f in group["fields"] if f["name"] == field)
        alignment = log["alignment"]
        lag = alignment.get("lag_s") or 0.
        t = decoded["TimeUS"]/1e6 + lag - self.t0
        return {"t": t, "y": decoded[field], "unit": spec["unit"], "kind": spec["kind"], "origin": "ArduPilot DataFlash",
                "source_t": decoded["TimeUS"], "source_unit": "µs (DataFlash TimeUS)",
                "aligned": alignment.get("status") == "verified", "mult": spec.get("mult")}

    def _decode(self, log, group):
        from . import dataflash
        key = (str(self.directory), log["number"], group["group"])

        def make():
            offsets = np.load(self.index_dir / f"df{log['number']}_offsets.npy", mmap_mode="r")
            spec = log["types"][str(group["type"])]
            index = {"types": {group["type"]: {"name": spec["name"], "format": spec["format"], "columns": spec["columns"],
                                               "length": spec["length"],
                                               "offsets": np.asarray(offsets[spec["start"]:spec["start"]+spec["count"]])}}}
            reader = dataflash.DataFlashLog(self.directory / "logs" / log["file"], index)
            try:
                values = reader.decode(group["type"])
            finally:
                reader.close()
            if group.get("instance_field"):
                keep = values[group["instance_field"]] == group["instance"]
                values = {k: v[keep] for k, v in values.items()}
            names = {f["name"] for f in group["fields"]} | {"TimeUS"}
            values = {k: np.ascontiguousarray(v) for k, v in values.items() if k in names}
            order = np.argsort(values["TimeUS"], kind="stable")   # keep native samples; order only if needed
            if np.any(np.diff(values["TimeUS"]) < 0):
                values = {k: v[order] for k, v in values.items()}
            return values
        return SERIES_CACHE.get(key, make, _series_bytes)

    # --------------------------------------------------------------- queries
    def plot(self, signals, left, right, width):
        width = int(max(50, min(4000, width)))
        out = {}
        for signal in signals:
            try:
                s = self.series(signal)
            except KeyError:
                out[signal] = {"missing": True}
                continue
            reduced = reduce_series(s["t"], s["y"], left, right, width, step=s["kind"] == "state")
            out[signal] = {**reduced, "unit": s["unit"], "kind": s["kind"], "origin": s["origin"], "aligned": s["aligned"]}
        return out

    def values_at(self, signals, at):
        out = {}
        for signal in signals:
            try:
                s = self.series(signal)
            except KeyError:
                out[signal] = None
                continue
            hit = nearest(s["t"], s["y"], at)
            if hit is not None:
                raw = s["source_t"][hit["index"]]
                hit["source_time"] = int(raw) if s["origin"] == "ArduPilot DataFlash" else float(raw)
                hit["source_unit"] = s["source_unit"]
                hit["unit"] = s["unit"]
                hit.pop("index")
            out[signal] = hit
        return out

    def stats(self, signals, a, b):
        out = {}
        for signal in signals:
            try:
                s = self.series(signal)
            except KeyError:
                out[signal] = None
                continue
            out[signal] = {**interval_stats(s["t"], s["y"], a, b, s["kind"]), "unit": s["unit"],
                           "a": self.values_at([signal], a)[signal], "b": self.values_at([signal], b)[signal]}
        return out

    def csv_lines(self, signals, a, b):
        """CSV text lines over [min(a, b), max(a, b)]: native samples, never the plot reduction.

        Values are written with Python's shortest round-trip float repr (exactly the stored
        float64; DataFlash integers stay exact). Columns: analysis time (s from t0), the source
        time in its own unit, signal, value, unit, source.
        """
        lo, hi = min(a, b), max(a, b)
        yield "analysis_time_s,source_time,source_time_unit,signal,value,unit,source\n"
        for signal in signals:
            try:
                s = self.series(signal)
            except KeyError:
                continue
            t, y, st = s["t"], s["y"], s["source_t"]
            i0, i1 = int(np.searchsorted(t, lo, "left")), int(np.searchsorted(t, hi, "right"))
            unit = s["unit"].replace(",", " ")
            for k in range(i0, i1):
                value = y[k]
                text = "" if not math.isfinite(value) else repr(float(value))
                source_time = int(st[k]) if s["origin"] == "ArduPilot DataFlash" else repr(float(st[k]))
                yield f"{float(t[k])!r},{source_time},{s['source_unit']},{signal},{text},{unit},{s['origin']}\n"

    def truth_row(self, at):
        """The recorded truth row nearest to analysis time ``at`` (exact line), with its offset."""
        times = self._time
        if not len(times):
            return None
        j = int(np.clip(np.searchsorted(times, at), 1, len(times)-1))
        k = j - 1 if abs(times[j-1] - at) <= abs(times[j] - at) else j
        offsets = np.load(self.index_dir / "fdm_offsets.npy", mmap_mode="r")
        stream = _open_text(self.directory / "truth.jsonl")
        if stream is None:
            return None
        with stream:
            stream.seek(int(offsets[k]))
            row = json.loads(stream.readline())
        return {"row": row, "time_s": float(times[k]), "offset_s": float(times[k] - at), "index": k}

    def mode_at(self, at):
        current = None
        for item in self.meta.get("modes", []):
            if item["time_s"] <= at:
                current = item
        return current


def build_stage(directory, stage):
    """Worker-process entry point: build ``stage`` (and ``fdm`` first when needed)."""
    if stage in ("fdm", "dataflash") and not RunAnalysis.stage_ready(directory, "fdm"):
        build_fdm_index(directory)
    if stage == "dataflash" and not RunAnalysis.stage_ready(directory, "dataflash"):
        build_dataflash_index(directory)
    return stage


# ------------------------------------------------------------------------------ worker process

_JOB_LOCK = threading.Lock()          # one index job at a time on the whole server
_JOBS = {}
_JOBS_LOCK = threading.Lock()


def _worker(directory, stage, result_path):
    try:
        build_stage(directory, stage)
        Path(result_path).write_text("ok")
    except BaseException as exc:                                    # reported to the page
        Path(result_path).write_text(f"error: {type(exc).__name__}: {exc}"[:400])


# The worker is a plain interpreter that loads only this module and dataflash.py (numpy, no GUI and
# no simulation packages): the spearhead package __init__ is bypassed with a namespace stub.
_WORKER_CODE = (
    "import sys, types\n"
    "package = types.ModuleType('spearhead'); package.__path__ = [sys.argv[1]]\n"
    "sys.modules['spearhead'] = package\n"
    "from spearhead.recording_analysis import _worker\n"
    "_worker(sys.argv[2], sys.argv[3], sys.argv[4])\n"
)


def ensure_stage(directory, stage, timeout_s=600):
    """Build ``stage`` for ``directory`` in a fresh worker process (blocking; call from a thread).

    One job runs at a time on the server; pages asking for the same recording share it. The worker
    exits afterwards, so its memory returns to the system. Raises RuntimeError with the reason.
    """
    import subprocess
    import sys
    import tempfile
    directory = str(Path(directory).resolve())
    if RunAnalysis.stage_ready(directory, stage):
        return
    key = (directory, stage)
    with _JOBS_LOCK:
        event = _JOBS.get(key)
        owner = event is None
        if owner:
            event = _JOBS[key] = threading.Event()
    if not owner:
        event.wait(timeout_s)
        if not RunAnalysis.stage_ready(directory, stage):
            raise RuntimeError("Indexing this recording did not finish")
        return
    try:
        with _JOB_LOCK:
            if RunAnalysis.stage_ready(directory, stage):
                return
            handle, result_path = tempfile.mkstemp(prefix="flight-deck-index-")
            os.close(handle)
            try:
                env = {**os.environ, "OPENBLAS_NUM_THREADS": "1", "PYTHONDONTWRITEBYTECODE": "1"}
                process = subprocess.Popen([sys.executable, "-c", _WORKER_CODE, str(Path(__file__).resolve().parent),
                                            directory, stage, result_path], env=env, stdin=subprocess.DEVNULL,
                                           stdout=subprocess.DEVNULL, stderr=subprocess.PIPE)
                try:
                    _, stderr = process.communicate(timeout=timeout_s)
                except subprocess.TimeoutExpired:
                    process.kill()
                    process.communicate()
                    raise RuntimeError("Indexing this recording took too long")
                result = Path(result_path).read_text()
            finally:
                os.unlink(result_path)
            if result != "ok":
                detail = result.removeprefix("error: ") or (stderr or b"").decode(errors="replace").strip()[-300:]
                raise RuntimeError(detail or f"indexing stopped (exit code {process.returncode})")
    finally:
        with _JOBS_LOCK:
            _JOBS.pop(key, None)
        event.set()
