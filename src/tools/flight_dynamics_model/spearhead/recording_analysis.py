"""Post-flight analysis of a completed SITL recording: bounded, lazy and owner-scoped by the caller.

A recording directory holds ``truth.jsonl`` (FDM truth at the physics rate), ``telemetry.jsonl``
(ArduPilot MAVLink as received), ``events.json``, ``report.json``, ``manifest.json`` and the
firmware's own DataFlash log under ``logs/``. Nothing here starts, stops or changes a flight.

Two index stages, each built once per recording in a worker process and stored next to the
recording (``analysis/v2``), so the server never keeps decoded JSON rows in memory and a second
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

Index validity: ``stamp.json`` records, per stage, the complete set of source files (name, size,
mtime and ctime in ns, inode) and the size of every artifact. A stage is ready only when both sets
match exactly, so an added, removed, renamed, replaced (even same-size, same-mtime) or
(de)compressed source, or a damaged artifact, triggers a rebuild. The DataFlash stage also records
``DATAFLASH_SCHEMA``; an index made by an older scanner is rebuilt (that stage only). Builds write into a fresh
directory and replace the index in one rename; every build has its own id, which keys the caches.

DataFlash units: see ``spearhead.dataflash`` (values in the FMTU base unit, converted once; the
stored value is exported next to it). Clock: a log's TimeUS is shifted onto the FDM clock only when
``_alignment`` verifies a unique lag; otherwise the log keeps its own labelled time base and is
never overlaid with, or linked to, another time base.

Intervals are inclusive at 1 ns resolution (``BOUNDARY_S``): analysis times are differences of two
clocks and carry about 1e-11 s of float noise, so a sample within half a nanosecond of a boundary
is on it. Native spacing is 1 µs (DataFlash) or more, so no sample outside is admitted.
"""

from __future__ import annotations

import gzip
import json
import math
import os
import re
import shutil
import sys
import threading
import time
import uuid
from collections import OrderedDict
from pathlib import Path

import numpy as np

# v2: DataFlash values in base units, per-log clock policy with candidate/applied lag, source-set stamps.
# v3: equivalent airspeed and air density channels.
INDEX_VERSION = 3
# Version of what the DataFlash stage records, checked on its own so that a change there rebuilds
# only that stage (the FDM stage is kept). An index without it predates schema 2.
# 2: the scan reports an incomplete final record exactly (also one cut inside its header) and
#    describes it (``tail``); clock rejections carry ``reason_kind``.
DATAFLASH_SCHEMA = 2
INDEX_DIR = Path("analysis") / f"v{INDEX_VERSION}"
BOUNDARY_S = 5e-10                 # half of the 1 ns interval resolution
FDM_SOURCES = ("truth.jsonl", "telemetry.jsonl", "report.json", "events.json", "manifest.json")


class AnalysisError(Exception):
    """A failure whose message is safe to show to any visitor (no paths, no internals)."""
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
    ("EAS", "m/s", "FDM truth", "value", "equivalent airspeed at the recorded air density (empty in older recordings)"),
    ("Air density", "kg/m³", "FDM truth", "value", "density at the aircraft (empty in older recordings)"),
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


def _file_stamp(path):
    st = path.stat()
    return [st.st_size, st.st_mtime_ns, st.st_ctime_ns, st.st_ino]


def _source_set(directory, stage):
    """The complete source set of a stage: {relative name: [size, mtime_ns, ctime_ns, inode]}.

    ``fdm``: the recording's truth, telemetry (plain or .gz), report, events and manifest.
    ``dataflash``: every ``logs/*.BIN`` and ``logs/*.BIN.gz``. Comparing whole sets detects added,
    removed, renamed and replaced files; ctime and inode change even when size and mtime are kept.
    """
    directory = Path(directory)
    stamp = {}
    if stage == "fdm":
        for name in FDM_SOURCES:
            for candidate in (directory / name, directory / (name + ".gz")):
                if candidate.is_file():
                    stamp[candidate.name] = _file_stamp(candidate)
    else:
        logs = directory / "logs"
        if logs.is_dir():
            for path in sorted(list(logs.glob("*.BIN")) + list(logs.glob("*.BIN.gz"))):
                if path.is_file():
                    stamp["logs/" + path.name] = _file_stamp(path)
    return stamp


def _artifact_sizes(index_dir, names):
    return {name: (index_dir / name).stat().st_size for name in names}


def _write_json(path, data):
    tmp = path.with_name(path.name + ".tmp")
    tmp.write_text(json.dumps(data))
    os.replace(tmp, path)


def _new_build(directory):
    """A fresh, private build directory next to the index (published with ``_publish``)."""
    base = Path(directory) / "analysis"
    base.mkdir(exist_ok=True)
    build = base / f".build-{uuid.uuid4().hex}"
    build.mkdir()
    return build


def _publish(directory, build):
    """Replace the index with ``build`` (rename) and remove older versions and leftovers."""
    base = Path(directory) / "analysis"
    final = Path(directory) / INDEX_DIR
    old = None
    if final.exists():
        old = base / f".old-{uuid.uuid4().hex}"
        os.rename(final, old)          # readers holding memory maps keep their (unlinked) files
    os.rename(build, final)
    if old is not None:
        shutil.rmtree(old, ignore_errors=True)
    for item in base.iterdir():
        stale_version = re.fullmatch(r"v\d+", item.name) and item.name != final.name
        leftover = item.name.startswith((".build-", ".old-")) and item != build and time.time() - item.stat().st_mtime > 3600
        if item.is_dir() and (stale_version or leftover):
            shutil.rmtree(item, ignore_errors=True)


def invalidate(directory):
    """Forget the index (it is rebuilt on the next look), e.g. after a damaged artifact was found."""
    try:
        (Path(directory) / INDEX_DIR / "stamp.json").unlink()
    except FileNotFoundError:
        pass


def _finite(value):
    return isinstance(value, (int, float)) and not isinstance(value, bool) and math.isfinite(value)


def _num(value):
    return float(value) if _finite(value) else math.nan


def _read_json(path):
    try:
        return json.loads(Path(path).read_text())
    except (OSError, ValueError):
        return None


def integrity_outcome(report):
    """The runner's timing assessment for the page: state, one line, and whether the result is unreliable."""
    from .sitl.integrity import qualification, recorded, timing_text
    return {"state": recorded(report)["state"], "text": timing_text(report), "qualification": qualification(report)}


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
                "passed": None, "checks": {}, "errors": [], "warnings": [], "timeline": [], "acceptance": None, "ended": ended,
                "integrity": integrity_outcome(None)}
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
    warnings, timeline = _flight_warnings(directory, report, events)
    if stopped:
        status, label = "stopped", "Stopped by user"
    elif report.get("test_kind") == "interactive_session" and passed is True:
        status, label = "completed", "Completed · interactive"
    elif passed is True:
        status, label = "passed", "Passed · with warnings" if warnings else "Passed"
    elif errors:
        status, label = "failed", "Failed · " + errors[0][:140]
    elif passed is False:
        status, label = "not_passed", "Not passed"
    else:
        status, label = "incomplete", "Incomplete · no verdict"
    integrity = integrity_outcome(report)
    if integrity["state"] == "timing_compromised":
        label += " · timing compromised"
    return {"status": status, "label": label, "passed": passed if isinstance(passed, bool) else None,
            "checks": checks, "errors": errors, "acceptance": report.get("acceptance"),
            "warnings": warnings, "timeline": timeline, "integrity": integrity,
            "test_kind": report.get("test_kind"), "ended": ended,
            "release_at_s": report.get("release_at_s") if _finite(report.get("release_at_s")) else None}


def _flight_warnings(directory, report, events):
    """What else happened in the flight: (warnings, timeline), from the runner's flight record.

    Reports from before that record get the facts their own files state, and no reconstruction.
    """
    record = report.get("flight_record")
    if isinstance(record, dict):
        timeline = [{"time_s": row["time_s"], "event": str(row["event"])} for row in record.get("timeline") or []
                    if isinstance(row, dict) and _finite(row.get("time_s")) and row.get("event")]
        return [str(text) for text in record.get("warnings") or []], timeline
    warnings = []
    release = report.get("release_at_s")
    for event in events if isinstance(events, list) else []:
        if isinstance(event, dict) and str(event.get("text", "")).startswith("Transition failed"):
            when = f" at {event['time_s']-release:.1f} s" if _finite(event.get("time_s")) and _finite(release) else ""
            warnings.append(f"Firmware message{when}: {event['text']}.")
    failure = (_read_json(directory / "manifest.json") or {}).get("failure")
    if isinstance(failure, dict) and failure.get("kind") and _finite(failure.get("start_s")):
        from .sitl.flight_record import failure_label
        warnings.append(f"Failure set for {failure['start_s']:g} s: {failure_label(failure['kind'])}. "
                        "This older report does not relate it to the accepted interval.")
    loss = report.get("altitude_loss_m")
    if report.get("passed") is True and _finite(loss) and loss >= 10:
        warnings.append(f"The aircraft went {loss:.0f} m below its starting altitude.")
    return warnings, []


# ---------------------------------------------------------------------------------- stage: fdm

def _recording_info(directory, outcome):
    manifest = _read_json(Path(directory) / "manifest.json") or {}
    aircraft = manifest.get("aircraft") if isinstance(manifest.get("aircraft"), dict) else {}
    config = manifest.get("config") or {}
    return {"aircraft": aircraft.get("label") or aircraft.get("id"), "scenario": config.get("scenario") or outcome.get("test_kind"),
            "firmware": config.get("firmware"), "physics_rate_hz": config.get("physics_rate_hz"), "air": _recorded_air(manifest),
            "wind": _recorded_wind(manifest)}


def _recorded_wind(manifest):
    """The set wind in words with its onset; a recording without one had the wind step in at release."""
    wind = manifest.get("wind")
    if not isinstance(wind, dict) or not _finite(wind.get("speed_m_s")):
        return None
    onset = "from the start" if wind.get("onset") == "air_start" else "stepping in at release"
    parts = [f"{wind['speed_m_s']:g} m/s from {wind.get('from_deg', 0):g}° {onset}"] if wind["speed_m_s"] else []
    return "Wind "+" + ".join([*parts, *(["gust"] if wind.get("gusts") else [])]) if parts or wind.get("gusts") else None


def _recorded_air(manifest):
    """The airfield of a recording in words, or ``None``; nothing is assumed for older recordings."""
    record = manifest.get("atmosphere") if isinstance(manifest.get("atmosphere"), dict) else {}
    field = record.get("airfield") if isinstance(record.get("airfield"), dict) else {}
    elevation, temperature = record.get("elevation_m"), field.get("temperature_c")
    if not (_finite(elevation) and _finite(temperature)):
        return None
    return f"{elevation:g} m AMSL, {temperature:.1f} °C".replace("-", "−")


def recording_summary(directory):
    """What the page can show before any index exists: the recorded outcome and the recording's
    identity, read from report.json, the session file and manifest.json (small files, no parsing
    of the flight record)."""
    outcome = recording_outcome(directory)
    return {"outcome": outcome, "recording": _recording_info(directory, outcome)}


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
    out[31], out[32] = _num(row.get("equivalent_airspeed_m_s")), _num(row.get("air_density_kg_m3"))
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
    sources = _source_set(directory, "fdm")          # taken first: a later change makes it stale
    out = _new_build(directory)
    try:
        return _build_fdm(directory, out, sources, array)
    except BaseException:
        shutil.rmtree(out, ignore_errors=True)
        raise


def _build_fdm(directory, out, sources, array):
    started = time.monotonic()
    columns = [array("d") for _ in range(len(FDM_CHANNELS) + 1)]
    offsets, holds = array("Q"), array("b")
    position_ned = array("d")            # truth position, only for clock alignment (fdm_ned.npy)
    truth = _open_text(directory / "truth.jsonl")
    if truth is None:
        raise AnalysisError("This recording has no FDM truth record.")
    position = 0
    bad_lines = 0
    first_free = None
    plain = directory / "truth.jsonl"
    total = plain.stat().st_size if plain.is_file() else None         # unknown for a compressed record
    _progress("truth", 0, total, force=True)
    with truth:
        for line in truth:
            start, position = position, position + len(line)
            if len(offsets) % 4096 == 0:
                _progress("truth", position, total)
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
            state = row.get("state") or ()
            ned = state[:3] if len(state) >= 3 and all(_finite(v) for v in state[:3]) else (math.nan,)*3
            position_ned.extend(float(v) for v in ned)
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
    np.save(out / "fdm_ned.npy", np.frombuffer(position_ned, dtype=np.float64).reshape(-1, 3))
    del position_ned
    hold_mask = np.frombuffer(holds, dtype=np.int8).astype(bool)
    _progress("telemetry", force=True)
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
    meta = {"version": INDEX_VERSION, "stage": "fdm", "build_id": uuid.uuid4().hex,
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
    meta["recording"] = _recording_info(directory, outcome)
    del data
    _write_json(out / "meta.json", meta)
    artifacts = ["fdm.npy", "fdm_offsets.npy", "fdm_ned.npy", "meta.json"]
    _write_json(out / "stamp.json", {"version": INDEX_VERSION, "build_id": meta["build_id"], "fdm": sources,
                                     "fdm_artifacts": _artifact_sizes(out, artifacts)})
    _publish(directory, out)
    return meta["build_id"]


# ------------------------------------------------------------------------------ stage: dataflash

def _logs(directory):
    return sorted((Path(directory) / "logs").glob("*.BIN"))


def _safe_log_error(exc):
    """Visitor-safe reason for an unreadable log (the details go to the server log)."""
    if isinstance(exc, ValueError) and str(exc) in ("not a DataFlash log",):
        return "not a DataFlash log"
    print(f"Flight Deck analysis: DataFlash log unreadable: {exc!r}", file=sys.stderr, flush=True)
    return "could not be read"


def build_dataflash_index(directory):
    """Stage ``dataflash``: scan every .BIN once; offsets, catalog and clock alignment.

    Runs in a worker process. Several logs are indexed separately (a firmware restart writes a new
    file); a corrupt or empty log is reported, not guessed around. The FDM artifacts are linked
    into the new build, so the published index is always one consistent set.
    """
    directory = Path(directory)
    current = Path(directory) / INDEX_DIR
    stamp = _read_json(current / "stamp.json")
    meta = _read_json(current / "meta.json")
    if not isinstance(stamp, dict) or not isinstance(meta, dict):
        raise AnalysisError("The FDM index is missing; open the recording again.")
    sources = _source_set(directory, "dataflash")
    out = _new_build(directory)
    try:
        for name in stamp.get("fdm_artifacts", {}):
            if name in ("meta.json",):
                continue
            try:
                os.link(current / name, out / name)
            except OSError:
                shutil.copy2(current / name, out / name)
        _build_dataflash(directory, out, meta, sources)
        stamp["dataflash"] = sources
        stamp["dataflash_schema"] = DATAFLASH_SCHEMA
        stamp["dataflash_artifacts"] = _artifact_sizes(out, [f"df{log['number']}_offsets.npy" for log in meta["dataflash"]["logs"]
                                                             if log.get("status") in ("ok", "truncated")])
        _write_json(out / "meta.json", meta)
        stamp["fdm_artifacts"]["meta.json"] = (out / "meta.json").stat().st_size
        stamp["build_id"] = meta["build_id"]
        _write_json(out / "stamp.json", stamp)
        _publish(directory, out)
    except BaseException:
        shutil.rmtree(out, ignore_errors=True)
        raise
    return meta["build_id"]


def _build_dataflash(directory, out, meta, sources):
    from . import dataflash
    meta["build_id"] = uuid.uuid4().hex                 # new build: caches keyed by the old id expire
    fdm = np.load(out / "fdm.npy", mmap_mode="r")
    ned = np.load(out / "fdm_ned.npy", mmap_mode="r")
    truth = {"t": np.asarray(fdm[:, TIME_COLUMN]), "roll": np.asarray(fdm[:, FDM_NAMES.index("Roll")]),
             "pitch": np.asarray(fdm[:, FDM_NAMES.index("Pitch")]), "yaw": np.asarray(fdm[:, FDM_NAMES.index("Heading")]),
             "north": np.asarray(ned[:, 0]), "east": np.asarray(ned[:, 1]), "down": np.asarray(ned[:, 2])}
    logs = []
    number = 0
    total = sum(size for name, (size, *_) in sources.items() if not name.endswith(".gz"))
    done = 0
    _progress("dataflash", 0, total, force=True)
    for name in sources:
        path = directory / name
        entry = {"file": path.name, "number": number, "bytes": sources[name][0]}
        number += 1
        if path.name.endswith(".gz"):
            logs.append({**entry, "status": "unsupported", "error": "compressed log; not read"})
            continue
        try:
            scanned = dataflash.scan_log(path, progress=lambda position, base=done: _progress("dataflash", base + position, total))
            done += entry["bytes"]
        except (OSError, ValueError) as exc:
            logs.append({**entry, "status": "unreadable", "error": _safe_log_error(exc)})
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
        np.save(out / f"df{entry['number']}_offsets.npy", np.concatenate(offsets) if offsets else np.zeros(0, np.uint64))
        reader = dataflash.DataFlashLog(path, scanned)
        time_info = _time_checks(reader, scanned)
        kind = reader.type_id("SIM")
        sim = reader.decode(kind) if kind is not None else None
        reader.close()
        alignment = alignment_for(sim, truth, time_info, start_s=meta["t0_s"])
        logs.append({**entry, "status": "truncated" if scanned["truncated"] else "ok", "records": scanned["records"],
                     "skipped_bytes": scanned["skipped_bytes"], "truncated": scanned["truncated"], "tail": scanned.get("tail"),
                     "types": table, "catalog": catalog, "time": time_info, "alignment": alignment,
                     "time_base": "fdm" if alignment["status"] == "verified" else f"log:{path.name}"})
    meta["dataflash"] = {"logs": logs}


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


# Clock alignment of one DataFlash log with FDM truth. SITL's SIM message is the simulator state as
# the firmware received it (attitude, heading, position), so it is the same motion as FDM truth on
# the log's clock. Thresholds are evidence requirements; they never adjust a result.
ALIGN = {"search_s": .25, "step_s": .0025, "accept_s": .2, "min_samples": 100, "min_overlap_s": 10.,
         "max_sim_gap_s": 1., "max_attitude_rms_deg": .5, "probe_s": .05, "informative_ratio": 5., "agree_steps": 2}
# Channel: (SIM fields, truth key, floor of the residual (resolution of SIM), unit). Positions are
# compared after removing their mean (the frames' origins differ); yaw as a wrapped difference.
ALIGN_CHANNELS = (("roll", "deg", .005), ("pitch", "deg", .005), ("yaw", "deg", .005),
                  ("north", "m", .02), ("east", "m", .02), ("down", "m", .02))
ALIGN_METHOD = ("SIM attitude, heading and position against FDM truth over candidate lags ±0.25 s (2.5 ms steps); "
                "verified only with enough overlap, at least one channel whose match changes clearly with the lag, "
                "channels agreeing on one sharp, unique lag within ±0.2 s, and SIM attitude within 0.5° RMS of truth")


def _sim_channels(sim):
    """SIM fields -> alignment channels (degrees, metres), whichever the log has."""
    out = {}
    for key, field in (("roll", "Roll"), ("pitch", "Pitch"), ("yaw", "Yaw")):
        if field in sim:
            out[key] = np.asarray(sim[field], dtype=np.float64)
    if "Lat" in sim and "Lng" in sim:
        lat, lng = np.asarray(sim["Lat"], np.float64), np.asarray(sim["Lng"], np.float64)
        ref = float(np.nanmedian(lat)) if len(lat) else 0.
        out["north"] = np.radians(lat - ref) * 6378137.
        out["east"] = np.radians(lng - float(np.nanmedian(lng) if len(lng) else 0.)) * 6378137. * math.cos(math.radians(ref))
    if "Alt" in sim:
        out["down"] = -np.asarray(sim["Alt"], np.float64)
    return out


def _unwrap_deg(values):
    values = np.asarray(values, dtype=np.float64)
    good = np.isfinite(values)
    out = np.full(len(values), np.nan)
    out[good] = np.degrees(np.unwrap(np.radians(values[good])))
    return out


def alignment_for(sim, truth, time_info=None, start_s=None):
    """Clock policy for one log. ``sim``: decoded SIM (pymavlink values) or None; ``truth``:
    {"t": simulation s, "roll", "pitch", "yaw": degrees, optionally "north", "east", "down": m}.
    ``start_s``: simulation time from which truth is free flight (t0); the startup hold, where the
    aircraft is placed rather than flown, is not used as evidence.

    Returns ``{"status": "verified" | "unverified", "reason", "candidate_lag_s", "applied_lag_s",
    "attitude_rms_deg", "channels": {name: {"lag_s", "rms", "contrast", "informative"}}, "samples",
    "overlap_s", "method"}``. ``candidate_lag_s`` is the best lag found (None when none could be
    evaluated); ``applied_lag_s`` is what shifts the log's timestamps: the candidate when verified,
    otherwise exactly 0.0, and the log then keeps its own time base.

    A low residual alone is no evidence: a channel that barely moves matches at every lag. A
    channel is informative only if moving 50 ms off its best lag raises its residual by at least
    five times the residual (or SIM's resolution). Verification needs one informative channel,
    agreement of all informative channels within 5 ms, and no second minimum of their combined
    curve that matches almost as well.
    """
    c = ALIGN
    out = {"status": "unverified", "reason": None, "candidate_lag_s": None, "applied_lag_s": 0., "attitude_rms_deg": None,
           "channels": {}, "samples": 0, "overlap_s": 0., "method": ALIGN_METHOD}

    def reject(reason, kind=None):
        out["reason"] = reason
        if kind is not None:
            out["reason_kind"] = kind       # lets the page explain an expected limitation
        return out
    if sim is None or "TimeUS" not in sim:
        return reject("no SIM message in this log")
    channels = _sim_channels(sim)
    if "roll" not in channels or "pitch" not in channels:
        return reject("no SIM attitude in this log")
    if time_info and time_info.get("backwards_steps"):
        return reject(f"clock restart or reordering in this log ({time_info['backwards_steps']} backward steps)")
    us = np.asarray(sim["TimeUS"], dtype=np.int64)
    if len(us) < c["min_samples"]:
        return reject(f"SIM has too few samples ({len(us)})")
    steps = np.diff(us)
    if np.any(steps <= 0):
        return reject("SIM timestamps are not strictly increasing (clock discontinuity)")
    if steps.max() > c["max_sim_gap_s"] * 1e6:
        return reject(f"gap of {steps.max()/1e6:.2f} s in SIM timestamps (clock discontinuity)")
    t_df = us / 1e6
    tt = np.asarray(truth["t"], dtype=np.float64)
    if len(tt) < 2 or np.any(np.diff(tt) <= 0):
        return reject("FDM truth time is not strictly increasing")
    margin = c["search_s"] + .05
    first = max(tt[0], start_s if start_s is not None and math.isfinite(start_s) else tt[0])
    keep = (t_df >= first + margin) & (t_df <= tt[-1] - margin)
    for key in ("roll", "pitch"):
        keep &= np.isfinite(channels[key])
    out["samples"] = int(np.count_nonzero(keep))
    out["overlap_s"] = float(t_df[keep][-1] - t_df[keep][0]) if out["samples"] > 1 else 0.
    if out["samples"] < c["min_samples"] or out["overlap_s"] < c["min_overlap_s"]:
        return reject(f"insufficient overlap with FDM truth ({out['samples']} samples over {out['overlap_s']:.1f} s)")
    ts = t_df[keep]
    lags = np.round(np.arange(-c["search_s"], c["search_s"] + c["step_s"]/2, c["step_s"]), 6)
    probe = int(round(c["probe_s"] / c["step_s"]))
    curves, info = {}, {}
    for key, unit, floor in ALIGN_CHANNELS:
        if key not in channels or key not in truth:
            continue
        simv = channels[key][keep]
        reference = np.asarray(truth[key], dtype=np.float64)
        if key == "yaw":                       # headings wrap at 360: compare continuous angles
            simv, reference = _unwrap_deg(simv), _unwrap_deg(reference)
        if not np.all(np.isfinite(simv)) or not np.any(np.isfinite(reference)):
            continue
        curve = np.empty(len(lags))
        for k, lag in enumerate(lags):
            r = np.interp(ts + lag, tt, reference) - simv
            if key == "yaw":
                r = (r + 180.) % 360. - 180.
            if key in ("yaw", "north", "east", "down"):          # unwrap offsets and frame origins
                r = r - np.mean(r)
            curve[k] = math.sqrt(float(np.mean(r*r)))
        if not np.all(np.isfinite(curve)):
            continue
        best = int(np.argmin(curve))
        sides = [curve[j] for j in (best - probe, best + probe) if 0 <= j < len(curve)]
        contrast = float(min(sides) - curve[best]) if sides else 0.
        level = max(float(curve[best]), floor)
        informative = contrast >= c["informative_ratio"] * level
        curves[key] = (curve, level)
        info[key] = {"lag_s": round(float(lags[best]), 4), "rms": round(float(curve[best]), 5), "unit": unit,
                     "contrast": round(contrast, 5), "informative": bool(informative)}
    out["channels"] = info
    attitude = [np.interp(ts, tt, truth[k]) - channels[k][keep] for k in ("roll", "pitch")]
    informative = [k for k in info if info[k]["informative"]]
    if not informative:
        return reject("insufficient excitation: no SIM channel changes enough with the lag to identify it",
                      "insufficient_motion")
    picks = sorted(info[k]["lag_s"] for k in informative)
    if picks[-1] - picks[0] > c["agree_steps"] * c["step_s"] + 1e-9:
        return reject("ambiguous: channels disagree on the lag ("
                      + ", ".join(f"{k} {info[k]['lag_s']*1000:+.1f} ms" for k in informative) + ")")
    combined = sum(curves[k][0] / curves[k][1] for k in informative) / len(informative)
    best = int(np.argmin(combined))
    lag = float(lags[best])
    out["candidate_lag_s"] = round(lag, 4)
    attitude = [np.interp(ts + lag, tt, truth[k]) - channels[k][keep] for k in ("roll", "pitch")]
    out["attitude_rms_deg"] = round(math.sqrt(float(np.mean(np.concatenate(attitude)**2))), 4)
    sides = [combined[j] for j in (best - probe, best + probe) if 0 <= j < len(combined)]
    contrast = float(min(sides) - combined[best]) if sides else 0.
    interior = (combined[1:-1] <= combined[:-2]) & (combined[1:-1] <= combined[2:])
    for j in np.flatnonzero(interior) + 1:
        if abs(j - best) > probe and combined[j] <= combined[best] + .5 * contrast:
            return reject(f"ambiguous: another lag ({lags[j]*1000:+.0f} ms) matches almost as well")
    if abs(lag) >= c["search_s"] - c["step_s"]/2:
        return reject(f"best lag at the search limit ({lag*1000:+.0f} ms)")
    if out["attitude_rms_deg"] > c["max_attitude_rms_deg"]:
        return reject(f"SIM and FDM attitude differ by {out['attitude_rms_deg']:.2f}° RMS at the best lag")
    if abs(lag) > c["accept_s"]:
        return reject(f"best lag {lag*1000:+.0f} ms is outside the accepted ±{c['accept_s']*1000:.0f} ms")
    out["status"], out["applied_lag_s"] = "verified", round(lag, 4)
    return out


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
        if not len(valid):                    # nothing recorded here (e.g. no wind field): no points
            return {"t": [], "y": [], "native": native, "gap_s": None if math.isinf(gap) else gap}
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


def interval_indices(t, a, b):
    """Index range [i0, i1) of the samples in [min(a, b), max(a, b)], inclusive at 1 ns (BOUNDARY_S)."""
    lo, hi = min(a, b), max(a, b)
    return int(np.searchsorted(t, lo - BOUNDARY_S, "left")), int(np.searchsorted(t, hi + BOUNDARY_S, "right"))


def interval_stats(t, y, a, b, kind="value"):
    """Native-sample statistics over [min(a, b), max(a, b)] (inclusive at 1 ns), NaN excluded.

    Circular signals report a circular mean and no RMS; state signals report the number of changes
    and no mean or RMS. ``samples`` counts finite native samples; ``duplicates`` repeated times.
    """
    t, y = np.asarray(t), np.asarray(y)
    i0, i1 = interval_indices(t, a, b)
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
        if self.meta.get("version") != INDEX_VERSION:
            raise AnalysisError("The analysis index is from another version.")
        self.build_id = self.meta["build_id"]
        self.t0 = self.meta["t0_s"]
        self._fdm = np.load(self.index_dir / "fdm.npy", mmap_mode="r")
        if self._fdm.shape != (self.meta["samples"], TIME_COLUMN + 1):
            raise AnalysisError("The analysis index is damaged.")
        self._time = np.asarray(self._fdm[:, TIME_COLUMN]) - self.t0

    # ---------------------------------------------------------------- state
    @staticmethod
    def stage_ready(directory, stage):
        """True only if the stage's recorded source set equals the current one exactly and every
        artifact is present with its recorded size (``stamp.json``)."""
        index_dir = Path(directory) / INDEX_DIR
        stamp = _read_json(index_dir / "stamp.json")
        if not isinstance(stamp, dict) or stamp.get("version") != INDEX_VERSION:
            return False
        needed = ["fdm"] + (["dataflash"] if stage == "dataflash" else [])
        if stage == "dataflash" and stamp.get("dataflash_schema") != DATAFLASH_SCHEMA:
            return False                       # made by an older scanner: rebuilt, never reused
        try:
            for name in needed:
                if name not in stamp or stamp[name] != _source_set(directory, name):
                    return False
                for artifact, size in (stamp.get(f"{name}_artifacts") or {}).items():
                    if (index_dir / artifact).stat().st_size != size:
                        return False
        except OSError:
            return False
        return True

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
        groups = [{"source": "FDM", "group": "FDM", "time_base": "fdm",
                   "fields": [{"name": c["name"], "unit": c["unit"], "kind": c["kind"], "origin": c["source"],
                               "description": c["description"], "overlay": "confirmed", "unit_status": "ok"}
                              for c in self.meta["channels"]], "count": self.meta["samples"]}]
        logs = (self.meta.get("dataflash") or {}).get("logs", [])
        for log in logs:
            if log.get("status") not in ("ok", "truncated"):
                continue
            prefix = "" if len(logs) == 1 else f"{log['file']}:"
            for group in log["catalog"]:
                groups.append({"source": "DataFlash", "group": prefix + group["group"], "log": log["file"],
                               "time_base": log["time_base"],
                               "fields": [{**f, "origin": "ArduPilot DataFlash"} for f in group["fields"]],
                               "count": group["count"]})
        return {"groups": groups, "logs": [{k: log.get(k) for k in ("file", "status", "records", "skipped_bytes", "truncated", "tail",
                                                                       "time", "alignment", "error", "bytes", "time_base")}
                                           for log in logs],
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
            y = np.asarray(self._fdm[:, column])
            return {"t": self._time, "y": y, "stored": y, "unit": channel[1], "stored_unit": channel[1], "conversion": "none",
                    "kind": channel[3], "origin": channel[2], "source_t": np.asarray(self._fdm[:, TIME_COLUMN]),
                    "source_unit": "s (simulation)", "time_base": "fdm", "aligned": True}
        from . import dataflash
        decoded = self._decode(log, group)
        spec = next(f for f in group["fields"] if f["name"] == field)
        alignment = log["alignment"]
        verified = alignment.get("status") == "verified"
        # Only a verified alignment moves timestamps; a rejected candidate never does.
        lag = float(alignment.get("applied_lag_s") or 0.) if verified else 0.
        t = decoded["TimeUS"]/1e6 + lag - self.t0
        stored = decoded[field]
        scale = spec.get("scale")
        conversion = f"×{scale:g} ({spec['pymavlink_unit']} → {spec['unit_raw']})" if scale else "none"
        if spec.get("unit_status") not in ("ok", "dimensionless"):
            conversion += f"; unit {spec['unit_status']}"
        return {"t": t, "y": dataflash.to_base(stored, scale), "stored": stored, "unit": spec["unit"],
                "stored_unit": spec.get("pymavlink_unit", ""), "conversion": conversion, "kind": spec["kind"],
                "origin": "ArduPilot DataFlash", "source_t": decoded["TimeUS"], "source_unit": "µs (DataFlash TimeUS)",
                "time_base": log["time_base"], "aligned": verified, "applied_lag_s": lag,
                "stored_integer": bool(spec.get("stored_integer"))}

    def _decode(self, log, group):
        from . import dataflash
        key = (str(self.directory), self.build_id, log["number"], group["group"])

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
            out[signal] = {**reduced, "unit": s["unit"], "kind": s["kind"], "origin": s["origin"], "aligned": s["aligned"],
                           "time_base": s["time_base"]}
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
            out[signal] = {**interval_stats(s["t"], s["y"], a, b, s["kind"]), "unit": s["unit"], "time_base": s["time_base"],
                           "a": self.values_at([signal], a)[signal], "b": self.values_at([signal], b)[signal]}
        return out

    def csv_lines(self, signals, a, b):
        """CSV text lines over [min(a, b), max(a, b)] (inclusive at 1 ns): native samples only.

        Columns: analysis time (s from t0, 1 ns resolution), its time base ("fdm", or "log:<file>"
        for a log whose clock is not verified against FDM time), the source time in its own unit
        (DataFlash TimeUS exact), signal, value in the analysis unit, unit, the stored value and
        unit (as pymavlink decodes it), the conversion between them, and the source. Floats use
        Python's shortest round-trip repr.
        """
        yield ("analysis_time_s,time_base,source_time,source_time_unit,signal,value,unit,stored_value,stored_unit,"
               "conversion,source\n")
        for signal in signals:
            try:
                s = self.series(signal)
            except KeyError:
                continue
            t, y, raw, st = s["t"], s["y"], s["stored"], s["source_t"]
            i0, i1 = interval_indices(t, a, b)
            unit, stored_unit = s["unit"].replace(",", " "), s["stored_unit"].replace(",", " ")
            conversion = s["conversion"].replace(",", ";")
            dataflash_source = s["origin"] == "ArduPilot DataFlash"
            for k in range(i0, i1):
                value, stored = y[k], raw[k]
                text = "" if not math.isfinite(value) else repr(float(value))
                stored_text = ("" if not math.isfinite(stored) else str(int(stored)) if s.get("stored_integer")
                               else repr(float(stored)))
                source_time = int(st[k]) if dataflash_source else repr(float(st[k]))
                yield (f"{float(t[k]):.9f},{s['time_base']},{source_time},{s['source_unit']},{signal},{text},{unit},"
                       f"{stored_text},{stored_unit},{conversion},{s['origin']}\n")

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

PRIORITY_UNAVAILABLE = "Flight Deck analysis: CPU priority unavailable"


def _lower_priority(niceness):
    """Lower this process's CPU priority if the system allows it (best effort).

    Some platforms have no ``os.nice`` and some sandboxes refuse it (EPERM). The job then runs at
    normal priority; one line naming the reason goes to stderr, which the queue reads to stop asking
    for later jobs. Only those two expected failures are absorbed; the build itself is untouched.
    """
    try:
        os.nice(niceness)
        return True
    except (AttributeError, OSError) as exc:
        print(f"{PRIORITY_UNAVAILABLE} ({type(exc).__name__}: {exc}); indexing at normal priority",
              file=sys.stderr, flush=True)
        return False


def _worker(directory, stage, result_path, progress_path=None, niceness=0):
    """Worker entry. The result file holds "ok" or a visitor-safe message; details go to stderr
    (the server log), never to the page. ``progress_path`` receives the measured progress (see
    ``_progress``); ``niceness`` lowers the worker's CPU priority (background preparation)."""
    import traceback
    global _PROGRESS_PATH
    _PROGRESS_PATH = progress_path
    if int(niceness):
        _lower_priority(int(niceness))
    try:
        build_stage(directory, stage)
        Path(result_path).write_text("ok")
    except AnalysisError as exc:
        Path(result_path).write_text(f"error: {exc}"[:300])
    except BaseException:
        traceback.print_exc(file=sys.stderr)
        Path(result_path).write_text("error: indexing this recording failed")


# The worker is a plain interpreter that loads only this module and dataflash.py (numpy, no GUI and
# no simulation packages): the spearhead package __init__ is bypassed with a namespace stub.
_WORKER_CODE = (
    "import sys, types\n"
    "package = types.ModuleType('spearhead'); package.__path__ = [sys.argv[1]]\n"
    "sys.modules['spearhead'] = package\n"
    "from spearhead.recording_analysis import _worker\n"
    "_worker(*sys.argv[2:])\n"
)

# Progress of the current worker's build: {"phase", "done", "total"} (bytes of measured work; total
# is None when it cannot be known, e.g. a compressed source). Written atomically, at most 5 per s.
_PROGRESS_PATH = None
_progress_last = 0.0


def _progress(phase, done=0, total=None, force=False):
    global _progress_last
    if _PROGRESS_PATH is None:
        return
    now = time.monotonic()
    if not force and now - _progress_last < .2:
        return
    _progress_last = now
    try:
        _write_json(Path(_PROGRESS_PATH), {"phase": phase, "done": int(done), "total": None if total is None else int(total)})
    except OSError:
        pass


class _Job:
    def __init__(self, directory, stage, background):
        self.directory, self.stage, self.background = directory, stage, background
        self.order = time.monotonic()           # queue order; a visitor's request resets it
        self.done = threading.Event()
        self.error = None                       # visitor-safe message when the job failed
        self.process = self.progress_path = self.started = None
        self.preempted = False


class _IndexQueue:
    """Index jobs of the whole server: one worker process at a time.

    A visitor's request runs before background preparation, which never delays a visitor by more
    than starting a worker: a running background job for another recording is stopped (its build is
    unpublished, so nothing is lost but its time) and queued again. Requests for the same
    recording and stage share one job. Every job ends (a worker is killed after ``timeout_s``), so
    no request waits indefinitely, and a failed job never blocks the ones behind it.
    """

    def __init__(self, timeout_s=600):
        self.timeout_s = timeout_s
        self.priority_unavailable = False       # set once a worker reports it cannot lower its priority
        self.cond = threading.Condition()
        self.jobs = {}                          # (directory, stage) -> queued or running job
        self.running = None
        self.thread = None

    def submit(self, directory, stage, background):
        with self.cond:
            job = self.jobs.get((directory, stage))
            if job is None:
                job = self.jobs[(directory, stage)] = _Job(directory, stage, background)
            elif job.background and not background:
                job.background, job.order = False, time.monotonic()
            running = self.running
            if (not background and running is not None and running is not job and running.background
                    and running.directory != directory):
                running.preempted = True            # a worker not started yet is never started
                if running.process is not None:
                    try:
                        running.process.kill()
                    except OSError:
                        pass
            if self.thread is None or not self.thread.is_alive():
                self.thread = threading.Thread(target=self._run, name="flight-deck-index", daemon=True)
                self.thread.start()
            self.cond.notify_all()
            return job

    def _next(self):
        queued = [j for j in self.jobs.values() if j is not self.running]
        if not queued:
            return None
        return min(queued, key=lambda j: (j.background, j.order))

    def status(self, directory, stage):
        """{"state": "queued", "ahead": n} | {"state": "running", "phase", "done", "total"} | None.
        ``ahead`` counts only jobs that will run first; it names no recording."""
        with self.cond:
            job = self.jobs.get((directory, stage))
            return None if job is None else self._status_of(job)

    def job_status(self, job):
        """The state of this job: as ``status``, or {"state": "done"} once it has ended."""
        with self.cond:
            return {"state": "done"} if job.done.is_set() else self._status_of(job)

    def _status_of(self, job):
        """Called with ``self.cond`` held."""
        if job is self.running:
            progress = _read_json(job.progress_path) if job.progress_path else None
            progress = progress if isinstance(progress, dict) else {"phase": "start", "done": 0, "total": None}
            return {"state": "running", **progress}
        key = (job.background, job.order)
        ahead = sum(1 for j in self.jobs.values() if j is not job and j is not self.running and (j.background, j.order) < key)
        running = self.running
        if running is not None and not (running.background and not job.background and running.directory != job.directory):
            ahead += 1
        return {"state": "queued", "ahead": ahead}

    def _run(self):
        while True:
            with self.cond:
                job = self._next()
                if job is None:
                    self.thread = None
                    return
                self.running, job.preempted = job, False
            try:
                self._build(job)
            except AnalysisError as exc:
                job.error = str(exc)
            except Exception as exc:                       # never stops the queue
                print(f"Flight Deck analysis queue: {exc!r}", file=sys.stderr, flush=True)
                job.error = "Indexing this recording failed."
            with self.cond:
                self.running = None
                if job.preempted and job.error is None and not RunAnalysis.stage_ready(job.directory, job.stage):
                    _discard_builds(job)                    # queued again; its partial build is removed
                    job.process = None
                else:
                    self.jobs.pop((job.directory, job.stage), None)
                    job.done.set()

    def _build(self, job):
        import subprocess
        import tempfile
        if RunAnalysis.stage_ready(job.directory, job.stage):
            return
        if not Path(job.directory).is_dir():
            raise AnalysisError("This recording is no longer available")
        handle, result_path = tempfile.mkstemp(prefix="flight-deck-index-")
        os.close(handle)
        handle, job.progress_path = tempfile.mkstemp(prefix="flight-deck-progress-")
        os.close(handle)
        os.unlink(job.progress_path)
        job.started = time.time()
        try:
            env = {**os.environ, "OPENBLAS_NUM_THREADS": "1", "PYTHONDONTWRITEBYTECODE": "1"}
            with self.cond:
                if job.preempted:
                    return
                job.process = subprocess.Popen(
                    [sys.executable, "-c", _WORKER_CODE, str(Path(__file__).resolve().parent), job.directory, job.stage,
                     result_path, job.progress_path,
                     str(BACKGROUND_NICENESS if job.background and not self.priority_unavailable else 0)],
                    env=env, stdin=subprocess.DEVNULL, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE)
            process = job.process
            try:
                _, stderr = process.communicate(timeout=self.timeout_s)
            except subprocess.TimeoutExpired:
                process.kill()
                process.communicate()
                raise AnalysisError("Indexing this recording took too long")
            if job.preempted:
                return
            result = Path(result_path).read_text()
        finally:
            for path in (result_path, job.progress_path):
                try:
                    os.unlink(path)
                except OSError:
                    pass
        if PRIORITY_UNAVAILABLE.encode() in stderr:
            self.priority_unavailable = True    # logged once; later background jobs do not ask again
        if stderr:
            print(f"Flight Deck analysis worker ({job.stage}, {Path(job.directory).name}):\n"
                  + stderr.decode(errors="replace")[-4000:], file=sys.stderr, flush=True)
        if result != "ok":
            raise AnalysisError(result.removeprefix("error: ").strip() or f"indexing stopped (exit code {process.returncode})")


def _discard_builds(job):
    """Remove the unpublished builds a stopped worker left in its recording (never the index)."""
    base = Path(job.directory) / "analysis"
    try:
        items = list(base.iterdir())
    except OSError:
        return
    for item in items:
        try:
            if item.name.startswith(".build-") and item.stat().st_mtime >= job.started - 1:
                shutil.rmtree(item, ignore_errors=True)
        except OSError:
            pass


# CPU priority of background preparation: it uses idle CPU and yields to live flights.
BACKGROUND_NICENESS = 10
_QUEUE = _IndexQueue()


def _visitor_message(text):
    text = text.strip() or "indexing stopped"
    return text[:1].upper() + text[1:] + ("" if text.endswith(".") else ".")


def index_status(directory, stage):
    """The measured state of ``stage`` for ``directory``: {"state": "ready"}, a queued or running
    job (see ``_IndexQueue.status``), or {"state": "idle"} when nothing is building it."""
    directory = str(Path(directory).resolve())
    status = _QUEUE.status(directory, stage)
    if status is not None:
        return status
    return {"state": "ready"} if RunAnalysis.stage_ready(directory, stage) else {"state": "idle"}


def prepare_in_background(directory):
    """Queue the FDM stage of a just-finished recording at low priority (no-op when ready).

    Only the FDM stage: the DataFlash index is built when someone first opens the Explorer.
    """
    directory = str(Path(directory).resolve())
    if not RunAnalysis.stage_ready(directory, "fdm"):
        _QUEUE.submit(directory, "fdm", background=True)



def request_stage(directory, stage):
    """Queue ``stage`` for ``directory`` as a visitor's request; returns the job, or None when the
    stage is already ready. Pages that show progress call this first, so the job exists before
    they ask for its state (``job_status``)."""
    directory = str(Path(directory).resolve())
    if RunAnalysis.stage_ready(directory, stage):
        return None
    return _QUEUE.submit(directory, stage, background=False)


def job_status(job):
    """The measured state of a job from ``request_stage``: queued, running or {"state": "done"}."""
    return _QUEUE.job_status(job)


def wait_stage(job, directory, stage, timeout_s=None):
    """Wait for a job from ``request_stage`` (blocking; call from a thread). Raises AnalysisError
    with a visitor-safe reason. ``timeout_s`` bounds the wait (default: the queue's per-job limit for
    each job that can run before this one, plus this one)."""
    if job is None:
        return
    directory = str(Path(directory).resolve())
    deadline = time.monotonic() + (timeout_s if timeout_s is not None else _QUEUE.timeout_s * (len(_QUEUE.jobs) + 1))
    while not job.done.wait(.5):
        if time.monotonic() > deadline:
            raise AnalysisError("Indexing this recording did not finish.")
    if job.error is not None:
        raise AnalysisError(_visitor_message(job.error))
    if not RunAnalysis.stage_ready(directory, stage):
        raise AnalysisError("Indexing this recording did not finish.")


def ensure_stage(directory, stage, timeout_s=None):
    """Build ``stage`` for ``directory`` in a worker process (blocking; call from a thread).

    Jobs run one at a time on the server (``_IndexQueue``); pages asking for the same recording
    share one job. The worker exits afterwards, so its memory returns to the system. Raises
    AnalysisError with a visitor-safe reason; the worker's own output goes to the server log.
    """
    wait_stage(request_stage(directory, stage), directory, stage, timeout_s)
