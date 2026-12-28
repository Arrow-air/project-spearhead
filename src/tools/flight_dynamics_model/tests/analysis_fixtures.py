"""Synthetic recordings and DataFlash logs for the analysis tests (no SITL needed)."""

import json
import math
import struct
from pathlib import Path

HEAD = b"\xa3\x95"


def _fmt(type_id, name, fmt, columns):
    sizes = {"Q": 8, "q": 8, "f": 4, "d": 8, "i": 4, "I": 4, "h": 2, "H": 2, "c": 2, "C": 2, "e": 4, "E": 4, "L": 4,
             "b": 1, "B": 1, "M": 1, "n": 4, "N": 16, "Z": 64}
    length = 3 + sum(sizes[c] for c in fmt)
    body = struct.pack("<BB4s16s64s", type_id, length, name.encode(), fmt.encode(), columns.encode())
    return HEAD + bytes([128]) + body, length


STRUCT = {"Q": "Q", "q": "q", "f": "f", "d": "d", "i": "i", "I": "I", "h": "h", "H": "H", "c": "h", "C": "H",
          "e": "i", "E": "I", "L": "i", "b": "b", "B": "B", "M": "B", "n": "4s", "N": "16s", "Z": "64s"}


class LogWriter:
    """Writes a minimal but valid DataFlash log: FMT, FMTU, UNIT, MULT and data records."""

    def __init__(self):
        self.out = bytearray()
        self.formats = {}
        self.define(129, "UNIT", "QbZ", "TimeUS,Id,Label")
        self.define(130, "MULT", "Qbd", "TimeUS,Id,Mult")
        self.define(131, "FMTU", "QBNN", "TimeUS,FmtType,UnitIds,MultIds")
        # A subset of ArduPilot's UNIT and MULT tables (LogStructure.h), including its '?' placeholders.
        for uid, label in (("s", "s"), ("d", "deg"), ("h", "degheading"), ("E", "rad/s"), ("-", ""), ("#", "instance"),
                           ("D", "deglatitude"), ("U", "deglongitude"), ("G", "Gauss"), ("n", "m/s"), ("o", "m/s/s"),
                           ("k", "deg/s"), ("?", "UNKNOWN")):
            self.write("UNIT", 0, ord(uid), label.encode())
        for mid, value in (("-", 0.), ("?", 1.), ("0", 1.), ("B", 1e-2), ("C", 1e-3), ("F", 1e-6), ("G", 1e-7), ("!", 3.6)):
            self.write("MULT", 0, ord(mid), struct.unpack("<f", struct.pack("<f", value))[0])   # logged as float32

    def define(self, type_id, name, fmt, columns, units=None, mults=None):
        record, length = _fmt(type_id, name, fmt, columns)
        self.out += record
        self.formats[name] = (type_id, fmt)
        if units is not None:
            self.write("FMTU", 0, type_id, units.encode(), (mults or "-"*len(units)).encode())

    def write(self, name, *values):
        type_id, fmt = self.formats[name]
        packed = []
        for char, value in zip(fmt, values):
            if char in "cCe E":
                value = int(round(value*100))
            elif char == "L":
                value = int(round(value*1e7))
            packed.append(value)
        self.out += HEAD + bytes([type_id]) + struct.pack("<" + "".join(STRUCT[c] for c in fmt), *packed)

    def save(self, path):
        Path(path).parent.mkdir(parents=True, exist_ok=True)
        Path(path).write_bytes(bytes(self.out))
        return Path(path)


def truth_angles(t):
    """The synthetic aircraft attitude in degrees: a slow roll oscillation and a pitch ramp."""
    return 5*math.sin(0.5*t), 2 + 0.1*t, (350 + 4*t) % 360


def write_recording(directory, *, duration=20., dt=.05, release=2., sim_lag=0., with_sim=True, nan_tas_at=(),
                    gap=None, report=None, cancelled=False, failure_at=None, logs=("00000001.BIN",), corrupt_log=None,
                    log_options=None, flat_attitude=False):
    """A recording directory with truth, telemetry, events, report, session and DataFlash logs.

    ``sim_lag``: SIM(t) = truth(t − sim_lag), so the alignment's candidate lag is −sim_lag.
    ``log_options``: per log file, overrides of ``with_sim`` and ``sim_lag``. ``flat_attitude``:
    the aircraft holds a constant attitude (no excitation for the clock alignment).
    """
    angles = (lambda t: (1.0, 2.0, 350.0)) if flat_attitude else truth_angles
    directory = Path(directory)
    directory.mkdir(parents=True)
    rows = []
    t, k = 0., 0
    while t <= duration + 1e-9:
        if gap and gap[0] < t < gap[1]:
            t = round(t + dt, 6)
            continue
        roll, pitch, yaw = angles(t)
        tas = None if any(abs(t - x) < 1e-9 for x in nan_tas_at) else 10 + 0.5*t
        rows.append({"time_s": t, "hold": t < release, "frame": k,
                     "state": [0., 0., -(50 + t), 10 + 0.5*t, 0., 0., math.radians(roll), math.radians(pitch), math.radians(yaw),
                               0.01, 0.02, 0.03],
                     "control": {"de": 0.01, "da": 0.0, "dr": 0.0, "throttle": 0.5, "lift_motor_throttles": [0.1, 0.2, 0.3, 0.4]},
                     "sensor": {"battery": {"voltage": 44.0, "current": 10.0}},
                     "true_airspeed_m_s": tas, "alpha_deg": 2.0, "beta_deg": 0.0, "wind_ned_m_s": None,
                     "failure_active": failure_at is not None and t >= failure_at, "control_coverage_exceeded": False,
                     "pusher": {"current_a": 20 + t, "thrust_n": 30.0, "above_sustainable_current": t > 15}})
        t, k = round(t + dt, 6), k + 1
    with open(directory / "truth.jsonl", "w") as handle:
        for row in rows:
            handle.write(json.dumps(row) + "\n")
    with open(directory / "telemetry.jsonl", "w") as handle:
        for second, mode in ((0.5, 17), (1.5, 18), (8.0, 5)):
            handle.write(json.dumps({"fdm_time_s": second, "message": {"mavpackettype": "HEARTBEAT", "custom_mode": mode,
                                                                         "base_mode": 145}}) + "\n")
            handle.write(json.dumps({"fdm_time_s": second, "message": {"mavpackettype": "ATTITUDE", "roll": 0.}}) + "\n")
    (directory / "events.json").write_text(json.dumps([{"event": "mode_requested", "mode": 5, "time_s": 7.5},
                                                      {"event": "firmware_message", "text": "ok", "severity": 6, "time_s": 1.}]))
    (directory / "report.json").write_text(json.dumps(report if report is not None else
                                                      {"passed": True, "release_at_s": release, "errors": [],
                                                       "checks": {"duration": True}, "test_kind": "quad_hover"}))
    (directory / "manifest.json").write_text(json.dumps({"aircraft": {"id": "pt15", "label": "PT1.5 test"},
                                                        "config": {"scenario": "quad_hover", "firmware": "4.7.3"}}))
    (directory.parent / (directory.name + ".session.json")).write_text(json.dumps({"cancelled": cancelled}))
    for name in logs:
        options = {"with_sim": with_sim, "sim_lag": sim_lag, **((log_options or {}).get(name) or {})}
        log = LogWriter()
        log.define(140, "ATT", "Qffff", "TimeUS,DesRoll,Roll,DesPitch,Pitch", "sdddd", "F----")
        log.define(141, "IMU", "QBff", "TimeUS,I,GyrX,GyrY", "s#EE", "F---")
        log.define(142, "MODE", "QMBB", "TimeUS,Mode,ModeNum,Rsn", "s---", "F---")
        log.define(143, "POS", "QBLLf", "TimeUS,I,Lat,Lng,Alt", "s#DU-", "F----")
        log.define(144, "YAWS", "Qf", "TimeUS,Yaw", "sh", "F-")
        if options["with_sim"]:
            log.define(145, "SIM", "Qcc", "TimeUS,Roll,Pitch", "sdd", "F--")
        tl = 0.
        while tl <= duration:
            us = int(round(tl*1e6))
            roll, pitch, yaw = angles(tl)
            log.write("ATT", us, 0., roll + .01, 0., pitch)
            log.write("IMU", us, 0, 0.1, 0.2)
            log.write("IMU", us, 1, 0.3, 0.4)
            log.write("YAWS", us, yaw)
            if options["with_sim"]:
                sr, sp, _ = angles(tl - options["sim_lag"])
                log.write("SIM", us, sr, sp)
            if abs(tl - 8.) < 1e-9:
                log.write("MODE", us, 5, 5, 1)
            if abs(tl % 1) < 1e-9:
                log.write("POS", us, 0, 39.8, 32.5, 900.)
            tl = round(tl + .04, 6)
        log.save(directory / "logs" / name)
    if corrupt_log:
        (directory / "logs").mkdir(exist_ok=True)
        (directory / "logs" / corrupt_log).write_bytes(b"not a dataflash log" * 100000)
    return directory, rows
