"""Compile (or load from the cache) the numerical kernels before visitors fly.

    python -m spearhead.sitl.warmup            # one JSON line per preset, then a summary

Runs the Flight Deck's own setups through the real FDM path: ``FlightSetup.config()``,
``load_setup``, ``Session`` and ``Session.process`` with servo packets, exactly as a
flight does but without firmware. Each preset is held for a few frames, air-started,
released and flown open loop for one simulated second with the surfaces deflected both
ways and the pusher and lift motors running, so every kernel and argument type a flight
uses is compiled: hover (lift motors), forward trim (pusher, control surfaces and their
interaction), the transition configurations and the ground start. A second, shorter
pass must compile nothing new; otherwise a flight would still compile mid-run.

With compiled kernels the cache is written for the processes that run the flights.
The exit status is non-zero if a preset fails, or if SPEARHEAD_JIT=required and the
kernels are not compiled.
"""

import argparse
import json
from pathlib import Path
import struct
import sys
import tempfile
import time

import yaml

PRESETS = {
    "hover20_hold": dict(initial_point="hover20", maneuver="hold", altitude_m=20),
    "hover80_transition": dict(initial_point="hover80", maneuver="transition", altitude_m=80),
    "trim22_hold": dict(initial_point="trim22", maneuver="hold", speed_m_s=22, altitude_m=80),
    "trim22_back_transition": dict(initial_point="trim22", maneuver="back_transition", speed_m_s=22, altitude_m=80),
    "ground_takeoff": dict(initial_point="ground", maneuver="takeoff_hover_land", altitude_m=10),
}
# Surface deflection signs (aileron, elevator, rudder) flown in turn: all sign
# combinations, so that elevator-rudder interaction and both hull sides are evaluated.
PATTERN = [(a, e, r) for a in (-1, 1) for e in (-1, 1) for r in (-1, 1)]


def _packet(frame, pwm):
    return struct.pack("<HHI16H", 18458, 200, frame, *pwm)


def _pwm(mapping, step):
    pwm = [1500]*16
    aileron, elevator, rudder = PATTERN[(step // 25) % len(PATTERN)]
    for channel, sign in ((mapping.aileron, aileron), (mapping.elevator, elevator), (mapping.rudder, rudder)):
        span = (channel.maximum - channel.trim) if sign > 0 else (channel.trim - channel.minimum)
        pwm[channel.number - 1] = round(channel.trim + sign*0.6*span)
    pusher = mapping.pusher
    pwm[pusher.number - 1] = round(pusher.minimum + 0.6*(pusher.maximum - pusher.minimum))
    for channel in mapping.lift:
        pwm[channel.number - 1] = round(channel.minimum + 0.55*(channel.maximum - channel.minimum))
    return pwm


def fly(name, options, *, frames=200, hold_frames=5):
    """One preset through load_setup and Session.process; returns frames and seconds."""
    from ..gui.flight_setup import FlightSetup
    from .backend import Session, load_setup
    started = time.perf_counter()
    config = FlightSetup(**options).config()
    with tempfile.TemporaryDirectory(prefix="spearhead-warmup-") as directory:
        path = Path(directory) / f"{name}.yaml"
        path.write_text(yaml.safe_dump(config, sort_keys=False))
        physics, mapping, _ = load_setup(path)
    session = Session(physics, mapping)
    peer = ("127.0.0.1", 9002)
    initial = physics.state.copy()
    count = 0
    for frame in range(hold_frames + frames):
        if frame == hold_frames and physics.hold:
            if initial[2] < 0:
                session.air_start(initial)  # the logged bootstrap teleport of an air start
            session.release()
        session.process(_packet(frame, _pwm(mapping, frame)), peer)
        json.dumps(session.last_record, allow_nan=False)
        count += 1
    return {"preset": name, "frames": count, "seconds": round(time.perf_counter() - started, 3)}


def _peak_rss_mb():
    try:
        import resource
    except ImportError:  # Windows
        return None
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return round(peak/(1024*1024 if sys.platform == "darwin" else 1024), 1)


def _compiled_total(report):
    return sum(entry["compiled"] for entry in report.values())


def warm_up(presets=PRESETS, *, frames=200, log=print):
    """Fly every preset twice (the second pass shorter); returns the summary dictionary."""
    from .. import _jit
    started = time.perf_counter()
    log(json.dumps({"warmup": "start", **_jit.status()}))
    for name, options in presets.items():
        log(json.dumps(fly(name, options, frames=frames)))
    first = _jit.compilation_report()
    for name, options in presets.items():
        fly(name, options, frames=40, hold_frames=2)
    second = _jit.compilation_report()
    used = {name: entry for name, entry in second.items() if entry["signatures"]}
    summary = {"warmup": "done", "mode": _jit.MODE, "requested": _jit.REQUESTED, "reason": _jit.REASON,
               "seconds": round(time.perf_counter() - started, 3),
               "kernels_used": len(used), "kernels_defined": len(second),
               "compiled": _compiled_total(second), "loaded_from_cache": sum(e["cache_hits"] for e in second.values()),
               "compiled_in_second_pass": _compiled_total(second) - _compiled_total(first),
               "cache_dir": None if _jit.CACHE_DIR is None else str(_jit.CACHE_DIR),
               "peak_rss_mb": _peak_rss_mb()}
    summary["ok"] = summary["compiled_in_second_pass"] == 0 and (
        _jit.REQUESTED != "required" or _jit.MODE == "compiled")
    log(json.dumps(summary))
    return summary


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--preset", action="append", choices=sorted(PRESETS), help="only these presets")
    parser.add_argument("--frames", type=int, default=200, help="released frames per preset (default 200 = 1 s)")
    args = parser.parse_args(argv)
    presets = {name: PRESETS[name] for name in args.preset} if args.preset else PRESETS
    try:
        summary = warm_up(presets, frames=args.frames, log=lambda line: print(line, flush=True))
    except Exception as error:
        print(json.dumps({"warmup": "failed", "error": f"{type(error).__name__}: {error}"}), flush=True)
        return 1
    return 0 if summary["ok"] else 1


if __name__ == "__main__":
    sys.exit(main())
