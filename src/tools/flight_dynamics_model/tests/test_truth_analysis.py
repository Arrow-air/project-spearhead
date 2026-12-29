"""The post-flight analyses read truth logs one record at a time.

Each analysis must give exactly the report (or raise exactly the error) of the original
implementation, kept in _reference_analysis.py, on the same log; and it must not hold
the parsed records of the whole flight in memory.
"""

import json
import tracemalloc

import numpy as np
import pytest

import _reference_analysis as reference
from spearhead.sitl import back_transition, doublets, ground_flight, hover_doublets, metrics, transition


def record(i, rate_hz, hold_frames, rng, *, bulk=0):
    """A synthetic truth record with the fields the analyses read and realistic extras."""
    t = i/rate_hz
    wobble = np.sin(t*np.array([.7, 1.3, .4, 2.1, .9, 1.7, .5, .8, .3, 1.1, 1.9, .6]))
    state = [float(v) for v in (wobble*np.array([5, 3, 1, 2, .5, .4, .004, .006, .02, .01, .01, .01])
                                + np.array([22*t, 0, -80, 22, 0, .3, 0, .05, 0, 0, 0, 0])
                                + rng.normal(0, 1e-3, 12))]
    pwm = [int(v) for v in rng.integers(995, 2006, 4)] + [int(v) for v in rng.integers(1090, 1950, 4)] + [0]*8
    extrapolated = ["de"] if rng.random() < .1 else []
    row = {"frame": i, "time_s": t, "hold": i < hold_frames, "pwm": pwm,
           "control": {"de": float(.02*wobble[1]), "da": float(.01*wobble[2]), "dr": 0., "throttle": float(abs(.4*wobble[3])),
                       "lift_throttle": 0., "lift_motor_throttles": [0.]*4},
           "state": state, "alpha_deg": float(2+wobble[4]), "beta_deg": float(wobble[5]/3),
           "control_coverage_exceeded": bool(rng.random() < .05),
           "control_coverage": None if i % 7 == 0 else {"extrapolated_surfaces": extrapolated,
                                                        "points": rng.normal(0, 1, bulk).tolist()},
           "true_airspeed_m_s": None if i % 11 == 0 else float(22+wobble[3]),
           "ground": {"contact": bool(i < hold_frames+40 or wobble[0] > .99), "normal_force_n": float(max(0, 200*wobble[0]))},
           "sensor": {"imu": {"gyro": state[9:12], "accel_body": [0., 0., -9.80665]}, "airspeed": 22.}}
    return row


def write_log(directory, seconds, *, rate_hz=50, hold_s=2, bulk=8, blank_lines=False, seed=1):
    rng = np.random.default_rng(seed)
    hold_frames = int(hold_s*rate_hz)
    with (directory / "truth.jsonl").open("w") as stream:
        for i in range(int((seconds+hold_s)*rate_hz)+1):
            stream.write(json.dumps(record(i, rate_hz, hold_frames, rng, bulk=bulk)) + "\n")
            if blank_lines and i % 97 == 0:
                stream.write("\n")
    with (directory / "telemetry.jsonl").open("w") as stream:
        for k in range(int(seconds+hold_s)*4):
            t = k/4
            mode = 0 if 9 <= t < 14 else 19 if t > seconds*.6 else 5
            stream.write(json.dumps({"fdm_time_s": t, "message": {"mavpackettype": "HEARTBEAT", "custom_mode": mode}}) + "\n")
            stream.write(json.dumps({"fdm_time_s": t+.1, "message": {"mavpackettype": "RC_CHANNELS",
                                     **{f"chan{c}_raw": 1500+(40 if 10 <= t < 12 else -40 if 12 <= t < 14 else 0)*(c == 2)
                                        for c in range(1, 9)}}}) + "\n")
    return directory / "truth.jsonl"


def outcome(function, *args, **kwargs):
    """The report as JSON text (exact float representation), or the error raised."""
    try:
        return "report", json.dumps(function(*args, **kwargs), default=repr)
    except Exception as error:
        return "error", f"{type(error).__name__}: {error}"


INITIAL = np.array([0., 0., -80., 22., 0., .3, 0., .05, 0., 0., 0., 0.])
TRIM = type("Trim", (), {"de": .01})()
FORWARD_PLAN = doublets.doublet_plan("pitch_doublet", type("T", (), {"de": .01})(),
                                     type("M", (), {"elevator": type("C", (), {"travel_deg": 30.})()})())
HOVER_PLAN = {**hover_doublets.HOVER_DOUBLETS["pitch_doublet"], "name": "pitch_doublet", "regime": "hover",
              "start_s": 10., "pulse_s": 2., "recovery_at_s": 15., "hover_pwm": 1500, "trim_value": 0.,
              "pwm_per_unit": 500/15, "neutral_pwm": 1500, "excitation_mode": 18, "recovery_mode": 18}
EVENTS = [{"event": "phase", "phase": "HOVER", "time_s": 5.}, {"event": "phase", "phase": "LANDING", "time_s": 30.}]

# (new function, reference function, arguments after the path)
ANALYSES = {
    "fbwa": (metrics.analyse_truth, reference.analyse_truth, (INITIAL, "fbwa", 60.), {"perturbation": [0., 0.]}),
    "plus": (metrics.analyse_truth, reference.analyse_truth, (INITIAL, "plus", 60.), {"perturbation": [.5, .5]}),
    "manual": (metrics.analyse_truth, reference.analyse_truth, (INITIAL, "manual", 60.), {}),
    "steps": (metrics.analyse_truth, reference.analyse_truth, (INITIAL, "steps", 118.), {}),
    "elevator": (metrics.analyse_elevator_truth, reference.analyse_elevator_truth, (INITIAL, TRIM, 45.), {}),
    "doublet": (doublets.analyse_doublet, reference.analyse_doublet, (INITIAL, FORWARD_PLAN, 60., 2.), {}),
    "back_transition": (back_transition.analyse_back_transition, reference.analyse_back_transition, (2., 60., 80., 19), {}),
    "hover_doublet": (hover_doublets.analyse_hover_doublet, reference.analyse_hover_doublet, (2., 60., INITIAL, HOVER_PLAN), {}),
    "transition": (transition.analyse_transition, reference.analyse_transition, (2., 60., 80., 5, 1185), {}),
    "ground": (ground_flight.analyse_ground, reference.analyse_ground, (10., 20., True, True, True, EVENTS), {}),
}
SKIPS_BLANK_LINES = {"doublet", "back_transition", "hover_doublet"}


def original_names(result):
    """A report under the original's names: it held inertial speeds as true airspeed and no interval list."""
    kind, text = result
    report = json.loads(text) if kind == "report" else {}
    if "speed_source" not in report:
        return kind, report or text
    assert [i["duration_s"] for i in report["qualifying_intervals"]] == [] or max(
        i["duration_s"] for i in report["qualifying_intervals"]) == pytest.approx(
        report.get("longest_hover_s", report.get("longest_forward_without_lift_s")), abs=1e-9)
    for name in ("speed_source", "qualifying_intervals"):
        report.pop(name)
    for name in ("max", "final"):
        values = [report.pop(f"{name}_{kind}_m_s", None) for kind in ("true_airspeed", "inertial_speed")]
        values = [value for value in values if value is not None]
        if values:
            report[f"{name}_true_airspeed_m_s"] = max(values)
    return kind, report


def parsed(result):
    return result[0], json.loads(result[1]) if result[0] == "report" else result[1]


@pytest.fixture(scope="module")
def logs(tmp_path_factory):
    made = {}
    for name, seconds, options in (("flight", 122, {}), ("blank", 62, {"blank_lines": True}), ("short", 20, {})):
        directory = tmp_path_factory.mktemp(name)
        made[name] = write_log(directory, seconds, **options)
    return made


@pytest.mark.parametrize("analysis", sorted(ANALYSES))
def test_reports_are_identical_to_the_original_analyses(logs, analysis):
    new, old, args, kwargs = ANALYSES[analysis]
    results = {}
    for log in ("flight", "blank", "short"):
        results[log] = outcome(old, logs[log], *args, **kwargs)
        assert original_names(outcome(new, logs[log], *args, **kwargs)) == parsed(results[log]), (analysis, log)
    assert results["flight"][0] == "report"  # the full log is analysed, not rejected
    # Blank lines are skipped by the doublet and back-transition analyses only, as before.
    assert (results["blank"][0] == "report") == (analysis in SKIPS_BLANK_LINES)


def _variant(source, directory, kind):
    lines = source.read_bytes().splitlines(keepends=True)
    keep = lines[:int(len(lines)*.6)]
    data = {"cut_at_a_line": b"".join(keep),
            "cut_inside_a_line": b"".join(keep) + lines[len(keep)][:len(lines[len(keep)])//2],
            "hold_only": b"".join(line for line in lines if b'"hold": true' in line),
            "empty": b""}[kind]
    directory.mkdir()
    (directory / "truth.jsonl").write_bytes(data)
    (directory / "telemetry.jsonl").write_bytes(source.with_name("telemetry.jsonl").read_bytes())
    return directory / "truth.jsonl"


@pytest.mark.parametrize("kind", ["cut_at_a_line", "cut_inside_a_line", "hold_only", "empty"])
@pytest.mark.parametrize("analysis", sorted(ANALYSES))
def test_incomplete_and_empty_logs_behave_as_before(logs, tmp_path, analysis, kind):
    path = _variant(logs["flight"], tmp_path / kind, kind)
    new, old, args, kwargs = ANALYSES[analysis]
    assert original_names(outcome(new, path, *args, **kwargs)) == parsed(outcome(old, path, *args, **kwargs))


def test_release_unknown_still_reads_the_whole_log(logs, tmp_path):
    # The originals parsed the whole log before looking at release_at, so a damaged log
    # raised even without a release; the streaming versions do the same.
    damaged = _variant(logs["flight"], tmp_path / "damaged", "cut_inside_a_line")
    for name in ("doublet", "back_transition", "hover_doublet", "transition"):
        new, old, args, kwargs = ANALYSES[name]
        args = tuple(None if isinstance(value, float) and value == 2. else value for value in args)
        for path in (logs["flight"], damaged):
            assert outcome(new, path, *args, **kwargs) == outcome(old, path, *args, **kwargs)
        assert outcome(new, damaged, *args, **kwargs)[0] == "error"


def _peak_mib(function, *args, **kwargs):
    tracemalloc.start()
    try:
        function(*args, **kwargs)
        return tracemalloc.get_traced_memory()[1]/2**20
    finally:
        tracemalloc.stop()


@pytest.fixture(scope="module")
def bulky_log(tmp_path_factory):
    # Records carrying a few kB the analyses do not use, as forward-flight records do.
    return write_log(tmp_path_factory.mktemp("bulky"), 60, rate_hz=50, bulk=250, seed=3)


@pytest.mark.parametrize("analysis", ["fbwa", "elevator", "doublet", "back_transition", "hover_doublet", "transition", "ground"])
def test_analyses_do_not_keep_every_record(bulky_log, analysis):
    new, old, args, kwargs = ANALYSES[analysis]
    original = _peak_mib(old, bulky_log, *args, **kwargs)
    streamed = _peak_mib(new, bulky_log, *args, **kwargs)
    assert original > 25, original  # the originals hold about 3,100 parsed records
    assert streamed < original/6, (analysis, streamed, original)
