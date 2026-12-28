"""Clock alignment matrix: a DataFlash log is moved onto the FDM clock only when the lag is verified.

Synthetic SIM streams are generated from a known truth with a known lag; ``alignment_for`` must
verify nominal and moderate lags, reject everything it cannot identify, and never apply a
rejected candidate. Recording-level tests check per-log time bases with two logs.
"""

import math

import numpy as np
import pytest

from analysis_fixtures import write_recording
from spearhead import recording_analysis as ra


def truth_and_sim(lag=0., *, duration=60., sim_hz=50., kind="manoeuvre", start=2., sim_start=0., sim_stop=None,
                  quantum=.01):
    """Truth at 200 Hz from t = 0; SIM samples on the log clock with SIM(t) = truth(t + lag)."""
    tt = np.arange(0, duration, .005)

    def motion(t):
        if kind == "manoeuvre":
            return 8*np.sin(.7*t) + 3*np.sin(2.3*t), 4*np.sin(.45*t + 1), (20*t) % 360
        if kind == "constant":
            return np.full_like(t, 1.5), np.full_like(t, -.5), np.full_like(t, 90.)
        if kind == "periodic":                                # a pure 0.2 s period: lags 0.2 s apart look alike
            return 5*np.sin(2*np.pi*t/.2), 5*np.cos(2*np.pi*t/.2), np.full_like(t, 90.)
        raise ValueError(kind)
    r, p, y = motion(tt)
    truth = {"t": tt, "roll": r, "pitch": p, "yaw": y}
    ts = np.arange(sim_start, sim_stop if sim_stop is not None else duration, 1/sim_hz)
    sr, sp, sy = motion(ts + lag)
    q = lambda v: np.round(v/quantum)*quantum            # SIM's 'c' format resolution
    sim = {"TimeUS": np.round(ts*1e6).astype(np.int64), "Roll": q(sr), "Pitch": q(sp), "Yaw": q(sy % 360)}
    return sim, truth, start


@pytest.mark.parametrize("lag", [0., .1, -.1, .05, -.18])
def test_known_lags_are_verified_and_applied(lag):
    sim, truth, start = truth_and_sim(lag)
    out = ra.alignment_for(sim, truth, start_s=start)
    assert out["status"] == "verified", out["reason"]
    assert out["candidate_lag_s"] == pytest.approx(lag, abs=.0026)
    assert out["applied_lag_s"] == out["candidate_lag_s"]


def test_a_225_ms_offset_is_rejected_and_not_applied():
    # The reviewer's case: +225 ms added to SIM timestamps, i.e. SIM(t) = truth(t - 0.225).
    sim, truth, start = truth_and_sim(-.225)
    out = ra.alignment_for(sim, truth, start_s=start)
    assert out["status"] == "unverified"
    assert out["candidate_lag_s"] == pytest.approx(-.225, abs=.0026)
    assert out["applied_lag_s"] == 0. and "outside the accepted" in out["reason"]


def test_lag_at_the_search_limit_is_rejected():
    sim, truth, start = truth_and_sim(.3)
    out = ra.alignment_for(sim, truth, start_s=start)
    assert out["status"] == "unverified" and out["applied_lag_s"] == 0.


def test_no_sim():
    _, truth, start = truth_and_sim()
    for sim in (None, {"TimeUS": np.arange(10)}):
        out = ra.alignment_for(sim, truth, start_s=start)
        assert out["status"] == "unverified" and "SIM" in out["reason"] and out["applied_lag_s"] == 0.


def test_constant_attitude_is_not_evidence_even_with_a_tiny_residual():
    sim, truth, start = truth_and_sim(.1, kind="constant")
    out = ra.alignment_for(sim, truth, start_s=start)
    assert out["status"] == "unverified" and "insufficient excitation" in out["reason"]
    assert out["applied_lag_s"] == 0.
    assert all(c["rms"] < .01 for c in out["channels"].values())       # a perfect-looking match at any lag


def test_nearly_constant_hover_is_rejected():
    sim, truth, start = truth_and_sim(0., kind="constant")
    rng = np.random.default_rng(1)
    for key in ("roll", "pitch"):
        truth[key] = truth[key] + .002*np.sin(3*truth["t"])            # millidegrees of wobble
    sim["Roll"] = sim["Roll"] + rng.normal(0, .003, len(sim["Roll"]))
    out = ra.alignment_for(sim, truth, start_s=start)
    assert out["status"] == "unverified" and "insufficient excitation" in out["reason"]


def test_periodic_motion_is_ambiguous():
    sim, truth, start = truth_and_sim(.0, kind="periodic", sim_hz=100.)
    out = ra.alignment_for(sim, truth, start_s=start)
    assert out["status"] == "unverified" and "ambiguous" in out["reason"] and out["applied_lag_s"] == 0.


def test_insufficient_overlap():
    sim, truth, start = truth_and_sim(0., sim_start=50., sim_stop=56.)
    out = ra.alignment_for(sim, truth, start_s=start)
    assert out["status"] == "unverified" and "overlap" in out["reason"]


def test_startup_hold_is_not_used_as_evidence():
    sim, truth, start = truth_and_sim(0.)
    out = ra.alignment_for(sim, truth, start_s=55.)            # only ~4.7 s of free flight
    assert out["status"] == "unverified" and "overlap" in out["reason"]


def test_clock_restart_and_non_monotonic_timestamps():
    sim, truth, start = truth_and_sim(0.)
    out = ra.alignment_for(sim, truth, {"backwards_steps": 1}, start_s=start)
    assert out["status"] == "unverified" and "restart" in out["reason"]
    broken = dict(sim)
    us = sim["TimeUS"].copy()
    us[1500:] -= 2_000_000                                     # the log clock jumps back 2 s
    broken["TimeUS"] = us
    out = ra.alignment_for(broken, truth, start_s=start)
    assert out["status"] == "unverified" and "discontinuity" in out["reason"]
    gap = dict(sim)
    us = sim["TimeUS"].copy()
    us[1500:] += 3_000_000                                     # a 3 s jump forward
    gap["TimeUS"] = us
    out = ra.alignment_for(gap, truth, start_s=start)
    assert out["status"] == "unverified" and "discontinuity" in out["reason"]


# ------------------------------------------------------------------ recordings with one or two logs

def indexed(tmp_path, name, **options):
    directory, _ = write_recording(tmp_path / name, **options)
    ra.build_stage(directory, "dataflash")
    return ra.RunAnalysis(directory)


def test_a_rejected_candidate_never_shifts_timestamps(tmp_path):
    run = indexed(tmp_path, "shift225", sim_lag=.225)
    log = run.catalog()["logs"][0]
    assert log["alignment"]["status"] == "unverified" and log["alignment"]["candidate_lag_s"] == pytest.approx(-.225, abs=.0026)
    s = run.series("ATT.Roll")
    assert s["time_base"] == "log:00000001.BIN" and s["applied_lag_s"] == 0.
    assert np.array_equal(s["t"], s["source_t"]/1e6 - run.t0)                       # exactly the log's own clock
    verified = indexed(tmp_path, "shift100", sim_lag=.1)
    v = verified.series("ATT.Roll")
    assert v["time_base"] == "fdm" and np.allclose(v["t"], v["source_t"]/1e6 - .1 - verified.t0, atol=.0026)


@pytest.mark.parametrize("bad", ["00000001.BIN", "00000002.BIN"])
def test_two_logs_have_independent_clock_policies(tmp_path, bad):
    run = indexed(tmp_path, f"two-{bad}", logs=("00000001.BIN", "00000002.BIN"),
                  log_options={bad: {"sim_lag": .225}})
    catalog = run.catalog()
    status = {log["file"]: log["alignment"]["status"] for log in catalog["logs"]}
    good = "00000002.BIN" if bad == "00000001.BIN" else "00000001.BIN"
    assert status == {bad: "unverified", good: "verified"}
    bases = {g["group"]: g["time_base"] for g in catalog["groups"]}
    assert bases[f"{good}:ATT"] == "fdm" and bases[f"{bad}:ATT"] == f"log:{bad}" and bases["FDM"] == "fdm"
    bad_series = run.series(f"{bad}:ATT.Roll")
    assert bad_series["applied_lag_s"] == 0. and bad_series["time_base"] == f"log:{bad}"
    stats = run.stats([f"{bad}:ATT.Roll", f"{good}:ATT.Roll"], 2, 6)
    assert stats[f"{bad}:ATT.Roll"]["time_base"] == f"log:{bad}" and stats[f"{good}:ATT.Roll"]["time_base"] == "fdm"
    rows = [line.split(",") for line in list(run.csv_lines([f"{bad}:ATT.Roll"], 2, 6))[1:]]
    assert rows and all(r[1] == f"log:{bad}" for r in rows)


def test_missing_sim_in_one_of_two_logs(tmp_path):
    run = indexed(tmp_path, "nosim2", logs=("00000001.BIN", "00000002.BIN"),
                  log_options={"00000002.BIN": {"with_sim": False}})
    logs = {log["file"]: log for log in run.catalog()["logs"]}
    assert logs["00000001.BIN"]["time_base"] == "fdm"
    assert logs["00000002.BIN"]["time_base"] == "log:00000002.BIN" and "SIM" in logs["00000002.BIN"]["alignment"]["reason"]


def test_flat_attitude_recording_keeps_its_own_clock(tmp_path):
    run = indexed(tmp_path, "flat", flat_attitude=True)
    log = run.catalog()["logs"][0]
    assert log["alignment"]["status"] == "unverified" and "excitation" in log["alignment"]["reason"]
    assert log["time_base"] == "log:00000001.BIN"
    assert math.isclose(run.series("ATT.Roll")["applied_lag_s"], 0.)
