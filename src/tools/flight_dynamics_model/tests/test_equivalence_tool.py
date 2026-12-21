"""scripts/fdm_equivalence.py compare: exact, roundoff and behaviour-change reports."""

import gzip
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import fdm_equivalence  # noqa: E402


def write_trace(path, frames, *, offset=0., flag_frame=None, error_frame=None):
    with gzip.open(path, "wt") as stream:
        stream.write(json.dumps({"header": {"recording": "synthetic"}}) + "\n")
        for frame in range(frames):
            if frame == error_frame:
                stream.write(json.dumps({"frame": frame, "error": "diverged"}) + "\n")
                break
            state = [float(frame + k) + (offset*frame if k == 2 else 0.) for k in range(12)]
            record = {"time_s": frame*0.005, "on_ground": frame == flag_frame}
            stream.write(json.dumps({"frame": frame, "state": [v.hex() for v in state], "reply": " {} ",
                                     "record": json.dumps(record), "stages": []}) + "\n")


def test_identical_traces_are_exact(tmp_path):
    write_trace(tmp_path / "a.gz", 50)
    write_trace(tmp_path / "b.gz", 50)
    result = fdm_equivalence.compare(tmp_path / "a.gz", tmp_path / "b.gz", window=10)
    assert result["identical"] and result["classification"] == "exact"
    assert result["final_state"]["difference"]["down_m"] == 0.


def test_numeric_differences_are_roundoff_with_drift_and_final_state(tmp_path):
    write_trace(tmp_path / "a.gz", 50)
    write_trace(tmp_path / "b.gz", 50, offset=1e-13)
    result = fdm_equivalence.compare(tmp_path / "a.gz", tmp_path / "b.gz", window=10)
    assert result["classification"] == "roundoff"
    state = result["quantities"]["state"]
    assert state["first_difference_frame"] == 1 and state["first_difference_path"] == "state[2]"
    assert 0 < state["rms_difference"] <= state["max_abs_difference"]
    drift = [window["state.position_m"] for window in result["drift"].values()]
    assert drift == sorted(drift) and drift[-1] > drift[0]
    assert abs(result["final_state"]["difference"]["down_m"] - 49e-13) < 1e-14  # 51 + 4.9e-12, ulp 7e-15


def test_flag_or_error_differences_are_behaviour_changes(tmp_path):
    write_trace(tmp_path / "a.gz", 50)
    write_trace(tmp_path / "b.gz", 50, flag_frame=20)
    result = fdm_equivalence.compare(tmp_path / "a.gz", tmp_path / "b.gz")
    assert result["classification"] == "behaviour change"
    assert result["discrete"]["record.on_ground"]["first_frames"][0] == {"frame": 20, "first": False, "second": True}
    write_trace(tmp_path / "c.gz", 50, error_frame=30)
    assert fdm_equivalence.compare(tmp_path / "a.gz", tmp_path / "c.gz")["classification"] == "behaviour change"


def test_digest_made_elsewhere_compares_like_the_full_trace(tmp_path):
    write_trace(tmp_path / "a.gz", 60)
    fdm_equivalence.digest(tmp_path / "a.gz", tmp_path / "digest.gz", dense=10, every=7)
    assert fdm_equivalence.against(tmp_path / "a.gz", tmp_path / "digest.gz")["classification"] == "exact"
    write_trace(tmp_path / "b.gz", 60, offset=1e-13)
    roundoff = fdm_equivalence.against(tmp_path / "b.gz", tmp_path / "digest.gz", window=10)
    assert roundoff["classification"] == "roundoff"
    assert roundoff["state"]["position_m"]["first_difference_frame"] == 1
    assert roundoff["final_state"]["frame"] == 59
    write_trace(tmp_path / "c.gz", 60, flag_frame=30)
    changed = fdm_equivalence.against(tmp_path / "c.gz", tmp_path / "digest.gz")
    assert changed["classification"] == "behaviour change" and "record.on_ground" in changed["flags"]
