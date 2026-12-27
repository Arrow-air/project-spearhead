"""Fly view adapter: attitude transforms, viewer samples, actuator mapping and the model asset."""

import hashlib
import json
import math
import struct

import numpy as np
import pytest
import yaml

from spearhead.gui import fly_view
from spearhead.gui.fly_view import (LIFT_MOTORS, MOTION, MODEL_FILE, MODEL_SHA256, MODEL_URL, body_to_viewer,
                                    fly_sample, hardware_summary, horizon_attitude, propulsion_readout, rotate,
                                    viewer_config, viewer_quaternion)
from spearhead.rotations import euler_body_to_ned
from spearhead.sitl.failures import LIFT_INDEX

NOSE, RIGHT_WING, UP = (0, 0, -1), (1, 0, 0), (0, 1, 0)
P = np.array([[0, 1, 0], [0, 0, -1], [-1, 0, 0]])


def matrix(q):
    return np.column_stack([rotate(q, axis) for axis in np.eye(3)])


def row(**changes):
    base = {"time_s": 12.5, "hold": False, "state": [1, 2, -30, 20, 0, 0, 0, 0, 0, 0, 0, 0],
            "pwm": [1500, 1600, 1700, 1510, 1601, 1602, 1603, 1604] + [0]*8,
            "control": {"de": -.05, "da": .1, "dr": .01, "throttle": .4, "lift_throttle": 0,
                        "lift_motor_throttles": [.6, .61, .62, .63]},
            "true_airspeed_m_s": 20.}
    base.update(changes)
    return base


def view(truth=None, **changes):
    base = {"active": True, "run_id": "run", "truth": truth, "stale_truth": False, "error": None,
            "manifest": {"config": {"channels": {"pusher": {"number": 3},
                                                 "lift": [{"number": n} for n in (5, 8, 6, 7)]}},
                         "aircraft": {}}}
    base.update(changes)
    return base


def test_body_and_ned_map_to_the_glb_frame():
    assert body_to_viewer((1, 0, 0)) == (0, 0, -1)  # nose forward -> -Z
    assert body_to_viewer((0, 1, 0)) == (1, 0, 0)   # right wing -> +X
    assert body_to_viewer((0, 0, 1)) == (0, -1, 0)  # down -> -Y
    assert body_to_viewer((1, 0, 0)) == body_to_viewer((1, 0, 0))  # NED north -> -Z as well
    assert round(np.linalg.det(P)) == 1  # proper rotation: no mirroring


def test_zero_attitude_points_north_and_signs_follow_the_fdm():
    assert viewer_quaternion(0, 0, 0) == pytest.approx((1, 0, 0, 0))
    assert rotate(viewer_quaternion(0, 0, 0), NOSE) == pytest.approx(NOSE)
    # Positive roll lowers the right wing.
    assert rotate(viewer_quaternion(math.radians(30), 0, 0), RIGHT_WING)[1] == pytest.approx(-.5)
    # Positive pitch raises the nose.
    assert rotate(viewer_quaternion(0, math.radians(20), 0), NOSE)[1] == pytest.approx(math.sin(math.radians(20)))
    # +90 deg yaw points the nose east (+X).
    assert rotate(viewer_quaternion(0, 0, math.pi/2), NOSE) == pytest.approx((1, 0, 0), abs=1e-12)


@pytest.mark.parametrize("angles", [(.3, -.2, 2.4), (-1.1, .7, -.4), (.05, 1.2, 3.1), (2.9, -.6, -2.9)])
def test_combined_rotation_is_the_fdm_rotation_in_viewer_axes(angles):
    expected = P @ euler_body_to_ned(*angles) @ P.T
    assert matrix(viewer_quaternion(*angles)) == pytest.approx(expected, abs=1e-12)


@pytest.mark.parametrize("before,after", [(359, 1), (1, 359), (179, -179), (-179, 179)])
def test_heading_wrap_keeps_neighbouring_samples_together(before, after):
    a = viewer_quaternion(0, 0, math.radians(before))
    b = viewer_quaternion(0, 0, math.radians(after))
    assert a[0] >= 0 and b[0] >= 0
    assert abs(sum(x*y for x, y in zip(a, b))) == pytest.approx(math.cos(math.radians(1)), abs=1e-9)


def test_missing_or_invalid_attitude_has_no_quaternion():
    assert viewer_quaternion(float("nan"), 0, 0) is None
    assert viewer_quaternion(None, 0, 0) is None
    assert fly_sample(view(row(state=[0]*6)), 1)["q"] is None


def test_sample_is_numeric_small_and_marks_motion_state():
    assert fly_sample(view(None), 1) is None
    sample = fly_sample(view(row()), 7)
    assert sample["v"] == 1 and sample["k"] == 7 and sample["t"] == 12.5 and sample["m"] == MOTION["live"]
    assert sample["lift"] == [.6, .61, .62, .63] and sample["push"] == .4 and sample["da"] == .1
    assert len(json.dumps(sample)) < 260

    def numeric(value):
        if isinstance(value, list):
            return all(numeric(v) for v in value)
        return value is None or isinstance(value, (int, float, bool))
    assert all(numeric(v) for v in sample.values())  # no strings reach the browser
    assert fly_sample(view(row(hold=True)), 1)["m"] == MOTION["held"]
    assert fly_sample(view(row(), stale_truth=True), 1)["m"] == MOTION["stale"]
    assert fly_sample(view(row(), error="lost"), 1)["m"] == MOTION["stale"]
    assert fly_sample(view(row(), active=False), 1)["m"] == MOTION["recorded"]


def test_sample_carries_delivered_commands_and_preserves_zero_and_missing():
    failed = row(control={**row()["control"], "lift_motor_throttles": [0., .6, .6, .6], "throttle": 0.},
                 commanded_control={**row()["control"]})
    sample = fly_sample(view(failed), 1)
    assert sample["lift"][0] == 0. and sample["push"] == 0.  # delivered output, not the command
    old = row(control={"de": 0, "da": 0, "dr": 0, "throttle": None})  # older schema: no per-motor lift
    sample = fly_sample(view(old), 1)
    assert sample["lift"] is None and sample["push"] is None and sample["da"] == 0
    assert fly_sample(view(row(control={"lift_motor_throttles": [1.2, -1, .5, float("nan")]})), 1)["lift"] is None
    assert fly_sample(view(row(control={"lift_motor_throttles": [1.2, -1, .5, .5]})), 1)["lift"] == [1, 0, .5, .5]


def test_lift_order_matches_firmware_fdm_failures_and_model_nodes():
    # FDM lift order FR, RR, RL, FL = ArduPilot motors 1, 4, 2, 3 (SERVO5..8 functions 33..36).
    assert [m[:2] for m in LIFT_MOTORS] == [("FR", 1), ("RR", 4), ("RL", 2), ("FL", 3)]
    assert {key.split("_")[1].upper(): index for key, index in LIFT_INDEX.items()} == {m[0]: i for i, m in enumerate(LIFT_MOTORS)}
    config = yaml.safe_load((MODEL_FILE.parents[4] / "aircraft_configs" / "pt15.yaml").read_text())
    lift = config["propulsion"]["lift"] if "propulsion" in config else config["lift"]
    nodes = {node["name"]: node for node in glb_json()["nodes"]}
    for (location, motor, node), position, sign, spin in zip(LIFT_MOTORS, lift["positions_body_m"],
                                                           lift["reaction_torque_signs"], viewer_config({})["liftSpin"]):
        x, _, z = body_to_viewer(position)
        assert node == f"M{motor}_{location}_prop"
        assert nodes[node]["translation"][0] == pytest.approx(x, abs=1e-3)
        assert nodes[node]["translation"][2] == pytest.approx(z, abs=1e-3)
        # Reaction torque +1 about body z (down) means the rotor turns about viewer +Y.
        assert spin == sign
    # ArduPilot Quad-X: motors 1 and 2 counter-clockwise from above, 3 and 4 clockwise.
    assert {motor: sign for (_, motor, _), sign in zip(LIFT_MOTORS, lift["reaction_torque_signs"])} == {1: 1, 2: 1, 3: -1, 4: -1}


def test_propulsion_strip_is_spatial_and_uses_the_run_channel_table():
    readout = propulsion_readout(view(row()))
    assert [item["label"] for item in readout["lift"]] == ["Front left · M3", "Front right · M1", "Rear left · M2", "Rear right · M4"]
    # SERVO5 = M1 FR, SERVO6 = M2 RL, SERVO7 = M3 FL, SERVO8 = M4 RR.
    assert [item["pwm"] for item in readout["lift"]] == ["1603 µs", "1601 µs", "1602 µs", "1604 µs"]
    assert [item["command"] for item in readout["lift"]] == ["63 %", "60 %", "62 %", "61 %"]
    assert readout["pusher"]["pwm"] == "1700 µs" and readout["pusher"]["command"] == "40 %"
    assert readout["surfaces"] == {"da": "5.7°", "de": "-2.9°", "dr": "0.6°"}


def test_propulsion_strip_distinguishes_no_signal_failure_absence_and_missing_data():
    pwm = [1500, 1500, 1000, 1500, 0, 1602, 1603, 1604] + [0]*8
    failed = row(pwm=pwm, failure_active=True,
                 control={**row()["control"], "lift_motor_throttles": [0., .61, .62, .63]},
                 commanded_control={**row()["control"]})
    readout = propulsion_readout(view(failed, manifest={**view()["manifest"], "failure": {"kind": "lift_fr_out"}}))
    front_right = readout["lift"][1]
    assert front_right["pwm"] == "No PWM signal" and front_right["state"] == "failed" and front_right["command"] == "60 %"
    assert readout["failure"] == "lift_fr_out"
    forward_only = view(row(), manifest={"config": {"channels": {"pusher": {"number": 3}, "aileron": {}}}})
    assert {item["state"] for item in propulsion_readout(forward_only)["lift"]} == {"absent"}
    empty = propulsion_readout(view(None))
    assert {item["command"] for item in empty["lift"]} == {"—"} and empty["surfaces"]["da"] == "—"
    zero = propulsion_readout(view(row(control={"da": 0., "de": 0., "dr": 0., "throttle": 0.})))
    assert zero["surfaces"]["da"] == "0.0°" and zero["pusher"]["command"] == "0 %"


def test_lift_estimates_come_from_the_runs_static_curve_only_when_present(tmp_path):
    aircraft = {"lift_performance_path": "/elsewhere/kde5215xf_220_cf215_dp.csv", "battery_voltage_v": 44.4}
    readout = propulsion_readout(view(row(), manifest={**view()["manifest"], "aircraft": aircraft}))
    assert readout["curve"] and all(item["thrust"].endswith(" N") and item["rpm"] != "—" for item in readout["lift"])
    missing = {**aircraft, "lift_performance_path": "/elsewhere/not_on_this_server.csv"}
    readout = propulsion_readout(view(row(), manifest={**view()["manifest"], "aircraft": missing}))
    assert not readout["curve"] and {item["thrust"] for item in readout["lift"]} == {"—"}


def test_hardware_note_separates_simulated_and_visual_reference_hardware():
    kde = hardware_summary({"lift_motor": {"model": "KDE5215XF-220"}, "lift_propeller": {"model": "KDE-CF215-DP"},
                            "pusher_installed": True, "pusher_estimate": {"motor": {"model": "MAD V8013 PRO IPE 150KV"}}})
    assert not kde["matches"] and "KDE5215XF-220" in kde["lines"][0] and kde["note"]
    # Profile names from the PT1.5 propulsion update (#35).
    pt15_update = hardware_summary({"lift_motor": {"model": "MAD V8013 PRO 150KV"},
                                    "lift_propeller": {"model": "MAD FLUXER PRO 26x7.8 MATT"},
                                    "pusher_estimate": {"motor": {"model": "HOBBYWING PLATINUM 5230SL 380KV"}}})
    assert pt15_update["matches"] and not pt15_update["note"]
    assert "MAD V8013" in pt15_update["visual"] and "5230" in pt15_update["visual"]
    assert hardware_summary({})["lines"][0] == "Simulated lift: none in this model"


def test_horizon_attitude_is_degrees_with_motion_state():
    assert horizon_attitude(view(None)) is None
    attitude = horizon_attitude(view(row(state=[0]*6 + [math.radians(12), math.radians(-3), 0] + [0]*3), active=False))
    assert attitude == {"r": 12.0, "p": -3.0, "m": MOTION["recorded"]}


def test_viewer_config_keeps_cg_and_camera_target_distinct():
    config = viewer_config({"cg_body_xyz_m": [-.04, 0, .065]})
    assert config["cg"] == [0, -.065, .04] and config["target"] == [0, -.02, .28] and config["cgKnown"]
    assert viewer_config({})["cg"] == [0, 0, 0] and not viewer_config({})["cgKnown"]


def glb_json():
    data = MODEL_FILE.read_bytes()
    length = struct.unpack_from("<I", data, 12)[0]
    return json.loads(data[20:20+length])


def test_model_asset_is_the_approved_glb_with_its_pivots():
    data = MODEL_FILE.read_bytes()
    assert hashlib.sha256(data).hexdigest() == MODEL_SHA256
    assert MODEL_URL.endswith(f"?v={MODEL_SHA256[:12]}") and MODEL_URL.split("?")[0].endswith(MODEL_FILE.name)
    magic, version, total = struct.unpack_from("<III", data, 0)
    assert (magic, version, total) == (0x46546C67, 2, len(data))
    nodes = {node["name"]: node for node in glb_json()["nodes"]}
    assert len(nodes) == 21
    pivots = {"AileronL", "AileronR", "RuddervatorL", "RuddervatorR", "M1_FR_prop", "M4_RR_prop", "M2_RL_prop",
              "M3_FL_prop", "Pusher_prop"}
    assert pivots <= set(nodes)
    for name in pivots:
        axis = np.array(nodes[name]["extras"]["axis"])
        assert np.linalg.norm(axis) == pytest.approx(1)
    assert nodes["AileronL"]["extras"]["axis"] == nodes["AileronR"]["extras"]["axis"] == [1, 0, 0]


def test_viewer_component_files_ship_with_the_package():
    gui = fly_view.Path(fly_view.__file__).parent
    for name in ("fly_viewer.js", "fly_horizon.js"):
        source = (gui / name).read_text()
        assert "export default" in source and "eval(" not in source and "innerHTML" not in source


def test_browser_math_and_model_parser_agree_with_the_adapter(tmp_path):
    """Run the viewer's own GLB parser and quaternion helpers with Node, if installed."""
    import shutil
    import subprocess
    node = shutil.which("node")
    if node is None:
        pytest.skip("Node.js is not installed")
    module = tmp_path / "fly_viewer.mjs"
    module.write_text((fly_view.Path(fly_view.__file__).parent / "fly_viewer.js").read_text())
    cases = [(0, 0, 359), (0, 0, 1), (20, 10, 135), (-30, 5, -90)]
    quaternions = [viewer_quaternion(*map(math.radians, case)) for case in cases]
    script = tmp_path / "check.mjs"
    script.write_text(f"""
import {{ readFileSync }} from "node:fs";
import {{ parseGlb, slerp, quatMatrix, headingOf }} from "./fly_viewer.mjs";
const bytes = readFileSync({json.dumps(str(MODEL_FILE))});
const model = parseGlb(bytes.buffer.slice(bytes.byteOffset, bytes.byteOffset + bytes.byteLength));
const q = {json.dumps(quaternions)};
console.log(JSON.stringify({{
  nodes: model.nodes.length,
  pivots: model.nodes.filter((n) => n.axis.some((v) => v !== 0)).map((n) => n.name).sort(),
  mid: slerp(q[0], q[1], 0.5),
  matrices: q.map((x) => Array.from(quatMatrix(x))),
  headings: q.map((x) => headingOf(x, NaN)),
  truncated: (() => {{ try {{ parseGlb(bytes.buffer.slice(bytes.byteOffset, bytes.byteOffset + 100)); return "parsed"; }} catch (e) {{ return e.message; }} }})(),
}}));
""")
    result = json.loads(subprocess.run([node, str(script)], capture_output=True, text=True, check=True, timeout=60).stdout)
    assert result["nodes"] == 21
    assert result["pivots"] == sorted(["AileronL", "AileronR", "RuddervatorL", "RuddervatorR", "M1_FR_prop", "M4_RR_prop",
                                       "M2_RL_prop", "M3_FL_prop", "Pusher_prop"])
    assert result["truncated"] != "parsed"
    # 359 deg -> 1 deg interpolates through north (0 deg), not the long way round.
    assert rotate(result["mid"], NOSE) == pytest.approx((0, 0, -1), abs=1e-9)
    for q, flat, heading, case in zip(quaternions, result["matrices"], result["headings"], cases):
        assert np.array(flat).reshape(3, 3).T == pytest.approx(matrix(q), abs=1e-6)  # column-major
        assert math.degrees(heading) % 360 == pytest.approx(case[2] % 360, abs=1e-6)
