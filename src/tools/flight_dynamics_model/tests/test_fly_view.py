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
    assert fly_sample(view(row(), active=False, frozen=True), 1)["m"] == MOTION["frozen"]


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
    assert readout["surfaces"] == {"da": "5.7°", "de": "-2.9°", "dr": "0.6°", "rv_left": "-2.3°", "rv_right": "-3.4°"}
    assert [item["short"] for item in readout["lift"]] == ["FL · M3", "FR · M1", "RL · M2", "RR · M4"]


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


def test_hardware_comparison_uses_structured_metadata_and_never_assumes_a_match():
    # PR #37 profile: KDE lift, MAD pusher.
    kde = hardware_summary({"lift_motor": {"model": "KDE5215XF-220", "kv_rpm_per_v": 220},
                            "lift_propeller": {"model": "KDE-CF215-DP", "diameter_in": 21.5, "pitch_in": 7.3},
                            "pusher_installed": True,
                            "pusher_estimate": {"motor": {"model": "MAD V8013 PRO IPE 150KV", "kv_rpm_per_v": 150},
                                                "propeller": {"model": "APC 20x12 Sport LP20012", "diameter_in": 20.0, "pitch_in": 12.0}}})
    assert kde["status"] == "differs" and not kde["matches"] and kde["note"]
    assert [c["status"] for c in kde["components"]] == ["differs", "differs", "differs", "match"]
    # Profile names and numbers from the PT1.5 propulsion update (#35).
    update = hardware_summary({"lift_motor": {"model": "MAD V8013 PRO 150KV", "kv_rpm_per_v": 150},
                               "lift_propeller": {"model": "MAD FLUXER PRO 26x7.8 MATT", "diameter_in": 26.0, "pitch_in": 7.8},
                               "pusher_estimate": {"motor": {"model": "HOBBYWING PLATINUM 5230SL 190KV", "kv_rpm_per_v": 190},
                                                   "propeller": {"model": "APC 20x12 Sport LP20012", "diameter_in": 20.0, "pitch_in": 12.0}}})
    assert update["status"] == "match" and update["matches"]
    # A match with the visual reference says nothing about the hardware installed on the field aircraft.
    assert "field aircraft" in update["note"] and "verified separately" in update["note"]
    # Same family name but another KV or propeller pitch is a difference, not a match.
    other_kv = hardware_summary({**{"lift_motor": {"model": "MAD V8013 PRO 100KV"}}})
    assert other_kv["components"][0]["status"] == "differs" and other_kv["status"] == "differs"
    # Names without numbers, or nothing at all, are insufficient: never a match, never "absent".
    names_only = hardware_summary({"lift_motor": {"model": "MAD V8013 PRO"}, "lift_propeller": {"model": "FLUXER PRO"}})
    assert names_only["status"] == "insufficient" and not names_only["matches"]
    empty = hardware_summary({})
    assert empty["status"] == "insufficient" and all(c["simulated"] == "not recorded" for c in empty["components"])
    # An explicitly uninstalled pusher is a known difference.
    no_pusher = hardware_summary({"pusher_installed": False})
    assert no_pusher["status"] == "differs" and no_pusher["components"][2]["simulated"] == "not installed in this model"
    assert "MAD V8013" in update["visual"] and "5230" in update["visual"]


PT15_UPDATE = {"lift_motor": {"model": "MAD V8013 PRO 150KV", "kv_rpm_per_v": 150},
               "lift_propeller": {"model": "MAD FLUXER PRO 26x7.8 MATT", "diameter_in": 26.0, "pitch_in": 7.8},
               "pusher_installed": True,
               "pusher_estimate": {"motor": {"model": "HOBBYWING PLATINUM 5230SL 190KV", "kv_rpm_per_v": 190},
                                   "propeller": {"model": "APC 20x12 Sport LP20012", "diameter_in": 20.0, "pitch_in": 12.0}}}


def _with(path, part):
    aircraft = json.loads(json.dumps(PT15_UPDATE))
    target = aircraft
    for key in path[:-1]:
        target = target[key]
    target[path[-1]] = part
    return aircraft


@pytest.mark.parametrize("path, part, component, expected", [
    # Reviewer's false positive: a known structured diameter is never replaced by the model name.
    (("lift_propeller",), {"diameter_in": 24, "model": "FLUXER PRO 26x7.8"}, 1, "conflict"),
    (("lift_propeller",), {"diameter_in": 24, "pitch_in": 7.8, "model": "FLUXER PRO"}, 1, "differs"),
    (("lift_propeller",), {"diameter_in": 26, "model": "FLUXER PRO"}, 1, "unknown"),          # pitch unknown
    (("lift_propeller",), {"pitch_in": 7.8, "model": "FLUXER PRO 26x7.8"}, 1, "match"),        # text fills the gap
    (("lift_propeller",), {"diameter_in": 26, "pitch_in": 8.5, "model": "FLUXER PRO"}, 1, "differs"),
    (("lift_propeller",), {"diameter_in": 26, "model": "FLUXER PRO 26x8.5"}, 1, "differs"),     # mismatch + gap
    (("lift_propeller",), {"diameter_in": 22, "model": "PROP"}, 1, "differs"),                 # mismatch, pitch missing
    (("lift_motor",), {"model": "MAD V8013 PRO"}, 0, "unknown"),                               # missing KV
    (("lift_motor",), {"model": "MAD V8013 PRO", "kv_rpm_per_v": 100}, 0, "differs"),          # incorrect KV
    (("lift_motor",), {"model": "MAD V8013 PRO 150KV", "kv_rpm_per_v": 100}, 0, "conflict"),   # contradicts itself
    (("lift_motor",), {"model": "MAD V80130 150KV", "kv_rpm_per_v": 150}, 0, "differs"),       # similar family name
    (("lift_motor",), {"model": "T-MOTOR V8013 150KV", "kv_rpm_per_v": 150}, 0, "differs"),    # other maker
    (("lift_motor",), {"model": "KDE5215XF-220", "kv_rpm_per_v": 220}, 0, "differs"),          # historic KDE
    (("pusher_estimate", "motor"), {"model": "HOBBYWING PLATINUM FW 5230 190KV"}, 2, "match"),  # KV from text
    (("pusher_estimate", "motor"), {"model": "Hobbywing Platinum FW5230 190KV", "kv_rpm_per_v": 190}, 2, "match"),
    (("pusher_estimate", "motor"), {"model": "KDE5230XF-190", "kv_rpm_per_v": 190}, 2, "differs"),
    (("pusher_estimate", "motor"), {"model": "HOBBYWING 52300 190KV", "kv_rpm_per_v": 190}, 2, "differs"),
    (("pusher_estimate", "motor"), {"model": "MAD V8013 PRO IPE 150KV", "kv_rpm_per_v": 150}, 2, "differs"),
    (("pusher_estimate", "motor"), {"model": "HOBBYWING PLATINUM 5230SL", "kv_rpm_per_v": 300}, 2, "differs"),
    (("pusher_estimate", "propeller"), {"model": "APC 20x12 Sport", "diameter_in": 20, "pitch_in": 10}, 3, "conflict"),
])
def test_hardware_comparison_judges_each_field_on_its_own(path, part, component, expected):
    summary = hardware_summary(_with(path, part))
    assert summary["components"][component]["status"] == expected
    overall = {"match": "match", "differs": "differs", "conflict": "conflict", "unknown": "insufficient"}[expected]
    assert summary["status"] == overall and summary["matches"] == (overall == "match")
    if expected != "match":
        assert summary["note"]


def test_hardware_comparison_of_recorded_manifests():
    """Every bundled profile and every recording that ships with a manifest compares without a false match."""
    from spearhead.aircraft import aircraft_summary, load_aircraft_config
    pt15 = aircraft_summary(load_aircraft_config("pt15", aerodynamics="tail_update_2026_10_07"))
    summary = hardware_summary(pt15)
    lift = pt15.get("lift_motor") or {}
    # The November profile: the lift hardware of today's aircraft, its earlier 380 KV pusher winding.
    assert "V8013" in lift["model"] and summary["status"] == "differs"
    assert [c["name"] for c in summary["components"] if c["status"] != "match"] == ["Pusher motor"]
    assert hardware_summary(aircraft_summary(load_aircraft_config("pt15_190kv")))["status"] == "match"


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
    for name in ("fly_viewer.js", "fly_instruments.js", "fly_tables.js"):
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


def rodrigues(axis, angle, vector):
    axis, vector = np.asarray(axis, float), np.asarray(vector, float)
    return (vector*math.cos(angle) + np.cross(axis, vector)*math.sin(angle)
            + axis*np.dot(axis, vector)*(1 - math.cos(angle)))


def viewer_to_body(vector):
    x, y, z = vector
    return np.array([-z, x, -y])  # inverse of body_to_viewer


RUDDERVATOR_CASES = [(0, 0), (10, 0), (-10, 0), (0, 5), (0, -5), (-15, 5), (-18.8, 0)]


@pytest.mark.parametrize("de,dr", RUDDERVATOR_CASES)
def test_ruddervator_trailing_edges_move_in_the_aerodynamic_sense(de, dr):
    """Left = de + dr, right = de - dr, trailing edge down positive, on the GLB hinge axes.

    Positive elevator moves both trailing edges down (nose-down moment); positive rudder moves
    both trailing edges to the right, so the tail force points left and the nose yaws right.
    """
    from spearhead.gui.fly_view import ruddervator_deflections
    nodes = {node["name"]: node for node in glb_json()["nodes"]}
    left, right = ruddervator_deflections(math.radians(de), math.radians(dr))
    assert math.degrees(left) == pytest.approx(de + dr) and math.degrees(right) == pytest.approx(de - dr)
    moves = {}
    for name, angle in (("RuddervatorL", left), ("RuddervatorR", right)):
        node = nodes[name]
        axis = np.array(node["extras"]["axis"])
        # Trailing-edge point at mid-span: half way along the hinge, 82 mm aft (mesh extent).
        side = -1 if name.endswith("L") else 1
        edge = np.array([side*.181, -.132, .082])
        moves[name] = viewer_to_body(rodrigues(axis, angle, edge) - edge)
    l, r = moves["RuddervatorL"], moves["RuddervatorR"]
    if de == 0 and dr == 0:
        assert np.allclose(l, 0) and np.allclose(r, 0)
        return
    # Down (body +z) for a positive deflection of each surface, up for a negative one.
    for move, angle in ((l, left), (r, right)):
        if abs(angle) > 1e-9:
            assert np.sign(move[2]) == np.sign(angle)
    if dr == 0:
        # Symmetric elevator: equal vertical motion, mirrored sideways motion.
        assert l[2] == pytest.approx(r[2]) and l[1] == pytest.approx(-r[1])
    if de == 0:
        # Antisymmetric rudder: both trailing edges move the same way sideways, toward +y for +dr.
        assert np.sign(l[1]) == np.sign(r[1]) == np.sign(dr)
        assert l[2] == pytest.approx(-r[2], rel=.01)  # opposite vertical motion (equal to first order)


def test_aileron_trailing_edges_follow_the_aileron_command():
    nodes = {node["name"]: node for node in glb_json()["nodes"]}
    da = math.radians(10)
    for name, angle, side in (("AileronL", da, -1), ("AileronR", -da, 1)):
        edge = np.array([side*.5, 0, .111])
        move = viewer_to_body(rodrigues(nodes[name]["extras"]["axis"], angle, edge) - edge)
        # Positive aileron: left trailing edge down, right trailing edge up (positive rolling moment).
        assert np.sign(move[2]) == (1 if name == "AileronL" else -1)


def test_reconstructed_ruddervators_beyond_the_proposed_travel_are_marked():
    readout = propulsion_readout(view(row(control={**row()["control"], "de": math.radians(-25), "dr": math.radians(10)})))
    assert readout["surfaces"]["rv_left"] == "-15.0°"
    assert readout["surfaces"]["rv_right"] == "-35.0° · drawn at -30°"
    missing = propulsion_readout(view(row(control={"da": 0.})))
    assert missing["surfaces"]["rv_left"] == missing["surfaces"]["rv_right"] == "—"
    assert fly_sample(view(row(control={"da": 0.})), 1)["de"] is None


def test_viewer_motion_clock_and_scheduling_with_node(tmp_path):
    """Runs tests/js/fly_viewer_motion.test.mjs: cadences, outages, recovery, reduced motion, scheduling."""
    import shutil
    import subprocess
    node = shutil.which("node")
    if node is None:
        pytest.skip("Node.js is not installed")
    gui = fly_view.Path(fly_view.__file__).parent
    module = tmp_path / "fly_viewer.mjs"
    module.write_text((gui / "fly_viewer.js").read_text())
    script = gui.parents[1] / "tests" / "js" / "fly_viewer_motion.test.mjs"
    result = subprocess.run([node, str(script), str(module)], capture_output=True, text=True, timeout=120)
    assert result.returncode == 0, result.stderr[-2000:]
    summary = json.loads(result.stdout.strip().splitlines()[-1])
    assert summary["reviewerCase"] == {"phase": "waiting", "clock": 0.5}
    for cadence in ("hz10", "hz2", "hz1", "irregular", "slowPace"):
        assert summary[cadence]["finalPhase"] == "waiting" and summary[cadence]["neverAhead"]


def test_instrument_sample_is_truth_in_display_units():
    from spearhead.gui.fly_view import instrument_sample
    assert instrument_sample(view(None), 1) is None
    state = [0, 0, -80, 20, 0, 0, math.radians(10), math.radians(-5), math.radians(-90), math.radians(1), math.radians(2), math.radians(3)]
    sample = instrument_sample(view(row(state=state, true_airspeed_m_s=19.5)), 7)
    assert sample["k"] == 7 and sample["m"] == MOTION["live"] and sample["t"] == 12.5
    assert sample["roll"] == pytest.approx(10) and sample["pitch"] == pytest.approx(-5) and sample["hdg"] == pytest.approx(270)
    assert sample["tas"] == 19.5 and sample["alt"] == 80
    assert (sample["p"], sample["q"], sample["r"]) == pytest.approx((1, 2, 3))
    # Pitched down 5°, flying forward: the aircraft descends; climb is earth-axis, positive up.
    assert sample["climb"] == pytest.approx(-20*math.sin(math.radians(5)), abs=1e-3)
    # TAS is never filled from the inertial velocity.
    without = {key: value for key, value in row(state=state).items() if key != "true_airspeed_m_s"}
    assert instrument_sample(view(without), 1)["tas"] is None
    nan = instrument_sample(view(row(state=[float("nan")]*12)), 1)
    assert nan["roll"] is None and nan["alt"] is None and nan["climb"] is None
    assert instrument_sample(view(row(), active=False), 1)["m"] == MOTION["recorded"]


def test_instrument_seed_is_the_last_ten_seconds_of_recorded_history():
    from spearhead.gui.fly_view import instrument_seed
    history = [{"time_s": 100 + .05*i, "state": (0, 0, -50 - .01*i, 1, 0, 0, 0, 0, math.radians(359 + .1*i) % (2*math.pi), 0, 0, 0),
                "air": (5., None, None)} for i in range(600)]
    seed = instrument_seed({"history": history}, 3)
    rows = seed["rows"]
    assert seed["k"] == 3 and rows[-1][0] >= rows[0][0] + 9.6 and rows[-1][0] - rows[0][0] <= 10 + 1e-9
    assert all(b[0] - a[0] >= .2 - 1e-6 for a, b in zip(rows, rows[1:]))
    assert all(r[1] == 5. for r in rows) and all(0 <= r[3] < 360 for r in rows)
    assert instrument_seed({"history": []}, 1) == {"k": 1, "rows": []}
    broken = instrument_seed({"history": [{"time_s": 1., "state": (0,)*6}]}, 1)
    assert broken["rows"] == [[1., None, None, None, None]]


def test_panel_data_keeps_unavailable_values_unavailable():
    from spearhead.gui.fly_view import panel_data
    data = panel_data(view(row()))
    assert [m["label"] for m in data["lift"]] == ["FL · M3", "FR · M1", "RL · M2", "RR · M4"]
    assert data["lift"][1]["cmd"] == 60 and data["lift"][1]["pwm"] == 1601
    assert all(m["thrust"] is None and m["rpm"] is None for m in data["lift"])      # no curve on this view: unknown, not 0
    assert data["pusher"]["cmd"] == 40 and data["pusher"]["pwm"] == 1700 and data["pusher"]["current"] is None
    failed = row(failure_active=True, control={**row()["control"], "lift_motor_throttles": [0., .61, .62, .63]},
                 commanded_control=row()["control"])
    fr = panel_data(view(failed))["lift"][1]
    assert fr["state"] == "failed" and fr["cmd"] == 60 and fr["out"] == 0
    no_pusher = panel_data(view(row(), manifest={**view()["manifest"], "aircraft": {"pusher_installed": False}}))
    assert no_pusher["pusher"]["state"] == "absent"
    empty = panel_data(view(None))
    assert not empty["row"] and {m["cmd"] for m in empty["lift"]} == {None} and empty["surfaces"][0]["deg"] is None


@pytest.mark.parametrize("estimate, throttle, expected", [
    # PT1.5 (#35): 45 % output limit and no ESC map; the limit is applied once.
    ({"output_limit": .4494, "throttle_duty_map": None}, .8, {"output_limit_pct": 44.94, "limited_pct": 35.95, "duty_pct": 35.95}),
    # Illustration from the review: 80 % command, 70 % limit.
    ({"output_limit": .7, "throttle_duty_map": None}, .8, {"output_limit_pct": 70., "limited_pct": 56., "duty_pct": 56.}),
    # A nonlinear ESC map: duty is not inferred from throttle.
    ({"output_limit": 1., "throttle_duty_map": {"voltages_v": [40, 50], "throttles": [.5, 1], "duty": [[.4, 1], [.3, 1]]}}, .8,
     {"output_limit_pct": 100., "limited_pct": 80., "duty_pct": None}),
    # Older profiles without the field: no limit is assumed.
    ({}, .8, {"output_limit_pct": None, "limited_pct": None, "duty_pct": None}),
])
def test_pusher_details_apply_the_configured_output_limit_once(estimate, throttle, expected):
    from spearhead.gui.fly_view import pusher_details
    details = pusher_details(view(row(control={**row()["control"], "throttle": throttle}),
                                  manifest={**view()["manifest"], "aircraft": {"pusher_estimate": estimate}}))
    assert details["requested_pct"] == details["delivered_pct"] == pytest.approx(100*throttle)
    for key, value in expected.items():
        assert details[key] == (None if value is None else pytest.approx(value, abs=.01)), key
    assert details["duty_note"]


def test_surface_rows_use_recorded_coverage_and_never_invent_ruddervator_coverage():
    from spearhead.gui.fly_view import surface_rows
    coverage = {"elevator": {"deflection_deg": [-15., 15.]}, "aileron": {"deflection_deg": [-30., 30.]}}
    rows = surface_rows(view(row(control={"da": 0., "de": math.radians(-18), "dr": math.radians(2)},
                                 control_coverage={"coverage": coverage, "extrapolated_surfaces": ["elevator"],
                                                   "held_surfaces": [], "within_measured_coverage": False})))
    by_key = {r["key"]: r for r in rows}
    assert by_key["de"]["measured"] == [-15., 15.] and by_key["de"]["flag"] == "extrapolated"
    assert by_key["da"]["measured"] == [-30., 30.] and by_key["da"]["flag"] is None
    assert by_key["dr"]["measured"] is None                     # no rudder coverage recorded: none invented
    assert by_key["rv_left"]["deg"] == pytest.approx(-16) and by_key["rv_right"]["deg"] == pytest.approx(-20)
    assert by_key["rv_left"]["measured"] is None and by_key["rv_left"]["reconstructed"]
    big = {r["key"]: r for r in surface_rows(view(row(control={"da": 0., "de": math.radians(-25), "dr": math.radians(10)})))}
    assert big["rv_left"]["beyond"] is False and big["rv_right"]["beyond"] is True


def test_engineering_values_name_each_speed_and_compare_attitudes():
    from spearhead.gui.fly_view import ENGINEERING_ITEMS, engineering_values
    state = [0, 0, -50, 0, 0, 0, math.radians(2), math.radians(1), math.radians(359), 0, 0, 0]
    values = engineering_values(view(row(state=state, true_airspeed_m_s=5., alpha_deg=3., beta_deg=-1.,
                                         wind_ned_m_s=[-5., 0., 0.]),
                                     estimate={"roll_deg": 1.5, "pitch_deg": 1., "heading_deg": 1.}))
    assert set(values) == {key for key, *_ in ENGINEERING_ITEMS}
    assert values["tas"] == "5.00" and values["groundspeed"] == "0.00" and values["inertial"] == "0.00"
    assert values["alpha"] == "3.00" and values["d_roll"] == "0.50" and values["d_heading"] == "-2.0"
    assert values["wind"] == "5.0 from 0°"
    slow = engineering_values(view(row(true_airspeed_m_s=.4, alpha_deg=80.)))
    assert slow["alpha"] == "—" and slow["output_limit"] == "not recorded"
    assert slow["wind"] == "—"                                  # wind not recorded: no value invented
    assert engineering_values(view(row(wind_ned_m_s=None)))["wind"] == "none set"   # run without a wind model


def test_session_state_distinguishes_the_lifecycle():
    from spearhead.gui.sitl_page import session_state
    truth = {"hold": False}
    cases = [
        (({"status": "READY", "active": False, "run_id": None}, {}), ("READY", "idle")),
        (({"status": "READY", "active": False, "run_id": None}, {"queued": True}), ("QUEUED", "warn")),
        (({"status": "READY", "active": False, "run_id": None}, {"launching": True}), ("STARTING", "warn")),
        (({"status": "STARTING", "active": True, "run_id": "r", "truth": None}, {}), ("STARTING", "warn")),
        (({"status": "BOOTSTRAP HOLD", "active": True, "run_id": "r", "truth": {"hold": True}}, {}), ("HELD", "warn")),
        (({"status": "FREE FLIGHT", "active": True, "run_id": "r", "truth": truth}, {}), ("LIVE", "live")),
        (({"status": "FREE FLIGHT", "active": True, "run_id": "r", "truth": truth, "stale_truth": True}, {}), ("STALE", "critical")),
        (({"status": "STOPPED", "active": True, "run_id": "r", "truth": truth}, {}), ("STOPPING", "warn")),
        (({"status": "PASSED", "active": False, "run_id": "r", "truth": truth}, {"seen_active": True}), ("FINISHED · PASSED", "idle")),
        (({"status": "FAILED", "active": False, "run_id": "r", "truth": truth}, {}), ("RECORDED · NOT PASSED", "idle")),
        (({"status": "ERROR", "active": False, "run_id": "r", "error": "boom"}, {}), ("FAILED", "critical")),
        (({"status": "FREE FLIGHT", "active": True, "run_id": "r", "truth": truth}, {"spectating": True}), ("WATCHING · LIVE", "live")),
    ]
    for (snapshot, options), expected in cases:
        assert session_state(snapshot, **options) == expected, snapshot
    # A recording is never labelled live.
    assert "LIVE" not in session_state({"status": "PASSED", "active": False, "run_id": "r", "truth": truth})[0]


def test_new_component_helpers_with_node(tmp_path):
    """Runs tests/js/fly_panels.test.mjs on fly_instruments.js and fly_tables.js."""
    import shutil
    import subprocess
    node = shutil.which("node")
    if node is None:
        pytest.skip("Node.js is not installed")
    gui = fly_view.Path(fly_view.__file__).parent
    for name in ("fly_instruments", "fly_tables"):
        (tmp_path / f"{name}.mjs").write_text((gui / f"{name}.js").read_text())
    # A real payload from the adapter, decoded by the component.
    from spearhead.gui.fly_view import panel_data, table_payload
    failed = row(failure_active=True, control={**row()["control"], "lift_motor_throttles": [0., .61, .62, .63], "de": -.4},
                 commanded_control=row()["control"], control_coverage={"coverage": {"elevator": {"deflection_deg": [-15., 15.]}},
                                                                    "extrapolated_surfaces": ["elevator"]})
    data = panel_data(view(failed))
    (tmp_path / "payload.json").write_text(json.dumps({"payload": table_payload(data), "expected": data}))
    script = gui.parents[1] / "tests" / "js" / "fly_panels.test.mjs"
    result = subprocess.run([node, str(script), str(tmp_path)], capture_output=True, text=True, timeout=60)
    assert result.returncode == 0, result.stderr[-2000:]
    assert json.loads(result.stdout.strip().splitlines()[-1]) == {"ok": True}


def test_tables_carry_the_verbatim_ruddervator_note():
    from spearhead.gui.fly_view import RUDDERVATOR_NOTE
    source = (fly_view.Path(fly_view.__file__).parent / "fly_tables.js").read_text()
    joined = "".join(part for part in __import__("re").findall(r'"((?:[^"\\]|\\.)*)"', source.split("const RUDDERVATOR_NOTE =")[1].split(";")[0]))
    assert joined == RUDDERVATOR_NOTE


def test_tables_follow_lifecycle_changes_without_a_new_row():
    from spearhead.gui.fly_view import PANEL_INTERVAL_S, panel_data, panel_stamp, panels_due, table_payload
    row = {"hold": False, "time_s": 70.1, "state": [0.]*12, "pwm": [1500]*16,
           "control": {"de": 0., "da": 0., "dr": 0., "throttle": .3, "lift_motor_throttles": [.5]*4}}
    live = {"run_id": "r", "active": True, "status": "FREE FLIGHT", "truth": row, "manifest": {},
            "stale_truth": False, "stale_mavlink": False}
    steps = [("live", live),
             ("stale, same row", {**live, "stale_truth": True, "stale_mavlink": True}),
             ("recovered, same row", live),
             ("finishing, same row", {**live, "finishing": True}),
             ("recorded", {**live, "active": False, "status": "PASSED"}),
             ("stopping", {**live, "status": "STOPPED"}),
             ("failed", {**live, "status": "ERROR", "error": "runner exited"})]
    last, now = [(None,), 0., None], 100.
    for name, view in steps:
        now += .05          # well inside the 4 Hz limit: only a lifecycle change may pass
        stamp = panel_stamp(view, "flight")
        assert panels_due(stamp, last, now, active=view["active"], failure=None), name
        last = [stamp, now, None]
        # Nothing changed: nothing is rebuilt or sent.
        assert not panels_due(panel_stamp(view, "flight"), last, now+1, active=view["active"], failure=None), name
    # The motion state the table styles itself with differs between those steps.
    motions = [table_payload(panel_data(view))["m"] for _, view in steps[:5]]
    assert motions[0] == motions[2] and len({motions[0], motions[1], motions[3]}) == 3


def test_new_rows_alone_keep_the_four_hertz_table_limit():
    from spearhead.gui.fly_view import PANEL_INTERVAL_S, panel_stamp, panels_due
    view = {"run_id": "r", "active": True, "status": "FREE FLIGHT", "manifest": {}, "stale_truth": False, "stale_mavlink": False}
    stamp = lambda t: panel_stamp({**view, "truth": {"hold": False, "time_s": t, "state": [0.]*12}}, "flight")
    last = [stamp(10.), 50., None]
    assert not panels_due(stamp(10.1), last, 50.1, active=True, failure=None)          # 0.1 s later: wait
    assert panels_due(stamp(10.3), last, 50. + PANEL_INTERVAL_S, active=True, failure=None)
    assert panels_due(stamp(10.1), last, 50.1, active=True, failure=True)              # failure: at once
    assert panels_due(panel_stamp({**view, "truth": {"hold": False, "time_s": 10.1}}, "engineering"),
                      last, 50.1, active=True, failure=None)                              # view switch: at once
    assert panels_due(stamp(10.1), last, 50.1, active=False, failure=None)             # recordings are not limited


def test_narrow_header_keeps_the_views_and_moves_secondary_pages_into_a_menu():
    """Browser evidence is in the review package; this guards the rules that produce it."""
    import inspect
    import re
    from pathlib import Path
    from spearhead.gui import app
    css = (Path(app.__file__).parent / "arrow_theme.css").read_text()
    phone = css[css.index("@media (max-width: 600px)"):]
    assert ".fd-nav .fd-nav-secondary, .fd-nav .fd-nav-divider { display: none; }" in phone
    assert re.search(r"\.fd-nav \.fd-nav-more\.q-btn \{ display: inline-flex;", phone)
    narrow = css[css.index("@media (max-width: 480px)"):]
    assert "flex: 1 0 100%" in narrow and "--fd-header-h: 82px" in narrow
    assert css.rindex("@media (max-width: 480px)") > css.rindex("@media (max-width: 490px)")   # wins over the older rule
    # Desktop: the menu button is hidden and nothing else changes.
    assert ".fd-nav .fd-nav-more.q-btn { display: none; }" in css[:css.index("@media")]
    shell = inspect.getsource(app._render_page_shell)
    assert 'aria-label="More pages" aria-haspopup="menu" aria-expanded="false"' in shell
    # The menu holds exactly the secondary routes, which hosted (public) mode does not have.
    assert "if not _public else []" in shell and "for label, target, active in routes:" in shell


def test_default_aircraft_matches_the_visual_reference():
    from spearhead.aircraft import aircraft_summary, load_aircraft_config
    summary = hardware_summary(aircraft_summary(load_aircraft_config("pt15_190kv")))
    assert summary["status"] == "match", summary["lines"]


def test_fly_reads_lift_at_the_recorded_density():
    """The strip's thrust is the FDM's: the run's lift model at the density recorded with the row."""
    from spearhead.aircraft import aircraft_summary, load_aircraft_config
    from spearhead.controls import Control
    from spearhead.gui.fly_view import _lift_curve
    from spearhead.propulsion import lift_propulsion
    params = load_aircraft_config("pt15_190kv")
    summary = aircraft_summary(params)
    commands = (.6, .62, .64, .66)
    for rho in (.95, 1.0981, 1.225):
        curve, voltage = _lift_curve(summary, rho)
        _, _, samples = lift_propulsion(Control(0, 0, 0, 0, lift_motor_throttles=commands), params, rho)
        assert curve.lookup_many(voltage, commands) == samples
        shown = propulsion_readout(view(row(control={"lift_motor_throttles": list(commands), "throttle": 0.}, air_density_kg_m3=rho),
                                        manifest={"aircraft": summary}))
        assert sorted(item["thrust_n"] for item in shown["lift"]) == [round(s["thrust_n"], 1) for s in samples]
    # Without a recorded density, or with other model data, nothing is estimated.
    assert _lift_curve(summary) == (None, None)
    assert _lift_curve({**summary, "lift_performance_model": {**summary["lift_performance_model"], "sha256": "0"}}, 1.1) == (None, None)


def test_earlier_profiles_load_their_own_lift_curve():
    from spearhead.aircraft import aircraft_summary, load_aircraft_config
    from spearhead.gui.fly_view import _lift_curve
    from spearhead.propulsion import load_static_performance
    params = load_aircraft_config("pt15")
    summary = aircraft_summary(params)
    curve, voltage = _lift_curve(summary, 1.2)   # valid at its one density; a row density changes nothing
    direct = load_static_performance(params.lift_system.performance_path)
    assert voltage == params.battery.voltage_v
    for throttle in (.3, .5, .8, 1.):
        assert curve.lookup(voltage, throttle) == direct.lookup(voltage, throttle)
    old = _lift_curve({**summary, "lift_performance_path": "/old/server/kde5215xf_220_cf215_dp.csv"})[0]
    assert old.lookup(voltage, .5)["thrust_n"] != curve.lookup(voltage, .5)["thrust_n"]   # a recording keeps its own curve
    for missing in ({}, {"battery_voltage_v": 44.4}, {**summary, "lift_performance_path": None},
                    {**summary, "lift_performance_path": "/old/server/unknown_motor.csv"}):
        assert _lift_curve(missing) == (None, None)


@pytest.mark.parametrize("cg", [None, [], [0, 0], [0, 0, 0, 0], "0,0,0", {"x": 0}, 0, ["0", 0, 0], [True, 0, 0], [None, 0, 0],
                                [math.nan, 0, 0], [0, math.inf, 0], [0, 0, -math.inf], [10**400, 0, 0], [[0], 0, 0]])
def test_invalid_cg_is_neither_known_nor_drawn(cg):
    config = viewer_config({"cg_body_xyz_m": cg})
    assert config["cgKnown"] is False and config["cg"] == viewer_config({})["cg"] == [0, 0, 0]


@pytest.mark.parametrize("cg,viewer", [([0, 0, 0], [0, 0, 0]), ([0., 0., 0.], [0, 0, 0]), ((-.04, 0, .065), [0, -.065, .04])])
def test_valid_cg_is_known_including_the_origin(cg, viewer):
    config = viewer_config({"cg_body_xyz_m": cg})
    assert config["cgKnown"] is True and config["cg"] == viewer
    assert viewer_config({})["cgKnown"] is False and viewer_config(None)["cgKnown"] is False
