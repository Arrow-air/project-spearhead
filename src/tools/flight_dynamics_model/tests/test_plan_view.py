"""Plan page presentation model: derived from the backend, never a second definition."""

import json
import math
import shutil
import subprocess
from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest

from spearhead.gui import fly_view, plan_view
from spearhead.gui.flight_setup import (FAILURES, GUST_DURATION_S, GUST_START_S, MIN_DURATION, TRANSITION_CG_X,
                                        TRANSITION_CG_Z, TRANSITION_CGS, FlightSetup, maneuver_options)
from spearhead.sitl import failures
from spearhead.sitl.back_transition import HOVER_MODE, back_transition_command
from spearhead.sitl.doublets import DOUBLETS, doublet_delta, doublet_mode
from spearhead.sitl.hover_doublets import hover_doublet_command, hover_doublet_plan
from spearhead.sitl.transition import transition_command
from spearhead.wind import _horizontal_ned

GUI = Path(fly_view.__file__).parent
SUMMARY = {
    "id": "pt15", "label": "PT1.5 test", "mass_kg": 22.0, "battery_voltage_v": 44.4,
    "cg_body_xyz_m": [-0.04, 0.0, 0.065], "aero_database_version": "db", "geometry_version": "geo",
    "aero_database_path": "/srv/private/database.csv",
    "lift_motor": {"model": "LIFT MOTOR"}, "lift_esc": {"model": "LIFT ESC"},
    "lift_propeller": {"model": "LIFT PROP", "diameter_in": 26.0, "pitch_in": 7.8},
    "pusher_estimate": {"motor": {"model": "PUSHER MOTOR"}, "esc": {"model": "PUSHER ESC"},
                        "propeller": {"model": "APC 20x12", "diameter_in": 20.0, "pitch_in": 12.0},
                        "output_limit": 0.4494, "sustainable_current_a": 80, "option": "x",
                        "performance_path": "/srv/private/pusher.csv"},
}


def setup(**changes):
    base = dict(initial_point="hover80", maneuver="hold", altitude_m=80, duration_s=60)
    base.update(changes)
    return FlightSetup(**base).validate()


# ---------------------------------------------------------------- CG cases

def test_cg_cases_follow_the_backend_definitions_in_order():
    cases = plan_view.cg_cases()
    assert [case["id"] for case in cases] == list(TRANSITION_CGS)
    for case in cases:
        assert case["x_mm"] == pytest.approx(1000*TRANSITION_CG_X[case["id"]])
        assert case["z_mm"] == pytest.approx(1000*TRANSITION_CG_Z)
        assert case["static_margin_pct"] is not None and f"{case['static_margin_pct']:g}" in TRANSITION_CGS[case["id"]]
        assert case["elevator_limited"] == ("elevator-limited" in TRANSITION_CGS[case["id"]])
    assert sum(case["default"] for case in cases) == 1
    # The scale spans the defined cases: aft end 0, forward end 1, ordered by x.
    by_x = sorted(cases, key=lambda case: case["x_mm"])
    assert by_x[0]["position"] == 0 and by_x[-1]["position"] == 1
    assert [case["position"] for case in by_x] == sorted(case["position"] for case in by_x)


def test_cg_margin_parsing_accepts_decimal_labels(monkeypatch):
    monkeypatch.setitem(TRANSITION_CGS, "target40", "PT1.5 target · x −40 mm (SM ≈ 5.5 %, default)")
    assert plan_view.cg_case("target40")["static_margin_pct"] == 5.5


# ---------------------------------------------------------------- motors

def test_motor_markers_use_the_fdm_order_and_ardupilot_numbers():
    markers = plan_view.motor_markers(SUMMARY)
    lift = [m for m in markers if m["kind"] == "lift"]
    # FDM lift order FR, RR, RL, FL is ArduPilot motors 1, 4, 2, 3.
    assert [m["id"] for m in lift] == ["M1", "M4", "M2", "M3"]
    assert [m["location"] for m in lift] == ["Front right", "Rear right", "Rear left", "Front left"]
    assert [failures.LIFT_INDEX[m["failure"]] for m in lift] == [0, 1, 2, 3]
    assert [m["node"] for m in lift] == ["M1_FR_prop", "M4_RR_prop", "M2_RL_prop", "M3_FL_prop"]
    assert markers[-1]["id"] == "P" and markers[-1]["failure"] == "pusher_out"
    for code in FAILURES:
        target = plan_view.failure_target(code)
        if code.startswith("lift_"):
            assert target[0] == f"M{FAILURES[code].split('motor ')[-1][0]}"   # label names the motor number


def test_motor_marker_nodes_sit_at_their_corners_in_the_glb():
    """The viewer anchors labels at these GLB nodes; their body position must match the name."""
    node = shutil.which("node")
    if node is None:
        pytest.skip("Node.js is not installed")
    import tempfile
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        (tmp / "fly_viewer.mjs").write_text((GUI / "fly_viewer.js").read_text())
        (tmp / "check.mjs").write_text(f"""
import {{ readFileSync }} from "node:fs";
import {{ parseGlb }} from "./fly_viewer.mjs";
const bytes = readFileSync({json.dumps(str(fly_view.MODEL_FILE))});
const model = parseGlb(bytes.buffer.slice(bytes.byteOffset, bytes.byteOffset + bytes.byteLength));
console.log(JSON.stringify(Object.fromEntries(model.nodes.map((n) => [n.name, n.origin]))));
""")
        origins = json.loads(subprocess.run([node, str(tmp / "check.mjs")], capture_output=True, text=True, check=True, timeout=60).stdout)
    corner_sign = {"Front right": (1, 1), "Rear right": (-1, 1), "Rear left": (-1, -1), "Front left": (1, -1)}
    centre = np.mean([origins[m["node"]] for m in plan_view.motor_markers(SUMMARY) if m["kind"] == "lift"], axis=0)
    for marker in plan_view.motor_markers(SUMMARY):
        x, y, z = origins[marker["node"]]
        body = np.array([-(z - centre[2]), x - centre[0], -(y - centre[1])])   # viewer -> body (x fwd, y right)
        if marker["kind"] == "lift":
            assert (np.sign(body[0]), np.sign(body[1])) == corner_sign[marker["location"]], marker
        else:
            assert body[0] < -0.3   # the pusher is aft of the lift-rotor centre


# ---------------------------------------------------------------- aircraft panel and export

def test_aircraft_panel_reads_the_configuration_and_states_the_single_pack_model():
    panel = plan_view.aircraft_panel(SUMMARY)
    assert panel["mass_kg"] == 22.0 and panel["voltage_v"] == 44.4
    assert panel["lift"] == {"count": 4, "motor": "LIFT MOTOR", "esc": "LIFT ESC", "propeller": "LIFT PROP", "size": "26×7.8 in"}
    assert panel["pusher"]["output_limit_pct"] == 44.94 and panel["pusher"]["current_limit_a"] == 80
    assert "separate pusher battery" in panel["voltage_note"] and "does not represent" in panel["voltage_note"]
    missing = plan_view.aircraft_panel({})
    assert missing["mass_kg"] is None and missing["lift"]["motor"] is None and missing["pusher"]["output_limit_pct"] is None


def test_plan_export_round_trips_and_carries_no_private_data():
    plan = setup(wind_speed_m_s=4, wind_from_deg=90, gust_m_s=2, failure="lift_fl_out", failure_time_s=30)
    data = plan_view.plan_export(plan, SUMMARY, firmware="4.7.3")
    text = json.dumps(data)
    assert data["format"] == "spearhead-flight-plan" and data["format_version"] == 2
    assert plan_view.plan_from_export(json.loads(text)) == plan
    assert data["described"]["cg_body_xyz_m"] == [TRANSITION_CG_X[plan.cg_case], 0., TRANSITION_CG_Z]
    assert data["described"]["gust"]["start_s"] == GUST_START_S and data["described"]["max_duration_s"] == 600
    assert "/srv" not in text and "path" not in text and "visitor" not in text
    with pytest.raises(ValueError):
        plan_view.plan_from_export({**data, "format_version": 3})


def test_version_1_plan_keeps_its_aircraft_and_gets_no_atmosphere():
    old = {"aircraft": "pt15", "initial_point": "trim22", "maneuver": "hold", "duration_s": 60, "altitude_m": 100, "speed_m_s": 22,
           "cg_case": "target40", "transition_parameters": "first_transition_2026_10_09", "wind_speed_m_s": 0, "wind_from_deg": 0,
           "gust_m_s": 0, "failure": "none", "failure_time_s": 20, "pusher": "hobbywing"}
    plan = plan_view.plan_from_export({"format": "spearhead-flight-plan", "format_version": 1, "setup": old})
    assert (plan.aircraft, plan.pusher, plan.atmosphere, plan.elevation_m, plan.air) == ("pt15", "hobbywing", None, None, None)
    assert "atmosphere" not in plan.config()
    with pytest.raises(ValueError, match="atmosphere"):
        plan_view.plan_from_export({"format": "spearhead-flight-plan", "format_version": 1, "setup": {**old, "aircraft": "pt15_190kv"}})


def test_exported_plan_describes_the_air_with_backend_values():
    plan = setup(atmosphere="custom", elevation_m=900., airfield_temperature_c=28.)
    described = plan_view.plan_export(plan, SUMMARY)["described"]["atmosphere"]
    assert described["elevation_m"] == 900 and described["temperature_c"] == 28 and "QNH" in described["pressure_assumption"]
    assert described["initial"]["density_kg_m3"] == plan.air.density(80.)
    assert described["initial"]["altitude_amsl_m"] == 980


def test_atmosphere_panel_uses_the_start_of_the_flight():
    air = setup(atmosphere="ankara_hot").air
    panel = plan_view.atmosphere_panel(air, 80., true_airspeed=22., chord_m=.457)
    assert panel["altitude_amsl_m"] == 1205 and panel["density_kg_m3"] == air.density(80.)
    assert panel["equivalent_airspeed_m_s"] == pytest.approx(22*(air.density(80.)/1.225)**.5)
    assert panel["reynolds"] == pytest.approx(5.3e5, rel=.02)
    ground = FlightSetup(initial_point="ground", maneuver="takeoff_hover_land", altitude_m=20).validate()
    assert plan_view.start_height(ground) == 0 and plan_view.start_height(setup()) == 80   # the target is not the height
    assert plan_view.isa_offset_text(0.) == "standard temperature" and plan_view.isa_offset_text(-12.34) == "ISA −12.3 °C"


# ---------------------------------------------------------------- failures

def test_failure_options_follow_validation_and_keep_battery_unapproved():
    hover = {o["id"]: o for o in plan_view.failure_options(setup())}
    assert all(hover[code]["available"] for code in ("lift_fr_out", "lift_rr_out", "lift_rl_out", "lift_fl_out"))
    assert hover["pusher_out"]["available"] is False and hover["pusher_out"]["reason"]
    assert hover["battery_low"]["available"] is False
    forward = {o["id"]: o for o in plan_view.failure_options(setup(initial_point="trim22", speed_m_s=22, altitude_m=100))}
    assert forward["pusher_out"]["available"] and not forward["lift_fr_out"]["available"]
    transition = {o["id"]: o for o in plan_view.failure_options(setup(maneuver="transition"))}
    assert transition["pusher_out"]["available"]
    # An invalid rest of the plan leaves availability undecided rather than guessed.
    broken = replace(setup(), duration_s=5)
    assert {o["available"] for o in plan_view.failure_options(broken)} == {None}


def test_incompatible_failures_are_cleared_visibly_and_compatible_ones_kept():
    kept, removed = plan_view.compatible_failure(setup(failure="lift_rl_out"))
    assert removed is None and kept.failure == "lift_rl_out"
    draft = replace(setup(initial_point="trim22", speed_m_s=22, altitude_m=100), failure="lift_rl_out")
    cleared, removed = plan_view.compatible_failure(draft)
    assert cleared.failure == "none" and removed["failure"] == "lift_rl_out" and removed["reason"]


@pytest.mark.parametrize("time_s,ok", [(0, True), (59.9, True), (60, False), (75, False)])
def test_failure_time_must_fall_inside_the_flight(time_s, ok):
    draft = replace(setup(), failure="lift_fr_out", failure_time_s=time_s)
    if ok:
        draft.validate()
        events = plan_view.planned_events(draft)["events"]
        assert events[0]["within"] == "inside" and "scheduled" in events[0]["label"] and "M1" in events[0]["label"]
    else:
        with pytest.raises(ValueError):
            draft.validate()
        assert plan_view.plan_check(ValueError("x"))["level"] == "invalid"


# ---------------------------------------------------------------- sequence and timing

def test_transition_phases_match_the_runner_commands():
    sequence = plan_view.flight_sequence(setup(maneuver="transition"))
    hover, transition, forward = sequence["steps"]
    assert hover["end_s"] == transition["start_s"]
    assert transition_command(hover["end_s"] - 1e-6, 18)[0] == 18
    assert transition_command(transition["start_s"], 18)[0] == 5
    # Requested is not confirmed: no time is invented for the forward phase.
    assert forward["start_s"] is None and "if" in forward["detail"]


def test_back_transition_phases_match_the_runner_commands():
    steps = plan_view.flight_sequence(setup(initial_point="trim22", speed_m_s=22, altitude_m=100,
                                            maneuver="back_transition"))["steps"]
    assert back_transition_command(steps[0]["end_s"] - 1e-6, 5, .5)[0] == 5
    assert back_transition_command(steps[1]["start_s"], 5, .5)[0] == HOVER_MODE


@pytest.mark.parametrize("name", list(DOUBLETS))
def test_hover_doublet_phases_match_the_runner_commands(name):
    steps = plan_view.flight_sequence(setup(maneuver=name))["steps"]
    plan = hover_doublet_plan(name, {"Q_M_THST_HOVER": .5, "Q_A_ANGLE_MAX": 15.})
    settle, excitation, recovery = steps
    assert hover_doublet_command(plan, settle["end_s"] - 1e-6, 18)[0] == 18
    assert hover_doublet_command(plan, excitation["start_s"], 18)[0] == plan["excitation_mode"]
    assert hover_doublet_command(plan, recovery["start_s"], 18)[0] == 18
    assert recovery["start_s"] == plan["recovery_at_s"]


@pytest.mark.parametrize("name", list(DOUBLETS))
def test_forward_doublet_phases_match_the_runner_commands(name):
    steps = plan_view.flight_sequence(setup(initial_point="trim22", speed_m_s=22, altitude_m=100, maneuver=name))["steps"]
    plan = dict(DOUBLETS[name], start_s=10., amplitude=1.)
    plan["recovery_at_s"] = plan["start_s"] + 2*plan["pulse_s"] + 1
    trim, excitation, recovery = steps
    assert doublet_mode(plan, trim["end_s"] - 1e-6) == 5 and doublet_mode(plan, excitation["start_s"]) == 0
    assert doublet_mode(plan, recovery["start_s"]) == 5
    # Both pulses lie inside the input phase; none reaches the recovery.
    assert doublet_delta(plan, plan["start_s"]) > 0 > doublet_delta(plan, plan["start_s"] + plan["pulse_s"])
    assert doublet_delta(plan, excitation["end_s"] - 1e-6) == 0
    assert recovery["start_s"] == plan["recovery_at_s"]


def test_ground_missions_are_qualitative_and_every_maneuver_has_a_sequence():
    ground = plan_view.flight_sequence(setup(initial_point="ground", maneuver="takeoff_hover_land", altitude_m=20))
    assert ground["timed"] is False and all(step["start_s"] is None for step in ground["steps"])
    assert ground["clock"] == "from lift spin-up"
    for point in ("hover80", "trim22", "ground"):
        for maneuver in maneuver_options("pt15", point):
            draft = FlightSetup(initial_point=point, maneuver=maneuver, altitude_m={"hover80": 80, "trim22": 100, "ground": 20}[point],
                                speed_m_s=22 if point == "trim22" else 0, duration_s=max(60, MIN_DURATION.get(maneuver, 15))).validate()
            assert plan_view.flight_sequence(draft)["steps"], (point, maneuver)


@pytest.mark.parametrize("duration,within", [(60, "inside"), (22, "partial"), (20, "outside"), (15, "outside")])
def test_gust_outside_the_flight_is_reported_not_rescheduled(duration, within):
    draft = setup(gust_m_s=3, duration_s=duration, maneuver="hold")
    gust = plan_view.planned_events(draft)["events"][0]
    assert (gust["start_s"], gust["end_s"]) == (GUST_START_S, GUST_START_S + GUST_DURATION_S)
    assert gust["within"] == within
    check = plan_view.plan_check(draft)
    assert (check["level"] == "attention") == (within != "inside")
    assert draft.config()["wind"]["gusts"][0]["start_s"] == GUST_START_S   # the backend timing is untouched


def test_plan_check_separates_blocking_warnings_assumptions_and_info(monkeypatch):
    monkeypatch.setitem(TRANSITION_CGS, "forward0", "Forward · x 0 mm (SM ≈ 14 %, elevator-limited)")
    forward0 = plan_view.plan_check(setup(cg_case="forward0", failure="lift_fr_out"))
    assert forward0["blocking"] == [] and any("elevator" in text for text in forward0["warnings"])
    assert forward0["assumptions"] and any("not told" in text for text in forward0["info"])
    invalid = plan_view.plan_check(ValueError("Duration must be at least 60 s"))
    assert invalid["level"] == "invalid" and invalid["blocking"] == ["Duration must be at least 60 s"]


def test_a_start_the_firmware_cannot_complete_is_refused_before_launch():
    thin = dict(atmosphere="custom", elevation_m=3000., airfield_temperature_c=45., altitude_m=80)
    back = setup(initial_point="trim22", speed_m_s=22, maneuver="back_transition", **thin)
    check = plan_view.plan_check(back)
    assert check["level"] == "invalid"
    assert "17.4 m/s equivalent" in check["blocking"][0] and "at least 22.9 m/s" in check["blocking"][0]
    # The suggested speed is accepted, and nothing else that flies at 22 m/s is refused.
    assert plan_view.plan_check(replace(back, initial_point="custom_trim", speed_m_s=22.9))["level"] != "invalid"
    for other in ("hold", "interactive", "pitch_doublet"):
        assert plan_view.plan_check(replace(back, maneuver=other))["level"] != "invalid"
    assert plan_view.plan_check(setup(initial_point="trim22", speed_m_s=22, altitude_m=80, maneuver="back_transition"))["level"] != "invalid"
    # A recording of such a flight still opens with its own setup.
    assert back.validate() is back


def test_every_note_of_a_plan_appears_once():
    check = plan_view.plan_check(setup(atmosphere="custom", elevation_m=3000., airfield_temperature_c=45., altitude_m=80,
                                       initial_point="trim24", speed_m_s=24, maneuver="back_transition",
                                       failure="lift_rr_out", failure_time_s=12))
    notes = [text for group in ("warnings", "assumptions", "info") for text in check[group]]
    assert len(notes) == len(set(notes)) == 5
    assert sum("standard temperature" in text for text in notes) == 1


def test_overlay_names_the_scheduled_motor_and_the_wind_frame():
    overlay = plan_view.plan_overlay(setup(failure="lift_rr_out", failure_time_s=12, wind_speed_m_s=5, wind_from_deg=270),
                                     SUMMARY, focus="lift")
    assert overlay["failure"]["marker"] == "M4" and "Scheduled" in overlay["failure"]["text"]
    assert overlay["wind"] == {"from_deg": 270.0, "speed_m_s": 5.0, "gust_m_s": 0.0}
    assert overlay["focus"] == "lift" and overlay["editable"] is True
    invalid = plan_view.plan_overlay(ValueError("x"), SUMMARY, cg_key="forward0")
    assert invalid["failure"] is None and invalid["cg"]["x_mm"] == 0   # the CG still shows while the plan is invalid


# ---------------------------------------------------------------- viewer helpers (Node)

def run_viewer(tmp_path, body):
    node = shutil.which("node")
    if node is None:
        pytest.skip("Node.js is not installed")
    (tmp_path / "fly_viewer.mjs").write_text((GUI / "fly_viewer.js").read_text())
    (tmp_path / "check.mjs").write_text('import * as v from "./fly_viewer.mjs";\n' + body)
    return json.loads(subprocess.run([node, str(tmp_path / "check.mjs")], capture_output=True, text=True,
                                     check=True, timeout=60).stdout)


@pytest.mark.parametrize("from_deg", [0, 45, 90, 135, 180, 225, 270, 315, 30, 200])
def test_wind_arrow_follows_the_wind_from_convention(tmp_path, from_deg):
    viewer = run_viewer(tmp_path, f"console.log(JSON.stringify(v.windToward({from_deg})));")
    north, east, down = _horizontal_ned(1., from_deg)
    expected = [east, -down, -north]   # NED -> viewer (east, up, south)
    assert viewer == pytest.approx(expected, abs=1e-12)
    cardinal = {0: (0, 0, 1), 90: (-1, 0, 0), 180: (0, 0, -1), 270: (1, 0, 0)}   # from N: toward S (+Z)
    if from_deg in cardinal:
        assert viewer == pytest.approx(cardinal[from_deg], abs=1e-12)


def test_planning_projection_matches_the_vertex_shader(tmp_path):
    """Markers use the shader's projection: attitude about the CG, then the camera basis."""
    camera = {"right": [-1, 0, 0], "up": [0, 1, 0], "cam": [0, 0, -1], "scale": 0.4, "aspect": 1.5}
    frame = {"cg": [0.1, -0.05, 0.02], "target": [0, -0.02, 0.28], "shift": 0.1}
    points = [[0.7, 0.1, -0.6], [-0.5, 0.0, 0.8]]
    result = run_viewer(tmp_path, f"""
const camera = {json.dumps(camera)}, frame = {json.dumps(frame)};
console.log(JSON.stringify({json.dumps(points)}.map((p) => v.projectModelPoint(p, frame, camera, 800, 600))));
""")
    for p, screen in zip(points, result):
        d = np.subtract(np.subtract(p, frame["cg"]), frame["target"])
        x = (1 + d @ camera["right"]*camera["scale"])*400
        y = (1 - (d @ camera["up"]*camera["scale"]*camera["aspect"] + frame["shift"]))*300
        assert (screen["x"], screen["y"]) == pytest.approx((x, y))


def test_marker_labels_stay_inside_and_apart(tmp_path):
    points = [{"x": 400 + dx, "y": 300 + dy, "text": "M1"} for dx, dy in ((2, 1), (3, 2), (-1, 3), (1, -2))]
    placed = run_viewer(tmp_path, f"console.log(JSON.stringify(v.placeLabels({json.dumps(points)}, 800, 600)));")
    for i, a in enumerate(placed):
        assert 0 < a["lx"] < 800 and 0 < a["ly"] < 600
        for b in placed[i+1:]:
            assert abs(a["lx"] - b["lx"]) >= 20 or abs(a["ly"] - b["ly"]) >= 20


def test_body_axes_are_forward_right_down(tmp_path):
    axes = run_viewer(tmp_path, "console.log(JSON.stringify(v.BODY_AXES));")
    assert {name: tuple(fly_view.body_to_viewer(unit)) for name, unit in
            (("x", (1, 0, 0)), ("y", (0, 1, 0)), ("z", (0, 0, 1)))} == {name: tuple(d) for name, d, _ in axes}


def test_plan_page_assets_have_no_new_dependencies():
    css = (GUI / "plan_theme.css").read_text()
    assert "@import" not in css and "url(" not in css
    source = (GUI / "fly_viewer.js").read_text()
    assert "innerHTML" not in source and "\nimport " not in source


def test_duration_limits_shown_in_plan_are_the_validation_limits():
    assert setup(duration_s=plan_view.MAX_DURATION_S).duration_s == 600
    with pytest.raises(ValueError):
        setup(duration_s=plan_view.MAX_DURATION_S + 1)
    for maneuver, minimum in MIN_DURATION.items():
        if maneuver in maneuver_options("pt15", "hover80"):
            with pytest.raises(ValueError):
                setup(maneuver=maneuver, duration_s=minimum - 1)
            assert setup(maneuver=maneuver, duration_s=minimum).duration_s == minimum


def test_fly_motor_rows_name_the_right_motor():
    """Fly's propulsion rows (seen from above) follow the FDM order through LIFT_DISPLAY_ORDER."""
    rows = [fly_view.LIFT_MOTORS[i] for i in fly_view.LIFT_DISPLAY_ORDER]
    labels = [f"{corner} · M{number}" for corner, number, _ in rows]
    assert labels == ["FL · M3", "FR · M1", "RL · M2", "RR · M4"]
    source = (GUI / "fly_tables.js").read_text()
    assert source.count('"FL · M3", "FR · M1", "RL · M2", "RR · M4", "Pusher"') == 2
    assert fly_view.LIFT_LOCATIONS["RL"] == "Rear left" and dict((c, n) for c, n, _ in fly_view.LIFT_MOTORS)["RL"] == 2
