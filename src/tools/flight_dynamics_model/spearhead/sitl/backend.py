"""Deterministic lockstep session; repeated datagrams never advance physics."""

from dataclasses import asdict, replace
import hashlib
import json
import math
import os
from pathlib import Path
import re
import select
import socket
import subprocess
import threading
import time

import numpy as np
import yaml

from . import DATASET, FIRMWARE_COMMIT, FIRMWARE_TAG, FIRMWARE_VERSION, sitl_home
from .actuators import ActuatorMap, Channel
from .integrity import Monitor
from .physics import Physics, full_trim
from .protocol import ServoFrame, encode_sensor
from ..aircraft import PT15_PROFILES, aircraft_summary, load_aircraft_config
from ..atmosphere import Atmosphere, equivalent_airspeed
from ..params import with_atmosphere
from ..propulsion import lift_curve

CONFIG_ROOT = Path(__file__).resolve().parents[2] / "sitl_configs"
# Startup (calibration, EKF, arming, motor start) takes about 50 simulated seconds.
BOOTSTRAP_ALLOWANCE_S = 60.


def default_wall_timeout(duration_s):
    """Host runtime allowance: five times the simulated time including startup.

    Only the host deadline changes; physics and controller timing do not.
    """
    return max(150., 5*(float(duration_s) + BOOTSTRAP_ALLOWANCE_S))


def sha256(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(1024*1024), b""):
            digest.update(block)
    return digest.hexdigest()


def fdm_commit():
    """Model commit for run manifests: the image's build commit, else the Git checkout."""
    built = os.environ.get("FLIGHT_DECK_VERSION", "")
    if built and built != "unknown":
        return built
    try:
        return subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=CONFIG_ROOT, text=True,
                                       stderr=subprocess.DEVNULL).strip()
    except (OSError, subprocess.CalledProcessError):
        return "unknown"


def verify_firmware(path):
    identity = re.findall(rb"ArduPlane V[^\x00\r\n]{1,90}", Path(path).read_bytes())
    expected = f"ArduPlane V{FIRMWARE_VERSION} ({FIRMWARE_COMMIT[:8]})".encode()
    if expected not in identity or any(item not in (expected, f"ArduPlane V{FIRMWARE_VERSION}".encode()) for item in identity):
        raise ValueError(f"SITL executable must identify as {expected.decode()}")
    return {"tag": FIRMWARE_TAG, "source_commit": FIRMWARE_COMMIT,
            "identity": expected.decode(), "binary_sha256": sha256(path)}


# Density of the profiles without an atmosphere (their lift curves are valid at this density only), at
# every altitude, as their recordings were flown. The AeroDB keeps its own reference density (CFD run
# condition).
SITE_RHO = 1.021
AERO_REFERENCE_RHO = 1.092


def check_pusher_endpoints(channel, system):
    """The pusher channel endpoints must reproduce the profile's ESC range and output limit.

    The FDM normalizes pusher PWM over the channel's minimum..maximum and scales it by
    the profile's output limit, so the channel maximum must be the limited endpoint.
    """
    if system is None or "pwm_range_us" not in system.esc:
        return
    low, high = system.esc["pwm_range_us"]
    expected = low+system.output_limit*(high-low)
    if channel.minimum != low or abs(channel.maximum-expected) > 1:
        raise ValueError(f"Pusher channel must span {low}-{expected:.0f} us (ESC {low}-{high} us, "
                         f"output limit {system.output_limit:.0%}); got {channel.minimum}-{channel.maximum} us")


WIND_INITIALIZATION = {
    "air_start": "ambient: present from the air start, before release; ground velocity = trimmed velocity through the air + "
                 "steady wind; heading unchanged",
    "release": "step: still air until release, then the full steady wind at once"}


def load_setup(path=None):
    path = Path(path or CONFIG_ROOT / "fixed_wing_new.yaml").resolve()
    config = yaml.safe_load(path.read_text())
    required = {"firmware", "aircraft", "aerodynamics", "cg_body_xyz_m", "speed_m_s",
                "altitude_m", "max_step_s", "physics_rate_hz", "channels"}
    if not isinstance(config, dict) or not required <= set(config) or set(config)-required-{"control_deflection_policy", "flight_regime", "ground_contact", "hover_trim", "wind", "failure", "pusher", "atmosphere", "post_transition"}:
        raise ValueError("Invalid SITL configuration fields")
    if config["firmware"] != FIRMWARE_TAG or config["aerodynamics"] != DATASET:
        raise ValueError(f"This integration requires {FIRMWARE_TAG} and the new AeroDB")
    cg = np.asarray(config["cg_body_xyz_m"], dtype=float)
    if cg.shape != (3,) or not np.isfinite(cg).all():
        raise ValueError("CG must contain three finite values")
    # Optional pusher option of the profile; default is the profile's selected option.
    params = replace(load_aircraft_config(config["aircraft"], aerodynamics=DATASET, pusher=config.get("pusher")),
                     cg_body_xyz=cg)
    if "atmosphere" in config:
        params = with_atmosphere(params, Atmosphere.from_config(config["atmosphere"]))
        lift_curve(params)   # refuses a lift curve that is valid at one density only
    if params.atmosphere is None:
        params = replace(params, rho=SITE_RHO)
    else:
        config["atmosphere"] = params.atmosphere.as_config()   # recorded even when the profile's default applies
    if (not params.use_aero_database or params.deflection_database_path is None
            or params.aerodb_reference.rho != AERO_REFERENCE_RHO
            or not np.array_equal(params.aerodb_reference.moment_center_body_xyz, [0, 0, 0])):
        raise ValueError("Unexpected AeroDB, deflections, reference density, or source moment center")
    channels = dict(config["channels"])
    if set(channels) not in ({"aileron", "elevator", "rudder", "pusher"},
                             {"aileron", "elevator", "rudder", "pusher", "lift"}):
        raise ValueError("Configure all four conventional actuator mappings explicitly")
    mapping = ActuatorMap(**{k: tuple(Channel(**item) for item in v) if k == "lift" else Channel(**v)
                             for k, v in channels.items()})
    check_pusher_endpoints(mapping.pusher, params.pusher_system)
    policy = config.get("control_deflection_policy", "hold")
    if policy not in ("hold", "linear"):
        raise ValueError("Control deflection policy must be hold or linear")
    from .fbwa_command import POST_TRANSITION
    if config.get("post_transition", POST_TRANSITION[0]) not in POST_TRANSITION:
        raise ValueError(f"post_transition must be one of {', '.join(POST_TRANSITION)}")
    params = replace(params, control_deflection_policy=policy,
                     control_surface_limits_deg=tuple(getattr(mapping, name).travel_deg
                                                      for name in ("elevator", "aileron", "rudder")))
    regime = config.get("flight_regime", "fixed_wing")
    hover_trim = config.get("hover_trim", "collective")
    if hover_trim not in ("collective", "independent_rotors") or ("hover_trim" in config and regime not in ("hover", "ground")):
        raise ValueError("Hover trim must select collective or independent_rotors for a hover or ground start")
    ground = None
    if regime in ("hover", "ground"):
        from ..propulsion import hover_collective, hover_trim_control
        from ..controls import Control
        from ..dynamics import dynamics
        if len(mapping.lift) != 4 or config["speed_m_s"] != 0 or not np.isfinite(config["altitude_m"]) or config["altitude_m"] <= 0:
            raise ValueError("Hover requires four lift channels, zero initial speed and positive altitude")
        state = np.zeros(12)
        state[2] = -config["altitude_m"]
        # Trim for the air where the flight starts: at the initial height, or on the ground.
        rho = params.density_at(0. if regime == "ground" else config["altitude_m"])
        control = (hover_trim_control(params, rho) if hover_trim == "independent_rotors" else
                   Control(0, 0, 0, 0, lift_throttle=hover_collective(params, rho)))
        state[2] = 0. if regime == "ground" else state[2]
        if np.linalg.norm(dynamics(0, state, params, control)[3:]) > 1e-6:
            raise ValueError("Symmetric collective does not balance the configured hover CG")
        if regime == "ground":
            from .ground import GroundContact
            if config["aircraft"] not in PT15_PROFILES or not 3 <= config["altitude_m"] <= 30:
                raise ValueError("Ground start supports PT1 takeoff targets of 3–30 m")
            ground = GroundContact(**config.get("ground_contact", {}))
            state = ground.rest_state(params)
    elif regime == "fixed_wing":
        state, control = full_trim(params, config["speed_m_s"], config["altitude_m"])
    else:
        raise ValueError("Unknown flight regime")
    rate = config["physics_rate_hz"]
    if not isinstance(rate, int) or not 100 <= rate <= 1000:
        raise ValueError("Physics rate must be an integer in [100, 1000] Hz")
    if regime != "ground" and "ground_contact" in config:
        raise ValueError("Ground-contact settings require a ground initial point")
    from .battery import BatteryModel
    from ..wind import WindField
    wind = WindField.from_config(config.get("wind"))
    trimmed = state
    if wind is not None and wind.onset == "air_start":
        if regime != "fixed_wing":
            raise ValueError("Wind from the air start needs an airborne forward start; hover and ground starts use onset release")
        from .physics import inertial_state
        state = inertial_state(trimmed, wind.steady())
    physics = Physics(params, state, hold=regime != "ground", max_step=config["max_step_s"], ground=ground,
                      battery=BatteryModel.from_params(params) if params.lift_system is not None else None,
                      wind=wind)
    physics.trimmed_state = trimmed   # velocity relative to the air; equals the state without an ambient wind
    from .failures import Failure
    physics.failure = Failure.from_config(config.get("failure"))
    if physics.failure is not None and physics.failure.kind.startswith("lift_") and not mapping.lift:
        raise ValueError("Lift-motor failure requires mapped lift motors")
    physics.rate_hz = rate
    manifest = {"config": config, "config_sha256": sha256(path), "aircraft": aircraft_summary(params),
                "database_sha256": sha256(params.aero_database_path),
                "deflections_sha256": sha256(params.deflection_database_path),
                "initial_state": state.tolist(), "trim_control": asdict(control),
                **({"initial_air_relative_velocity_m_s": trimmed[3:6].tolist()} if trimmed is not state else {}),
                "control_model": {"deflection_policy": policy,
                                  "assumed_travel_deg": {name: getattr(mapping, name).travel_deg
                                                         for name in ("elevator", "aileron", "rudder")},
                                  "travel_calibrated": False,
                                  "extrapolation": "continue measured endpoint slopes; alpha/beta held"},
                "failure": None if physics.failure is None else {**physics.failure.as_config(), "time_reference": "seconds after release (ground: after lift spin-up)"},
                "wind": None if wind is None or wind.calm else {**wind.as_config(), "time_reference": "seconds after release (ground: after lift spin-up)",
                                                                 "initialization": WIND_INITIALIZATION[wind.onset],
                                                                 "model": "uniform steady wind plus 1-cosine gusts; no turbulence or shear"},
                "limitations": ["simulation CG (target, not measured); not a physical flight recommendation",
                                "assumed unmeasured servo travel; provisional rates/inertia/pusher",
                                "bootstrap hold is a protocol test, not controlled flight",
                                "AP atmosphere is standard; FDM rho is fixed at 1.021" if params.atmosphere is None else
                                "Firmware barometer, EAS/TAS ratio and motor compensation use the standard atmosphere at "
                                "every airfield temperature; the FDM and the pitot pressure use the selected air"]}
    if params.atmosphere is not None:
        manifest["atmosphere"] = {**params.atmosphere.record(), "home_lat_lon_elevation_m": list(sitl_home(params)),
                                  "initial": params.atmosphere.at(-float(state[2])).as_dict(),
                                  "initial_height_agl_m": -float(state[2]),
                                  "requested_height_agl_m": float(config["altitude_m"])}
    source_root = Path(__file__).resolve().parents[1]
    if ground is not None:
        manifest["ground_contact"] = {"provisional": True, "datum_ned_z_m": 0, **asdict(ground)}
        manifest["limitations"] = [item for item in manifest["limitations"] if "bootstrap" not in item and "simulation CG" not in item]
        manifest["limitations"].append("PT1 CG, inertia and motor coordinates are provisional; simulation does not validate hardware")
        manifest["limitations"].append("Assumed gear footprint/compliance/friction; flat ground only; no rotor ground effect")
    manifest["fdm_source_sha256"] = {str(p.relative_to(source_root)): sha256(p)
                                     for p in sorted(source_root.rglob("*.py"))}
    return physics, mapping, manifest


class Session:
    def __init__(self, physics, mapping):
        self.physics, self.mapping = physics, mapping
        self.peer = self.last_frame = self.last_packet = self.last_reply = None
        self.accepted = self.duplicates = 0
        self.last_record = None
        self.release_requested = threading.Event()
        self.pending_air_start = None
        self.integrity = Monitor(getattr(physics, "rate_hz", 200))

    def air_start(self, state):
        """Queue a logged bootstrap teleport, permitted only before release."""
        state = np.asarray(state, dtype=float)
        if state.shape != (12,) or not np.isfinite(state).all() or state[2] >= 0:
            raise ValueError("Air-start needs a finite airborne 12-state vector")
        if not self.physics.hold or self.release_requested.is_set():
            raise ValueError("Cannot teleport after flight release")
        self.pending_air_start = state.copy()

    def release(self):
        """Explicit one-way transition; applied at the next physics boundary."""
        self.release_requested.set()

    def process(self, packet, peer):
        frame = ServoFrame.decode(packet)
        if self.peer is not None and peer != self.peer:
            raise ValueError("Unexpected UDP peer")
        if self.last_frame is not None:
            delta = (frame.count - self.last_frame.count) & 0xffffffff
            if delta == 0:
                if packet != self.last_packet:
                    raise ValueError("Duplicate counter contains different controls")
                self.duplicates += 1
                return self.last_reply
            if delta != 1:
                # Lockstep cannot skip a frame; restart requires a fresh session.
                raise ValueError("Out-of-order, missing frame, or firmware restart; start a new run")
        control = self.mapping.control(frame.pwm)
        air_start_applied = self.pending_air_start is not None
        if air_start_applied:
            self.physics.begin_air_start(self.pending_air_start)
            self.pending_air_start = None
        released = self.release_requested.is_set() and self.physics.hold
        if released:
            self.physics.hold = False
        # ArduPlane 4.7 JSON advertises its adaptive rate (which tends toward the
        # controller rate). Sensor timestamps own the external physics clock.
        failure = getattr(self.physics, "failure", None)
        commanded = control
        if failure is not None:
            control = failure.apply(control, self.physics)
        sensor = self.physics.advance(1 / getattr(self.physics, "rate_hz", 200), control)
        reply = encode_sensor(sensor)
        self.peer, self.last_frame = peer, frame
        self.last_packet, self.last_reply = packet, reply
        self.accepted += 1
        wind_ned = self.physics.wind_ned(self.physics.time)
        v_air = self.physics.state[3:6].copy()
        if wind_ned is not None:
            from ..rotations import euler_body_to_ned
            v_air -= euler_body_to_ned(*self.physics.state[6:9]).T @ wind_ned
        speed = np.linalg.norm(v_air)
        alpha = float(np.rad2deg(np.arctan2(v_air[2], v_air[0])))
        beta = float(np.rad2deg(np.arcsin(np.clip(v_air[1]/max(speed, 1e-12), -1, 1))))
        from ..deflections import load_deflection_database_cached
        coverage = None
        params = self.physics.params
        rho = params.density_at(-float(self.physics.state[2]))
        if params.deflection_database_path is not None and speed >= 1e-6:
            _, coverage = load_deflection_database_cached(params.deflection_database_path, params.aerodb_reference).increments_at(
                alpha, beta, control, deflection_policy=params.control_deflection_policy,
                limits_deg=params.control_surface_limits_deg, velocity_m_s=float(speed))
        self.last_record = {"frame": frame.count, "advertised_rate_hz": frame.rate,
                            "physics_rate_hz": getattr(self.physics, "rate_hz", 200), "time_s": self.physics.time,
                            "hold": self.physics.hold, "pwm": frame.pwm, "control": asdict(control),
                            "bootstrap_air_start": air_start_applied,
                            "release_applied": released,
                            "state": self.physics.state.tolist(), "sensor": sensor,
                            "control_coverage": coverage,
                            "control_coverage_exceeded": coverage is not None and not coverage["within_measured_coverage"],
                            "alpha_deg": alpha, "beta_deg": beta, "true_airspeed_m_s": float(speed),
                            "equivalent_airspeed_m_s": equivalent_airspeed(float(speed), rho),
                            "air_density_kg_m3": rho,
                            "wind_ned_m_s": None if wind_ned is None else wind_ned.tolist(),
                            "failure_active": failure is not None and failure.active(self.physics),
                            "battery_consumed_mah": None if self.physics.battery is None else self.physics.battery.consumed_ah*1000}
        if params.tail_increment is not None:
            self.last_record["tail_increment_coverage"] = params.tail_increment.coverage(float(speed), alpha)
        if control is not commanded:
            self.last_record["commanded_control"] = asdict(commanded)
        if params.pusher_installed and params.pusher_system is not None:
            from ..propulsion import pusher_performance
            pusher = pusher_performance(control, params, float(v_air[0]), rho)
            self.last_record["pusher"] = {
                "thrust_n": pusher["thrust_n"], "current_a": pusher["current_a"], "rpm": pusher["rpm"],
                "duty": pusher["effective_duty"], "limited": bool(pusher["limited"]),
                "sustainable_current_a": params.pusher_system.sustainable_current_a,
                "current_limit_label": params.pusher_system.current_limit_label,
                "above_sustainable_current": bool(pusher.get("above_sustainable_current", False))}
        if self.physics.ground is not None:
            self.last_record["ground"] = self.physics.ground.loads(self.physics.state)[2]
        return reply


# The firmware waits longer than this for an answer before it repeats a packet (SIM_JSON.cpp).
FIRMWARE_WAIT_S = 1.


def serve(sock, session, output, stop, *, timeout_s=10., duration_s=None, release_file=None):
    """Run the lockstep loop; model data files are loaded once for the whole flight."""
    from .._paths import frozen_data_files
    with frozen_data_files():
        return _serve(sock, session, output, stop, timeout_s=timeout_s, duration_s=duration_s,
                      release_file=release_file)


def _serve(sock, session, output, stop, *, timeout_s=10., duration_s=None, release_file=None):
    """Return on duration/stop; fail explicitly on invalid traffic or silence."""
    sock.settimeout(.2)
    last_rx = time.monotonic()
    waiting = select.poll()
    waiting.register(sock.fileno(), select.POLLIN)
    answered = -math.inf
    with Path(output).open("x") as log:
        while not stop.is_set():
            try:
                packet, peer = sock.recvfrom(256)
            except socket.timeout:
                if time.monotonic() - last_rx > timeout_s:
                    raise TimeoutError("No valid SITL control packet within timeout")
                continue
            received = time.monotonic()
            before = session.accepted
            if release_file is not None and Path(release_file).is_file():
                if Path(release_file).read_text().strip() != "release":
                    raise ValueError("Release file must contain the explicit word 'release'")
                session.release()
            reply = session.process(packet, peer)
            if session.accepted == before:
                # A repeat of the frame that was just answered. The firmware sends it after waiting over a
                # second. Read soon after the answer, it was sent before the answer arrived; followed by
                # another packet, it is out of date. Answering either would leave the firmware one frame
                # behind for good. Only a repeat after a new full wait means that the answer was lost.
                if received-answered > FIRMWARE_WAIT_S and not waiting.poll(0):
                    sock.sendto(reply, peer)
                    answered = time.monotonic()
                    session.integrity.repeats_answered += 1
                else:
                    session.integrity.repeats_covered += 1
                last_rx = time.monotonic()
                continue
            # Repeats that queued up during a slow frame are covered by the one answer sent now.
            while waiting.poll(0):
                following, other = sock.recvfrom(256, socket.MSG_PEEK)
                if other != peer or following != packet:
                    session.integrity.request_ahead(session.physics.time, session.physics.release_time is not None)
                    break
                sock.recvfrom(256)
                session.integrity.repeats_covered += 1
            sock.sendto(reply, peer)
            last_rx = answered = time.monotonic()
            session.integrity.exchanged(received, last_rx, session.physics.time, session.physics.release_time is not None)
            log.write(json.dumps(session.last_record, allow_nan=False) + "\n")
            if duration_s is not None and session.physics.time >= duration_s:
                return
