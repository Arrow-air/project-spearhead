"""Load aircraft hardware profiles without duplicating the simulation engine."""

from __future__ import annotations

from dataclasses import dataclass, field, fields, replace
import hashlib
from pathlib import Path
from typing import Any

import numpy as np

from ._fastmath import clip_scalar
import yaml

FDM_ROOT = Path(__file__).resolve().parents[1]
AIRCRAFT_CONFIGS = FDM_ROOT / "aircraft_configs"
AERODYNAMIC_CONFIGS = FDM_ROOT / "aerodynamic_configs"
# The PT1.5 profile the tools and the Flight Deck fly. ``pt15`` is the profile of 21 November 2026
# (380 KV pusher, 22 kg, October tail); it stays unchanged so that older setups and recordings keep
# their aircraft. Nothing falls back from one to the other.
DEFAULT_AIRCRAFT = "pt15_190kv"
PT15_PROFILES = (DEFAULT_AIRCRAFT, "pt15")


def aerodynamic_options() -> dict[str, str]:
    return {data["id"]: data["label"] for path in sorted(AERODYNAMIC_CONFIGS.glob("*.yaml"))
            for data in [yaml.safe_load(path.read_text())]}


def select_aerodynamics(params, dataset_id: str):
    """Select a versioned aerodynamic dataset independently of the hardware.

    The flight density stays the profile's when the profile sets one.
    """
    from .aerodb import load_aerodynamic_database_cached
    from .deflections import load_deflection_database_cached

    if dataset_id not in aerodynamic_options():
        raise ValueError(f"Unknown aerodynamic dataset: {dataset_id}")
    if params.tail_increment is not None:
        from .tail_incidence import DATASET
        if dataset_id != DATASET:
            raise ValueError(f"The -2 deg tail increments belong to the {DATASET} database")
    path = AERODYNAMIC_CONFIGS / f"{dataset_id}.yaml"
    data = yaml.safe_load(path.read_text())
    database_path = (path.parent / data["path"]).resolve()
    database = load_aerodynamic_database_cached(database_path)
    deflection_path = data.get("deflection_path")
    deflection_path = None if deflection_path is None else (path.parent / deflection_path).resolve()
    if deflection_path is not None:
        load_deflection_database_cached(deflection_path, database.reference)
    return replace(params, aero_dataset_id=dataset_id,
                   aero_database_version=data["version"], aero_database_path=database_path,
                   deflection_database_path=deflection_path, aerodb_reference=database.reference,
                   rho=params.rho if params.rho_from_profile else database.reference.rho,
                   Sref=database.reference.S,
                   bref=database.reference.b, cref=database.reference.c,
                   geometry_version=data["geometry_version"],
                   geometry=replace(params.geometry, **data.get("geometry", {})))


@dataclass(frozen=True)
class BatterySpec:
    cells: int = 12
    voltage_v: float = 44.4
    capacity_ah: float = 22.0
    mass_kg: float = 3.709

    def __post_init__(self) -> None:
        if self.cells <= 0 or not np.isfinite(self.voltage_v) or self.voltage_v <= 0:
            raise ValueError("Battery cells and voltage must be positive")


@dataclass(frozen=True)
class LiftSystem:
    motor: dict[str, Any] = field(default_factory=dict)
    esc: dict[str, Any] = field(default_factory=dict)
    propeller: dict[str, Any] = field(default_factory=dict)
    positions_body_m: tuple[tuple[float, float, float], ...] = ()
    reaction_torque_signs: tuple[int, ...] = ()
    # One of: a bench curve valid at the profile's one density, or the motor and propeller fit that
    # lift_motor.py solves at any density.
    performance_path: Path | None = None
    performance_model_path: Path | None = None

    def __post_init__(self) -> None:
        if self.performance_path is not None and self.performance_model_path is not None:
            raise ValueError("Configure a fixed-density lift curve or a lift performance model, not both")
        positions = np.asarray(self.positions_body_m, dtype=float)
        if positions.ndim != 2 or positions.shape[1] != 3 or not np.all(np.isfinite(positions)):
            raise ValueError("Lift rotor positions must have shape (N, 3) and be finite")
        if len(self.reaction_torque_signs) != len(positions) or any(
            sign not in (-1, 1) for sign in self.reaction_torque_signs
        ):
            raise ValueError("Each lift rotor needs a reaction torque sign of -1 or +1")


@dataclass(frozen=True)
class PusherSystem:
    motor: dict[str, Any]
    esc: dict[str, Any]
    propeller: dict[str, Any]
    performance_path: Path
    equivalent_resistance_ohm: float
    esc_efficiency: float = 0.97
    voltage_min_v: float = 36.0
    voltage_max_v: float = 50.4
    max_current_a: float = 77.8
    max_input_power_w: float = 3569.0
    sustainable_current_a: float = 24.0
    # No measured thrust line or rotation direction supplied: use CG-aligned
    # thrust and omit reaction torque until installation data is available.
    position_body_m: tuple[float, float, float] | None = None
    reaction_torque_sign: int = 0
    # Option id and label when a profile offers several pusher motors.
    option: str = "default"
    label: str = ""
    # What the current limit means for this motor (MAD: sustainable rating; KDE: 180 s rating).
    current_limit_label: str = "sustainable current"
    # Optional ESC throttle-to-voltage-fraction map over battery voltage; None means duty = throttle.
    throttle_duty_map: dict[str, Any] | None = None
    # Fraction of the ESC throttle range reached at 100 % commanded throttle. A value
    # below 1 is a hard output limit set by the pusher servo endpoint (SERVOn_MAX),
    # which applies in every flight mode; commanded throttle is scaled by it.
    output_limit: float = 1.0

    def __post_init__(self):
        positive = [self.equivalent_resistance_ohm, self.voltage_min_v, self.voltage_max_v,
                    self.max_current_a, self.max_input_power_w, self.sustainable_current_a,
                    self.motor["kv_rpm_per_v"], self.propeller["diameter_in"], self.propeller["max_rpm"]]
        if not np.all(np.isfinite(positive)) or min(positive) <= 0:
            raise ValueError("Pusher constants must be finite and positive")
        if (not 0 < self.esc_efficiency <= 1 or self.voltage_min_v >= self.voltage_max_v
                or not 0 <= self.motor["no_load_current_a"] < self.max_current_a
                or not self.sustainable_current_a <= self.max_current_a <= self.esc["continuous_current_a"]):
            raise ValueError("Invalid pusher voltage, efficiency or current limits")
        if self.position_body_m is not None and (np.shape(self.position_body_m) != (3,)
                                                 or not np.all(np.isfinite(self.position_body_m))):
            raise ValueError("Pusher position must contain three finite values")
        if not np.isfinite(self.output_limit) or not 0 < self.output_limit <= 1:
            raise ValueError("Pusher output limit must be in (0, 1]")
        if self.reaction_torque_sign not in (-1, 0, 1):
            raise ValueError("Pusher reaction torque sign must be -1, 0 or +1")
        if self.throttle_duty_map is not None:
            table = self.throttle_duty_map
            voltages, throttles = np.asarray(table["voltages_v"], float), np.asarray(table["throttles"], float)
            duty = np.asarray(table["duty"], float)
            if (duty.shape != (len(voltages), len(throttles)) or np.any(np.diff(voltages) <= 0)
                    or np.any(np.diff(throttles) <= 0) or throttles[0] <= 0 or throttles[-1] != 1
                    or not np.all((duty > 0) & (duty <= 1)) or np.any(np.diff(duty, axis=1) <= 0)):
                raise ValueError("Pusher throttle-duty map must be increasing, in (0, 1] and end at throttle 1")

    def duty(self, throttle: float, voltage_v: float) -> float:
        """Voltage fraction applied to the motor for a commanded throttle."""
        throttle = clip_scalar(throttle, 0, 1) * self.output_limit
        if self.throttle_duty_map is None:
            return throttle
        table = self.throttle_duty_map
        voltage = float(np.clip(voltage_v, table["voltages_v"][0], table["voltages_v"][-1]))
        column = [np.interp(throttle, [0., *table["throttles"]], [0., *row]) for row in table["duty"]]
        return float(np.interp(voltage, table["voltages_v"], column))


def aircraft_options() -> dict[str, str]:
    """Return the bundled profiles for UI/CLI selection."""
    options = {}
    for path in sorted(AIRCRAFT_CONFIGS.glob("*.yaml")):
        data = yaml.safe_load(path.read_text())
        options[data["id"]] = data["label"]
    return options


# Damping/cross-rate terms a profile may override; static and control terms come from the AeroDB.
RATE_DERIVATIVES = frozenset({"Clp", "Clr", "Cmq", "Cnp", "Cnr"})


def _pusher_options(pusher: dict) -> tuple[dict[str, dict], str | None]:
    """Return {option id: estimate block} and the profile's selected option."""
    if "options" in pusher:
        options = {str(key): dict(value) for key, value in pusher["options"].items()}
        selected = str(pusher.get("selected", next(iter(options))))
        if selected not in options:
            raise ValueError(f"Selected pusher option {selected!r} is not defined")
        return options, selected
    if pusher.get("estimate"):
        return {"default": dict(pusher["estimate"])}, "default"
    return {}, None


def pusher_options(name_or_path: str | Path = DEFAULT_AIRCRAFT) -> dict[str, str]:
    """Pusher option ids and labels offered by a profile (empty when it has none)."""
    path = Path(name_or_path)
    if not path.is_file():
        path = AIRCRAFT_CONFIGS / f"{name_or_path}.yaml"
    pusher = (yaml.safe_load(path.read_text()).get("propulsion") or {}).get("pusher", {})
    options, _ = _pusher_options(pusher)
    return {key: str(value.get("label") or value.get("motor", {}).get("model", key)) for key, value in options.items()}


def selected_pusher_option(name_or_path: str | Path = DEFAULT_AIRCRAFT) -> str | None:
    """The pusher option a profile selects by default (None when it has no pusher estimate)."""
    path = Path(name_or_path)
    if not path.is_file():
        path = AIRCRAFT_CONFIGS / f"{name_or_path}.yaml"
    pusher = (yaml.safe_load(path.read_text()).get("propulsion") or {}).get("pusher", {})
    return _pusher_options(pusher)[1]


def load_aircraft_config(name_or_path: str | Path = "reference_design", *, aerodynamics: str | None = None,
                         pusher: str | None = None):
    """Build independent parameters from a bundled profile or a YAML file.

    Relative AeroDB and propulsion paths are resolved against the profile's
    directory. Geometry changes and new databases remain explicit profile inputs.
    ``pusher`` selects one of the profile's pusher options (default: the profile's choice).
    """
    from .params import AeroDerivatives, AircraftGeometry, AircraftParams

    path = Path(name_or_path)
    if not path.is_file():
        path = AIRCRAFT_CONFIGS / f"{name_or_path}.yaml"
    data = yaml.safe_load(path.read_text())
    allowed = {"id", "label", "description", "aircraft", "geometry", "aerodynamics", "battery", "propulsion", "atmosphere"}
    if not isinstance(data, dict) or set(data) - allowed:
        raise ValueError(f"Invalid aircraft profile: {path}")
    values = dict(data.get("aircraft", {}))
    allowed_params = {"mass", "inertia", "cg_body_xyz", "rho"}
    if set(values) - allowed_params:
        raise ValueError("Unsupported aircraft parameter in profile")
    for key in ("inertia", "cg_body_xyz"):
        if key in values:
            values[key] = np.asarray(values[key], dtype=float)
    if "rho" in values:
        if not np.isfinite(values["rho"]) or values["rho"] <= 0:
            raise ValueError("Aircraft flight density must be positive")
        values["rho_from_profile"] = True
    if "mass" in values and (not np.isfinite(values["mass"]) or values["mass"] <= 0):
        raise ValueError("Aircraft mass must be positive")
    if "cg_body_xyz" in values and (values["cg_body_xyz"].shape != (3,) or not np.all(np.isfinite(values["cg_body_xyz"]))):
        raise ValueError("Aircraft CG must contain three finite values")
    if "inertia" in values:
        inertia = values["inertia"]
        if inertia.shape != (3, 3) or not np.all(np.isfinite(inertia)) or not np.allclose(inertia, inertia.T) or np.min(np.linalg.eigvalsh(inertia)) <= 0:
            raise ValueError("Aircraft inertia must be symmetric positive definite with shape (3, 3)")
    geometry = data.get("geometry", {})
    if set(geometry) - {item.name for item in fields(AircraftGeometry)}:
        raise ValueError("Unsupported aircraft geometry field")
    aero = data.get("aerodynamics", {})
    rates = aero.get("rate_derivatives")
    if rates is not None:
        if not isinstance(rates, dict) or set(rates) - RATE_DERIVATIVES:
            raise ValueError(f"Profile rate derivatives must be a subset of {sorted(RATE_DERIVATIVES)}")
        rates = {key: float(value) for key, value in rates.items()}
        if not np.all(np.isfinite(list(rates.values()))):
            raise ValueError("Profile rate derivatives must be finite")
        values["aero"] = replace(AeroDerivatives(), **rates)
    propulsion = data.get("propulsion", {})
    pusher_block = propulsion.get("pusher", {})
    options, selected = _pusher_options(pusher_block)
    if pusher is not None and pusher not in options:
        raise ValueError(f"Unknown pusher option {pusher!r}; available: {sorted(options)}")
    choice = pusher or selected
    pusher_system = dict(options[choice]) if choice is not None else {}
    if pusher_system:
        pusher_system.setdefault("option", choice)
        pusher_system["performance_path"] = (path.parent / pusher_system["performance_path"]).resolve()
        if pusher_system.get("position_body_m") is not None:
            pusher_system["position_body_m"] = tuple(pusher_system["position_body_m"])
    supply_voltage = pusher_block.get("supply_voltage_v")
    if supply_voltage is not None:
        values["pusher_voltage_v"] = float(supply_voltage)
    lift = dict(propulsion.get("lift", {}))
    for key in ("performance_path", "performance_model_path"):
        if lift.get(key) is not None:
            lift[key] = (path.parent / lift[key]).resolve()
    for key in ("positions_body_m", "reaction_torque_signs"):
        if key in lift:
            lift[key] = tuple(tuple(row) if isinstance(row, list) else row for row in lift[key])
    values.update(
        aircraft_id=str(data["id"]),
        aircraft_label=str(data["label"]),
        aircraft_description=str(data.get("description", "")),
        geometry=AircraftGeometry(**geometry),
        geometry_version=str(aero.get("geometry_version", "preliminary_tail_chord_0.28m")),
        aero_database_version=str(aero.get("version", "adb_v1.1")),
        battery=BatterySpec(**data.get("battery", {})),
        pusher_installed=bool(pusher_block.get("installed", True)),
        pusher_system=PusherSystem(**pusher_system) if pusher_system else None,
        Tmax=float(pusher_block.get("max_thrust_n", 120.0)),
        lift_system=LiftSystem(**lift) if lift else None,
    )
    if "atmosphere" in data:
        if "rho" in values:
            raise ValueError("A profile sets a fixed density or an atmosphere, not both")
        from .atmosphere import Atmosphere
        air = Atmosphere.from_config(data["atmosphere"])
        values.update(atmosphere=air, rho=air.density(0.), rho_from_profile=True)
    if "path" in aero:
        values["aero_database_path"] = (path.parent / aero["path"]).resolve()
        if not values["aero_database_path"].is_file():
            raise ValueError(f"Profile AeroDB file is missing: {values['aero_database_path']}")
    params = AircraftParams(**values)
    dataset_id = aerodynamics or aero.get("dataset")
    params = params if dataset_id is None else select_aerodynamics(params, str(dataset_id))
    if "tail_incidence_deg" in aero:
        params = _set_tail_incidence(params, aero["tail_incidence_deg"])
    if params.pusher_system is not None:
        from .pusher import estimate_pusher
        voltage = params.battery.voltage_v if params.pusher_voltage_v is None else params.pusher_voltage_v
        params = replace(params, Tmax=estimate_pusher(params.pusher_system, voltage,
                                                     1, 0, params.rho)["thrust_n"])
    return params


def _set_tail_incidence(params, degrees):
    """Apply the CFD increments for a physical tail incidence other than the database's."""
    from .tail_incidence import DATASET, minus_two_degrees
    if degrees != -2:
        raise ValueError("Tail incidence increments exist for -2 deg only")
    if params.aero_dataset_id != DATASET:
        raise ValueError(f"The -2 deg tail increments belong to the {DATASET} database")
    reference = params.aerodb_reference
    return replace(params, tail_increment=minus_two_degrees(reference.S, reference.c))


def aircraft_summary(params) -> dict[str, Any]:
    """Record enough profile identity to distinguish saved simulation runs."""
    lift = params.lift_system
    control_data = None
    if params.deflection_database_path is not None:
        from .deflections import load_deflection_database_cached
        database = load_deflection_database_cached(params.deflection_database_path, params.aerodb_reference)
        from .controls import Control
        _, control_data = database.increments_at(0, 0, Control(0, 0, 0, 0))
        control_data = {"coverage": control_data["coverage"], "beta_deg": database.beta_deg,
                        "outside_coverage_policy": "hold endpoint and report",
                        "velocity_policy": "interpolate normalized plane coefficients after flagged alpha hold / bounded deflection extrapolation; hold speed endpoints" if hasattr(database, "planes") else "constant coefficients scaled by dynamic pressure",
                        "combined_surfaces_policy": "measured elevator/rudder residual with bounded interpolation; other combinations additive" if hasattr(database, "interactions") else "add independent increments; interactions unmeasured",
                        "rate_derivatives": "provisional"}
    return {
        "id": params.aircraft_id,
        "label": params.aircraft_label,
        "description": params.aircraft_description,
        "mass_kg": params.mass,
        "cg_body_xyz_m": params.cg_body_xyz.tolist(),
        "inertia_kg_m2": params.inertia.tolist(),
        "rate_derivatives": {key: getattr(params.aero, key) for key in sorted(RATE_DERIVATIVES)},
        "lift_positions_body_m": None if lift is None else [list(row) for row in lift.positions_body_m],
        "tail_chord_m": params.geometry.tail_chord,
        "geometry_version": params.geometry_version,
        "aero_database_version": params.aero_database_version,
        "aero_database_path": str(params.aero_database_path),
        "aero_dataset_id": params.aero_dataset_id,
        "rho_kg_m3": params.rho,
        **({"atmosphere": params.atmosphere.record()} if params.atmosphere is not None else {}),
        "aero_reference_rho_kg_m3": params.aerodb_reference.rho,
        "moment_center_body_xyz_m": params.aerodb_reference.moment_center_body_xyz.tolist(),
        "deflection_database_path": None if params.deflection_database_path is None else str(params.deflection_database_path),
        "control_data": control_data,
        "battery_voltage_v": params.battery.voltage_v,
        **({"lift_voltages_v": params.lift_voltages_v} if params.lift_voltages_v is not None else {}),
        **({"pusher_voltage_v": params.pusher_voltage_v} if params.pusher_voltage_v is not None else {}),
        **({"tail_increment": "-2 deg, local CFD increments (tail_incidence.py)"}
           if params.tail_increment is not None else {}),
        **({"tail_incidence_deg": -2.0} if params.tail_increment is not None else {}),
        "pusher_installed": params.pusher_installed,
        "pusher_max_thrust_n": params.Tmax,
        "pusher_estimate": None if params.pusher_system is None else {
            "motor": params.pusher_system.motor, "esc": params.pusher_system.esc,
            "propeller": params.pusher_system.propeller,
            "performance_path": str(params.pusher_system.performance_path),
            "performance_sha256": hashlib.sha256(params.pusher_system.performance_path.read_bytes()).hexdigest(),
            "equivalent_resistance_ohm": params.pusher_system.equivalent_resistance_ohm,
            "esc_efficiency": params.pusher_system.esc_efficiency,
            "sustainable_current_a": params.pusher_system.sustainable_current_a,
            "max_current_a": params.pusher_system.max_current_a,
            "max_input_power_w": params.pusher_system.max_input_power_w,
            "voltage_range_v": [params.pusher_system.voltage_min_v, params.pusher_system.voltage_max_v],
            "position_body_m": params.pusher_system.position_body_m,
            "reaction_torque_sign": params.pusher_system.reaction_torque_sign,
            "option": params.pusher_system.option,
            "label": params.pusher_system.label,
            "current_limit_label": params.pusher_system.current_limit_label,
            "throttle_duty_map": params.pusher_system.throttle_duty_map,
            "output_limit": params.pusher_system.output_limit,
            "model": "steady motor equilibrium + APC analytical Ct/Cp; provisional",
        },
        "lift_motor": None if lift is None else lift.motor,
        "lift_esc": None if lift is None else lift.esc,
        "lift_propeller": None if lift is None else lift.propeller,
        "lift_performance_path": None if lift is None or lift.performance_path is None else str(lift.performance_path),
        **({"lift_performance_model": {"path": str(lift.performance_model_path),
                                       "sha256": hashlib.sha256(lift.performance_model_path.read_bytes()).hexdigest(),
                                       "model": "static motor and propeller equilibrium at the flight density (lift_motor.py)"}}
           if lift is not None and lift.performance_model_path is not None else {}),
    }
