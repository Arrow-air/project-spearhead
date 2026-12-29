"""The simulation's atmosphere: standard troposphere, optionally warmer or colder.

One model for the FDM, trim, SITL and the Flight Deck. Nothing else computes air density.

Standard part (US Standard Atmosphere 1976, up to 11 km), with geopotential height H::

    H = R_E z / (R_E + z)                 z  geometric altitude above mean sea level
    T_isa(H) = 288.15 K - 0.0065 K/m * H
    p_isa(H) = 101325 Pa * (T_isa / 288.15)^n          n = g0 / (R L) = 5.2559

Nonstandard temperature. The visitor gives the air temperature at the airfield, T_0, at elevation
z_0 (geopotential H_0)::

    T(H) = T_0 - 0.0065 K/m * (H - H_0)                the standard lapse rate, shifted
    p(H) = p_isa(H_0) * (T(H) / T_0)^n                 hydrostatic from the airfield upwards
    rho  = p / (R T)

Pressure assumption: the airfield has the standard pressure of its elevation. Its pressure altitude
therefore equals its elevation (QNH 1013.25 hPa); there is no weather pressure input. Temperature
enters the density twice only through physics: once in the gas law, and above the field through the
hydrostatic pressure. It is never applied as an extra correction. With T_0 = T_isa(H_0) the model is
the standard atmosphere at every height.

Pressure and density altitude are the geometric altitudes at which the standard atmosphere has the
same pressure or density. Air is dry: humidity lowers the density by up to about 2.5 % at 35 degC and
saturation, which is not modelled.

The Reynolds number is a diagnostic. The aerodynamic coefficients have no Reynolds-number dimension
(docs/model_reference.md), so it changes no load.
"""

from dataclasses import dataclass
import math

MODEL_VERSION = "isa1976-offset-1"
GAS_CONSTANT = 287.053072      # J/(kg K), dry air; the value ArduPilot 4.7 uses
GRAVITY = 9.80665              # m/s^2
LAPSE_RATE = 0.0065            # K/m (geopotential)
EARTH_RADIUS_M = 6356766.0
SEA_LEVEL_TEMPERATURE_K = 288.15
SEA_LEVEL_PRESSURE_PA = 101325.0
SEA_LEVEL_DENSITY = 1.225      # kg/m^3; reference for density ratio and equivalent airspeed
TROPOPAUSE_M = 11000.0         # geopotential
_N = GRAVITY/(GAS_CONSTANT*LAPSE_RATE)

# Airfield limits. The component data behind them: the lift map is built for 0.45-1.50 kg/m^3
# (lift_motor.py), which covers these airfields with more than 3 km of climb. Temperatures stay within
# the usual -20..45 degC operating range of the motors and speed controllers; colder or hotter air is
# not a modelling problem, but nothing here is known to run in it.
ELEVATION_RANGE_M = (0.0, 3000.0)
TEMPERATURE_RANGE_C = (-20.0, 45.0)

ANKARA_ELEVATION_M = 1125.0    # the test field, from the PT1 DataFlash GPS (September 2026)


def _number(value):
    return isinstance(value, (int, float)) and not isinstance(value, bool) and math.isfinite(value)


def geopotential(altitude_m):
    return EARTH_RADIUS_M*altitude_m/(EARTH_RADIUS_M+altitude_m)


def geometric(geopotential_m):
    return EARTH_RADIUS_M*geopotential_m/(EARTH_RADIUS_M-geopotential_m)


def isa_temperature_k(altitude_m):
    return SEA_LEVEL_TEMPERATURE_K-LAPSE_RATE*geopotential(altitude_m)


def isa_temperature_c(altitude_m):
    return isa_temperature_k(altitude_m)-273.15


def isa_pressure_pa(altitude_m):
    return SEA_LEVEL_PRESSURE_PA*(isa_temperature_k(altitude_m)/SEA_LEVEL_TEMPERATURE_K)**_N


def isa_density(altitude_m):
    return isa_pressure_pa(altitude_m)/(GAS_CONSTANT*isa_temperature_k(altitude_m))


def pressure_altitude_m(pressure_pa):
    """Standard-atmosphere altitude with this pressure."""
    ratio = (pressure_pa/SEA_LEVEL_PRESSURE_PA)**(1/_N)
    return geometric(SEA_LEVEL_TEMPERATURE_K*(1-ratio)/LAPSE_RATE)


def density_altitude_m(density):
    """Standard-atmosphere altitude with this density."""
    sea_level = SEA_LEVEL_PRESSURE_PA/(GAS_CONSTANT*SEA_LEVEL_TEMPERATURE_K)
    ratio = (density/sea_level)**(1/(_N-1))
    return geometric(SEA_LEVEL_TEMPERATURE_K*(1-ratio)/LAPSE_RATE)


def dynamic_viscosity(temperature_k):
    """Sutherland's law with the constants of the 1976 standard atmosphere, Pa s."""
    return 1.458e-6*temperature_k**1.5/(temperature_k+110.4)


def equivalent_airspeed(true_airspeed, density):
    return true_airspeed*math.sqrt(density/SEA_LEVEL_DENSITY)


@dataclass(frozen=True)
class AirState:
    """The air at one altitude."""

    altitude_amsl_m: float
    temperature_k: float
    pressure_pa: float
    density: float

    @property
    def density_ratio(self):
        return self.density/SEA_LEVEL_DENSITY

    def reynolds(self, true_airspeed, length_m):
        return self.density*true_airspeed*length_m/dynamic_viscosity(self.temperature_k)

    def as_dict(self):
        """Derived values for manifests and the Flight Deck."""
        return {"altitude_amsl_m": self.altitude_amsl_m, "temperature_c": self.temperature_k-273.15,
                "pressure_pa": self.pressure_pa, "density_kg_m3": self.density,
                "density_ratio": self.density_ratio,
                "pressure_altitude_m": pressure_altitude_m(self.pressure_pa),
                "density_altitude_m": density_altitude_m(self.density)}


@dataclass(frozen=True)
class Atmosphere:
    """The air over one airfield. ``temperature_c`` is the airfield temperature; ``None`` is standard."""

    elevation_m: float = ANKARA_ELEVATION_M
    temperature_c: float | None = None

    def __post_init__(self):
        low, high = ELEVATION_RANGE_M
        if not _number(self.elevation_m) or not low <= self.elevation_m <= high:
            raise ValueError(f"Airfield elevation must be {low:g}–{high:g} m AMSL")
        low, high = TEMPERATURE_RANGE_C
        if self.temperature_c is not None and (not _number(self.temperature_c) or not low <= self.temperature_c <= high):
            raise ValueError(f"Airfield temperature must be {low:g} to {high:g} °C".replace("-", "−"))
        field_h = geopotential(self.elevation_m)
        field_t = isa_temperature_k(self.elevation_m) if self.temperature_c is None else self.temperature_c+273.15
        # Constants of T(H) = a - L H and rho(H) = b T^(n-1); evaluated several times per physics frame.
        object.__setattr__(self, "_a", field_t+LAPSE_RATE*field_h)
        object.__setattr__(self, "_p", isa_pressure_pa(self.elevation_m)/field_t**_N)
        object.__setattr__(self, "_b", isa_pressure_pa(self.elevation_m)/(field_t**_N*GAS_CONSTANT))

    @property
    def isa_offset_k(self):
        return 0. if self.temperature_c is None else self.temperature_c+273.15-isa_temperature_k(self.elevation_m)

    def _temperature_k(self, height_m):
        altitude = self.elevation_m+height_m
        if altitude > 11019.:    # geometric altitude of the tropopause
            raise ValueError("The atmosphere model ends at 11 km")
        return self._a-LAPSE_RATE*(EARTH_RADIUS_M*altitude/(EARTH_RADIUS_M+altitude))

    def density(self, height_m=0.):
        """Density at a height above the airfield, kg/m^3."""
        return self._b*math.pow(self._temperature_k(height_m), _N-1)

    def at(self, height_m=0.):
        temperature = self._temperature_k(height_m)
        pressure = self._p*math.pow(temperature, _N)
        return AirState(self.elevation_m+height_m, temperature, pressure, self.density(height_m))

    def as_config(self):
        """The selection, as a SITL setup stores it."""
        return {"elevation_m": float(self.elevation_m),
                "temperature_c": "isa" if self.temperature_c is None else float(self.temperature_c)}

    @classmethod
    def from_config(cls, data):
        if not isinstance(data, dict) or set(data) != {"elevation_m", "temperature_c"}:
            raise ValueError("An atmosphere needs elevation_m and temperature_c (a number or 'isa')")
        temperature = data["temperature_c"]
        return cls(data["elevation_m"], None if temperature == "isa" else temperature)

    def record(self):
        """What a run manifest stores to reproduce and describe this atmosphere."""
        return {"model_version": MODEL_VERSION, **self.as_config(), "isa_offset_k": self.isa_offset_k,
                "temperature_model": "airfield temperature with the standard lapse rate of 6.5 K/km",
                "pressure_assumption": "standard pressure at the airfield elevation (QNH 1013.25 hPa), hydrostatic above",
                "humidity": "dry air", "density_model": "continuous with the aircraft's altitude",
                "airfield": self.at(0.).as_dict()}


@dataclass(frozen=True)
class Preset:
    label: str
    elevation_m: float
    temperature_c: float | None


PRESETS = {
    "sea_level": Preset("Sea level · ISA", 0., None),
    "ankara": Preset("Ankara · ISA", ANKARA_ELEVATION_M, None),
    "ankara_hot": Preset("Ankara · hot day", ANKARA_ELEVATION_M, 35.),
    "high_altitude": Preset("High altitude · ISA", 2000., None),
}
DEFAULT_PRESET = "ankara"
CUSTOM = "custom"
