"""The shared atmosphere: standard values, the nonstandard temperature model and its limits."""

import math
from pathlib import Path

import numpy as np
import pytest

from spearhead import atmosphere as atm
from spearhead.atmosphere import Atmosphere
from spearhead.sitl import ardupilot_isa_density

# US Standard Atmosphere 1976, table I (geometric altitude): m, K, Pa, kg/m^3.
US76 = [(0, 288.150, 101325, 1.2250), (1000, 281.651, 89876, 1.1117), (2000, 275.154, 79501, 1.0066),
        (3000, 268.659, 70121, .90925), (5000, 255.676, 54048, .73643), (10000, 223.252, 26500, .41351)]


@pytest.mark.parametrize("altitude,temperature,pressure,density", US76)
def test_standard_atmosphere_reproduces_the_1976_table(altitude, temperature, pressure, density):
    assert atm.isa_temperature_k(altitude) == pytest.approx(temperature, abs=6e-4)
    assert atm.isa_pressure_pa(altitude) == pytest.approx(pressure, rel=1e-5)
    assert atm.isa_density(altitude) == pytest.approx(density, rel=6e-5)


def test_standard_airfield_is_the_standard_atmosphere_at_every_height():
    for elevation in (0., 1125., 2000., 3000.):
        air = Atmosphere(elevation)
        assert air.isa_offset_k == 0
        for height in (0., 20., 80., 1000., 3000.):
            state = air.at(height)
            assert state.density == pytest.approx(atm.isa_density(elevation+height), rel=1e-12)
            assert state.pressure_pa == pytest.approx(atm.isa_pressure_pa(elevation+height), rel=1e-12)
            # and the density ArduPilot's own atmosphere computes there (1.225 against 101325/(R 288.15))
            assert state.density == pytest.approx(ardupilot_isa_density(elevation+height), rel=2e-6)


@pytest.mark.parametrize("elevation,temperature", [(0., -20.), (0., 45.), (1125., 35.), (3000., 45.), (3000., -20.)])
def test_nonstandard_temperature_obeys_the_gas_law_and_hydrostatics(elevation, temperature):
    air = Atmosphere(elevation, temperature)
    field = air.at(0.)
    # Standard pressure for the elevation; temperature enters the field density through the gas law only.
    assert field.pressure_pa == pytest.approx(atm.isa_pressure_pa(elevation), rel=1e-12)
    assert field.temperature_k == pytest.approx(temperature+273.15, abs=1e-9)
    assert field.density == pytest.approx(field.pressure_pa/(atm.GAS_CONSTANT*(temperature+273.15)), rel=1e-12)
    assert field.density == pytest.approx(atm.isa_density(elevation)*atm.isa_temperature_k(elevation)/(temperature+273.15), rel=1e-12)
    for height in (10., 100., 1000.):
        state = air.at(height)
        assert state.density == pytest.approx(state.pressure_pa/(atm.GAS_CONSTANT*state.temperature_k), rel=1e-12)
        above, below = air.at(height+.5), air.at(height-.5)
        geopotential_step = atm.geopotential(above.altitude_amsl_m)-atm.geopotential(below.altitude_amsl_m)
        assert (above.pressure_pa-below.pressure_pa)/geopotential_step == pytest.approx(-state.density*atm.GRAVITY, rel=1e-6)
        assert (above.temperature_k-below.temperature_k)/geopotential_step == pytest.approx(-.0065, rel=1e-6)


def test_ankara_hot_day_by_hand():
    state = Atmosphere(1125., 35.).at(0.)
    assert state.pressure_pa == pytest.approx(88522, abs=1)
    assert state.density == pytest.approx(88522/(287.053*308.15), rel=1e-5)
    assert state.density == pytest.approx(1.0008, abs=1e-4)
    values = state.as_dict()
    assert values["pressure_altitude_m"] == pytest.approx(1125, abs=1e-6)
    assert values["density_altitude_m"] == pytest.approx(2057.4, abs=.1)
    # Rule of thumb: about 120 ft (36.6 m) of density altitude per degC above standard.
    offset = Atmosphere(1125., 35.).isa_offset_k
    assert (values["density_altitude_m"]-1125)/offset == pytest.approx(36.6, rel=.1)


def test_pressure_and_density_altitude_invert_the_standard_atmosphere():
    for altitude in np.linspace(-1000, 10000, 23):
        assert atm.pressure_altitude_m(atm.isa_pressure_pa(altitude)) == pytest.approx(altitude, abs=1e-6)
        assert atm.density_altitude_m(atm.isa_density(altitude)) == pytest.approx(altitude, abs=1e-6)


def test_trends_and_continuity():
    elevations = [Atmosphere(z).density() for z in np.linspace(*atm.ELEVATION_RANGE_M, 301)]
    temperatures = [Atmosphere(1125., t).density() for t in np.linspace(*atm.TEMPERATURE_RANGE_C, 651)]
    heights = [Atmosphere(1125., 35.).density(h) for h in np.linspace(0, 1000, 1001)]
    for values in (elevations, temperatures, heights):
        steps = np.diff(values)
        assert np.all(steps < 0) and np.max(abs(np.diff(steps))) < 1e-6
    assert Atmosphere(1125., atm.isa_temperature_c(1125.)).density(500.) == pytest.approx(Atmosphere(1125.).density(500.), rel=1e-12)


@pytest.mark.parametrize("elevation,temperature", [
    (-1., None), (3001., None), (math.nan, None), (math.inf, None), ("1125", None), (True, None), (None, None),
    (1125., -20.1), (1125., 45.1), (1125., math.nan), (1125., "35"), (1125., False)])
def test_unsupported_airfields_are_refused_not_clamped(elevation, temperature):
    with pytest.raises(ValueError, match="Airfield"):
        Atmosphere(elevation, temperature)


def test_the_model_ends_at_the_tropopause():
    with pytest.raises(ValueError, match="11 km"):
        Atmosphere(3000.).density(8100.)


def test_selection_survives_a_setup_file_and_the_record_is_complete():
    for air in (Atmosphere(), Atmosphere(1125., 35.), Atmosphere(2000.)):
        assert Atmosphere.from_config(air.as_config()) == air
        record = air.record()
        assert record["model_version"] == atm.MODEL_VERSION and "QNH" in record["pressure_assumption"]
        assert record["airfield"]["density_kg_m3"] == air.density()
    for bad in (None, {}, {"elevation_m": 0}, {"elevation_m": 0, "temperature_c": "hot"},
                {"elevation_m": 0, "temperature_c": None, "qnh": 1013}):
        with pytest.raises(ValueError):
            Atmosphere.from_config(bad)


def test_presets():
    fields = {key: (p.elevation_m, p.temperature_c) for key, p in atm.PRESETS.items()}
    assert fields == {"sea_level": (0., None), "ankara": (1125., None), "ankara_hot": (1125., 35.), "high_altitude": (2000., None)}
    assert atm.DEFAULT_PRESET == "ankara"


def test_viscosity_and_reynolds_number():
    # US Standard Atmosphere 1976 sea level: 1.7894e-5 Pa s.
    assert atm.dynamic_viscosity(288.15) == pytest.approx(1.7894e-5, rel=1e-4)
    assert atm.dynamic_viscosity(275.154) == pytest.approx(1.7260e-5, rel=2e-4)
    air = Atmosphere(0.).at(0.)
    assert air.reynolds(22., .457) == pytest.approx(1.225*22*.457/1.7894e-5, rel=1e-4)


def test_no_second_density_model():
    """Standard-atmosphere constants appear in one module, plus the copy of ArduPilot's own formula."""
    root = Path(atm.__file__).parent
    found = {str(path.relative_to(root)) for path in root.rglob("*")
             if path.suffix in (".py", ".js") and any(text in path.read_text() for text in ("288.15", "101325", "287.05"))}
    assert found == {"atmosphere.py", "sitl/__init__.py"}
