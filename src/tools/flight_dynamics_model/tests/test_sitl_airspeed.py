import math

import numpy as np
import pytest

from spearhead.sitl import SITL_HOME, ardupilot_isa_density, sitl_home_argument
from spearhead.sitl.physics import ardupilot_pitot_airspeed


class Params:
    """An aircraft at one density at every height, as before the atmosphere model."""
    atmosphere = None

    @staticmethod
    def density_at(height_m):
        return 1.021


def indicated_by_ardupilot(json_airspeed, altitude_amsl):
    """What ArduPlane 4.7 sitl_airspeed.cpp makes of the JSON value: TAS / ISA EAS2TAS."""
    return json_airspeed/math.sqrt(1.225/ardupilot_isa_density(altitude_amsl))


def test_home_is_ankara_test_field():
    assert sitl_home_argument() == "39.858200,32.546000,1125,0"
    assert SITL_HOME[2] == 1125.0


def test_isa_density_matches_standard_atmosphere():
    assert ardupilot_isa_density(0.) == pytest.approx(1.225)
    assert ardupilot_isa_density(1000.) == pytest.approx(1.1117, abs=2e-4)


@pytest.mark.parametrize("height", [0., 80., 1000.])
def test_ardupilot_indicates_fdm_equivalent_airspeed(height):
    state = np.zeros(12)
    state[2] = -height
    state[3] = 24.
    indicated = indicated_by_ardupilot(ardupilot_pitot_airspeed(state, Params), SITL_HOME[2]+height)
    assert indicated == pytest.approx(24.*math.sqrt(1.021/1.225), rel=1e-12)


def test_pitot_cone_matches_ardupilot_rolloff():
    level = np.zeros(12); level[3] = 20.
    inside = level.copy(); inside[3], inside[5] = 20*math.cos(math.radians(15)), 20*math.sin(math.radians(15))
    outside = level.copy(); outside[3], outside[5] = 20*math.cos(math.radians(55)), 20*math.sin(math.radians(55))
    backwards = level.copy(); backwards[3] = -5.
    assert ardupilot_pitot_airspeed(inside, Params) == pytest.approx(ardupilot_pitot_airspeed(level, Params))
    assert ardupilot_pitot_airspeed(outside, Params) == pytest.approx(
        ardupilot_pitot_airspeed(level, Params)*math.cos(math.radians(35)*90/70))
    assert ardupilot_pitot_airspeed(backwards, Params) == 0.
    assert ardupilot_pitot_airspeed(np.zeros(12), Params) == 0.


def test_hover_thrust_includes_ardupilot_density_compensation():
    from spearhead.sitl import ardupilot_density_ratio
    from spearhead.sitl.quad import hover_thrust_setting
    ratio = ardupilot_density_ratio(80.)
    assert ratio == pytest.approx(ardupilot_isa_density(1205.)/1.225)
    assert hover_thrust_setting(.6663, air_density_ratio=ratio) == pytest.approx(hover_thrust_setting(.6663)*ratio)


# --- selectable atmosphere -------------------------------------------------------------------

@pytest.mark.parametrize("elevation,temperature", [(0., None), (1125., None), (1125., 35.), (2000., None), (3000., 45.), (437.25, -20.)])
def test_airfield_reaches_firmware_home_and_sensors(elevation, temperature):
    from spearhead.aircraft import load_aircraft_config
    from spearhead.atmosphere import Atmosphere, equivalent_airspeed
    from spearhead.params import with_atmosphere
    from spearhead.sitl import ardupilot_density_ratio, home_altitude_matches, sitl_home
    params = with_atmosphere(load_aircraft_config("pt15_190kv"), Atmosphere(elevation, temperature))
    assert sitl_home(params) == (*SITL_HOME[:2], elevation)
    assert float(sitl_home_argument(params=params).split(",")[2]) == elevation
    assert home_altitude_matches(int(elevation*100)*10, params) and not home_altitude_matches(elevation*1000+500, params)
    state = np.zeros(12)
    state[3] = 24.
    for height in (0., 80., 500.):
        state[2] = -height
        # The pitot measures the dynamic pressure of the FDM's air, whatever density the firmware assumes.
        indicated = indicated_by_ardupilot(ardupilot_pitot_airspeed(state, params), elevation+height)
        assert indicated == pytest.approx(equivalent_airspeed(24., params.density_at(height)), rel=1e-9)
        # The motor compensation is the firmware's: standard air at that altitude, at any temperature.
        assert ardupilot_density_ratio(height, params) == ardupilot_isa_density(elevation+height)/1.225


def test_firmware_assumption_error_is_the_temperature_ratio():
    """In non-standard air the firmware's EAS-to-TAS ratio is off by sqrt(T_isa/T); this is documented, not hidden."""
    from spearhead.atmosphere import Atmosphere
    air = Atmosphere(1125., 35.)
    assumed = math.sqrt(1.225/ardupilot_isa_density(1125.))
    actual = math.sqrt(1.225/air.density())
    assert assumed/actual == pytest.approx(math.sqrt(280.839/308.15), rel=1e-4)
    assert 1-assumed/actual == pytest.approx(.0453, abs=2e-4)
    # Barometric height above the field: the real pressure falls more slowly in warm air.
    from spearhead.atmosphere import pressure_altitude_m
    assert pressure_altitude_m(air.at(80.).pressure_pa)-1125 == pytest.approx(80*280.839/308.15, rel=1e-3)


def test_release_check_is_a_true_airspeed_in_any_air():
    from dataclasses import replace
    from spearhead.aircraft import load_aircraft_config
    from spearhead.atmosphere import Atmosphere, equivalent_airspeed
    from spearhead.params import with_atmosphere
    from spearhead.sitl.flight import minimum_release_pitot
    params = load_aircraft_config("pt15_190kv")
    for air in (Atmosphere(0.), Atmosphere(1125., 35.), Atmosphere(3000., 45.)):
        flown = with_atmosphere(params, air)
        limit = minimum_release_pitot(flown, 100.)
        assert limit == equivalent_airspeed(20., air.density(100.)) < equivalent_airspeed(22., air.density(100.))
    assert minimum_release_pitot(replace(params, atmosphere=None), 100.) == 20.
    assert minimum_release_pitot(load_aircraft_config("pt15"), 100.) == 20.
