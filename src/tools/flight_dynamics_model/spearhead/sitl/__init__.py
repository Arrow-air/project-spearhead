"""ArduPlane JSON interface to the shared Spearhead physics engine.

The pinned firmware is defined here once. scripts/build_ardupilot_sitl.sh, the
Dockerfile and the SITL configurations repeat it and are checked against these
values in tests/test_firmware_pin.py.
"""

FIRMWARE_VERSION = "4.7.3"
FIRMWARE_TAG = f"Plane-{FIRMWARE_VERSION}"
FIRMWARE_COMMIT = "d9c5097c3d8333435712ffed86bca8ce00c4bb46"
FIRMWARE_BINARY = f"arduplane-{FIRMWARE_VERSION}"  # under .sitl/
# AUTOPILOT_VERSION.flight_sw_version: major, minor, patch, then 0xff for an official release.
FIRMWARE_SW_VERSION = int("".join(f"{int(part):02x}" for part in FIRMWARE_VERSION.split(".")) + "ff", 16)
PARAMETER_FILE = "plane_4_7.parm"  # under sitl_configs/; valid for the 4.7 series
# Recordings the Flight Deck still opens. Their files do not depend on the
# firmware patch release; 4.7.1 runs stay readable after the move to 4.7.3.
RECORDING_FIRMWARE = ("Plane-4.7.1", FIRMWARE_TAG)
DATASET = "tail_update_2026_10_07"


# SITL home and air-data reference: Spearhead test field near Ankara, Turkey.
# Position and MSL altitude are taken from the PT1 DataFlash GPS (19 Sep 2026 logs).
SITL_HOME = (39.858200, 32.546000, 1125.0)  # latitude deg, longitude deg, altitude m AMSL


def sitl_home(params=None):
    """(latitude, longitude, elevation) of the simulated airfield.

    The elevation is the one of the aircraft's atmosphere, so that firmware, sensors and FDM share
    one height above sea level. Latitude and longitude stay at the Ankara field: the FDM has flat
    ground, constant gravity and no terrain, so they only place the origin.
    """
    atmosphere = getattr(params, "atmosphere", None)
    return SITL_HOME if atmosphere is None else (*SITL_HOME[:2], atmosphere.elevation_m)


def sitl_home_argument(heading_deg=0, params=None):
    """Return the ArduPilot --home argument for the simulated airfield."""
    latitude, longitude, altitude = sitl_home(params)
    return f"{latitude:.6f},{longitude:.6f},{altitude:.8g},{heading_deg:g}"


def home_altitude_matches(altitude_mm, params=None):
    """HOME_POSITION altitude against the airfield; the firmware truncates it to a centimetre."""
    return abs(altitude_mm-sitl_home(params)[2]*1000) < 11


def ardupilot_isa_density(altitude_amsl_m):
    """Troposphere density exactly as AP_Baro::get_air_density_for_alt_amsl computes it."""
    radius = 6356766.0
    geopotential = radius*altitude_amsl_m/(radius + altitude_amsl_m)
    temperature = 288.15 - 0.0065*geopotential
    return 1.225*(temperature/288.15)**(9.80665/(0.0065*287.053072) - 1.0)


def ardupilot_density_ratio(height_above_home_m, params=None):
    """AHRS air-density ratio ArduPlane 4.7 uses for motor compensation at a height above the airfield.

    The firmware takes the density of the standard atmosphere at its altitude above sea level. It has
    no input for the air temperature, so on a hot day this is not the density the FDM flies in.

    AP_Motors multiplies VTOL throttle and attitude outputs by 1/ratio (density
    compensation), so hover thrust derived for the FDM must include this factor.
    """
    return ardupilot_isa_density(sitl_home(params)[2] + height_above_home_m)/1.225
