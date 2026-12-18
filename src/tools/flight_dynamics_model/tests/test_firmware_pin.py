"""Every place that repeats the firmware pin agrees with spearhead/sitl/__init__.py."""

from pathlib import Path
import re

import yaml

from spearhead.sitl import (FIRMWARE_BINARY, FIRMWARE_COMMIT, FIRMWARE_SW_VERSION, FIRMWARE_TAG,
                            FIRMWARE_VERSION, PARAMETER_FILE)
from spearhead.sitl.backend import CONFIG_ROOT

FDM_ROOT = CONFIG_ROOT.parent


def test_build_script_matches_pin():
    script = (FDM_ROOT / "scripts/build_ardupilot_sitl.sh").read_text()
    assert re.search(rf"^firmware_version={re.escape(FIRMWARE_VERSION)}$", script, re.M)
    assert re.search(rf"^expected_commit={FIRMWARE_COMMIT}$", script, re.M)
    assert FIRMWARE_BINARY == f"arduplane-{FIRMWARE_VERSION}"
    assert '"$fdm_root/.sitl/arduplane-$firmware_version"' in script


def test_dockerfile_matches_pin():
    dockerfile = (FDM_ROOT / "Dockerfile").read_text()
    assert f"ARG ARDUPILOT_TAG={FIRMWARE_TAG}" in dockerfile
    assert f"ARG ARDUPILOT_COMMIT={FIRMWARE_COMMIT}" in dockerfile


def test_sitl_configurations_name_the_pinned_firmware():
    configs = sorted(CONFIG_ROOT.glob("*.yaml"))
    assert configs
    for path in configs:
        assert yaml.safe_load(path.read_text())["firmware"] == FIRMWARE_TAG, path.name


def test_parameter_file_exists():
    assert (CONFIG_ROOT / PARAMETER_FILE).is_file()


def test_mavlink_version_matches_pin():
    major, minor, patch = (int(part) for part in FIRMWARE_VERSION.split("."))
    assert FIRMWARE_SW_VERSION == (major << 24) | (minor << 16) | (patch << 8) | 0xff
    assert FIRMWARE_SW_VERSION == 0x040703ff


def test_no_other_hard_coded_firmware_version():
    import spearhead
    pattern = re.compile(r"0x0407|4\.7\.[0-9]|4_7_[0-9]|dbe79216|d9c5097c")
    allowed = {"sitl/__init__.py", "sitl/ground_control.py"}
    for path in Path(spearhead.__file__).parent.rglob("*.py"):
        relative = path.relative_to(Path(spearhead.__file__).parent).as_posix()
        if relative not in allowed:
            assert not pattern.search(path.read_text()), relative
