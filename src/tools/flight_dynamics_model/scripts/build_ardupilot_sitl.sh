#!/bin/sh
# Native macOS/Linux SITL only. Does not flash a board or modify another checkout.
set -eu
fdm_root=$(CDPATH= cd -- "$(dirname -- "$0")/.." && pwd)
# Pinned firmware; must match spearhead/sitl/__init__.py (tests/test_firmware_pin.py).
firmware_version=4.7.3
expected_commit=d9c5097c3d8333435712ffed86bca8ce00c4bb46
firmware_tag="Plane-$firmware_version"
sitl_source="$fdm_root/.sitl/ardupilot-$firmware_version"
sitl_python="${SITL_PYTHON:-python3}"
mkdir -p "$fdm_root/.sitl"
if [ ! -d "$sitl_source" ]; then
	git clone --depth 1 --branch "$firmware_tag" https://github.com/ArduPilot/ardupilot.git "$sitl_source"
fi
actual_commit=$(git -C "$sitl_source" rev-parse HEAD)
if [ "$actual_commit" != "$expected_commit" ]; then
	echo "Source commit differs from pinned $firmware_tag; refusing build" >&2
	exit 1
fi
if [ -n "$(git -C "$sitl_source" status --porcelain --untracked-files=no)" ]; then
	echo "Source checkout has modifications; refusing build" >&2
	exit 1
fi
git -C "$sitl_source" submodule update --init --recursive \
	modules/waf modules/mavlink modules/DroneCAN/DSDL \
	modules/DroneCAN/pydronecan modules/DroneCAN/dronecan_dsdlc \
	modules/DroneCAN/libcanard modules/littlefs modules/gtest modules/lwip
cd "$sitl_source"
"$sitl_python" ./waf configure --board sitl --no-submodule-update
"$sitl_python" ./waf plane -j "${SITL_JOBS:-4}"
PYTHONPATH="$fdm_root" "$sitl_python" -c \
	'from spearhead.sitl.backend import verify_firmware; print(verify_firmware("build/sitl/bin/arduplane"))'
cp build/sitl/bin/arduplane "$fdm_root/.sitl/arduplane-$firmware_version"
