"""Static checks of the hosted image's dependency set and Numba configuration."""

from pathlib import Path
import re

FDM_ROOT = Path(__file__).resolve().parents[1]


def requirement_names(path, seen=None):
    names = set()
    for line in (FDM_ROOT / path).read_text().splitlines():
        line = line.split("#")[0].strip()
        if not line:
            continue
        if line.startswith("-r "):
            names |= requirement_names(line[3:].strip())
            continue
        names.add(re.split(r"[<>=!~\[; ]", line, maxsplit=1)[0].lower().replace("_", "-"))
    return names


def locked():
    pins = {}
    for line in (FDM_ROOT / "requirements-hosted.lock").read_text().splitlines():
        match = re.match(r"^([A-Za-z0-9_.-]+)==([^ \\]+)", line)
        if match:
            pins[match.group(1).lower().replace("_", "-")] = match.group(2)
    return pins


def test_hosted_lock_pins_every_requirement_with_hashes():
    pins = locked()
    wanted = requirement_names("requirements-gui.txt") | requirement_names("requirements-sitl.txt") | \
        requirement_names("requirements-jit.txt")
    assert wanted <= set(pins), wanted - set(pins)
    assert {"numba", "llvmlite", "numpy", "scipy"} <= set(pins)
    text = (FDM_ROOT / "requirements-hosted.lock").read_text()
    assert text.count("--hash=sha256:") >= len(pins)


def test_local_requirements_do_not_need_numba():
    assert "numba" not in requirement_names("requirements-gui.txt") | requirement_names("requirements-sitl.txt")
    assert "numba" in requirement_names("requirements-jit.txt")


def test_image_installs_the_lock_and_requires_compiled_kernels():
    dockerfile = (FDM_ROOT / "Dockerfile").read_text()
    assert "pip install --no-cache-dir --require-hashes -r requirements-hosted.lock" in dockerfile
    assert "SPEARHEAD_JIT=required" in dockerfile and "OPENBLAS_NUM_THREADS=1" in dockerfile
    cache = re.search(r"NUMBA_CACHE_DIR=(\S+)", dockerfile).group(1)
    assert not cache.startswith("/data") and f"chown -R flightdeck {cache}" in dockerfile
    assert "useradd --create-home --uid 10001 flightdeck" in dockerfile and "USER flightdeck" in dockerfile
    # Build-time compilation goes to a throw-away directory, never to the runtime cache.
    assert "export NUMBA_CACHE_DIR=/tmp/numba-build" in dockerfile and "rm -rf /tmp/numba-build" in dockerfile
