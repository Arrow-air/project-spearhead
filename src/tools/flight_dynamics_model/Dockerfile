# Hosted Flight Deck: the Spearhead flight dynamics model, ArduPlane SITL
# and the browser interface in one image.
#
# Build from the repository root (the model reads aerodynamic data from docs/):
#
#   docker build -f src/tools/flight_dynamics_model/Dockerfile -t flight-deck .
#   docker run --rm -p 8080:8080 -e MAX_FLIGHTS=2 flight-deck
#
# The image keeps the repository layout under /repo so relative data paths hold.
# The firmware stage depends only on the pinned ArduPilot commit, so model and
# interface changes rebuild in minutes; the firmware build (10-20 min) is cached.

ARG PYTHON_IMAGE=python:3.12-slim-bookworm

FROM ${PYTHON_IMAGE} AS firmware
# Pinned firmware; must match spearhead/sitl/__init__.py (tests/test_firmware_pin.py).
ARG ARDUPILOT_TAG=Plane-4.7.3
ARG ARDUPILOT_COMMIT=d9c5097c3d8333435712ffed86bca8ce00c4bb46
ARG SITL_JOBS=4
RUN apt-get update \
 && apt-get install -y --no-install-recommends git build-essential ca-certificates \
 && rm -rf /var/lib/apt/lists/*
RUN pip install --no-cache-dir empy==3.3.4 pexpect==4.9.0
RUN git clone --depth 1 --branch "$ARDUPILOT_TAG" https://github.com/ArduPilot/ardupilot.git /ardupilot \
 && test "$(git -C /ardupilot rev-parse HEAD)" = "$ARDUPILOT_COMMIT" \
 && git -C /ardupilot submodule update --init --recursive --depth 1 \
      modules/waf modules/mavlink modules/DroneCAN/DSDL \
      modules/DroneCAN/pydronecan modules/DroneCAN/dronecan_dsdlc \
      modules/DroneCAN/libcanard modules/littlefs modules/gtest modules/lwip
WORKDIR /ardupilot
RUN ./waf configure --board sitl --no-submodule-update \
 && ./waf plane -j "$SITL_JOBS" \
 && strip build/sitl/bin/arduplane

FROM ${PYTHON_IMAGE}
ENV PYTHONDONTWRITEBYTECODE=1 \
    PYTHONUNBUFFERED=1 \
    OPENBLAS_NUM_THREADS=1 \
    PYTHONPATH=/repo/src/tools/flight_dynamics_model \
    SPEARHEAD_JIT=required \
    NUMBA_CACHE_DIR=/var/cache/spearhead \
    MAX_FLIGHTS=1 \
    MAX_FLIGHT_MINUTES=25 \
    IDLE_STOP_SECONDS=60 \
    KEEP_RECORDINGS_HOURS=168 \
    RECORDINGS_MAX_GB=5 \
    MIN_FREE_GB=2
WORKDIR /repo/src/tools/flight_dynamics_model
# Hosted dependencies are pinned and hashed (requirements-hosted.lock): the GUI and SITL
# requirements plus Numba, which compiles the model's numerical kernels.
COPY src/tools/flight_dynamics_model/requirements-hosted.lock ./
RUN pip install --no-cache-dir --require-hashes -r requirements-hosted.lock \
 && pip check
COPY --from=firmware /ardupilot/build/sitl/bin/arduplane .sitl/arduplane
COPY docs/information-note/phase-1/Aerodynamics /repo/docs/information-note/phase-1/Aerodynamics
COPY src/tools/flight_dynamics_model ./
# Refuse an image whose firmware does not identify as the pinned build, check
# that every aircraft profile loads with its aerodynamic data, and that the
# compiled kernels give the interpreter's results on this build (the build's
# cache is thrown away: the kernels are compiled for the runtime CPU at startup).
RUN export NUMBA_CACHE_DIR=/tmp/numba-build \
 && python -c "from spearhead.sitl.backend import verify_firmware; print(verify_firmware('.sitl/arduplane'))" \
 && python -c "from spearhead.gui.flight_setup import AIRCRAFT; from spearhead.aircraft import load_aircraft_config; [load_aircraft_config(n, aerodynamics='tail_update_2026_10_07') for n in AIRCRAFT]; print('aircraft profiles load')" \
 && python -m pytest -q -p no:cacheprovider tests/test_jit.py tests/test_simplex.py \
 && rm -rf /tmp/numba-build
ARG GIT_SHA=unknown
ENV FLIGHT_DECK_VERSION=${GIT_SHA}
# /var/cache/spearhead holds the compiled kernels (spearhead/_jit.py) in the
# container's own filesystem, not in the /data volume: one subdirectory per
# source and dependency fingerprint, so a cache never outlives its release.
RUN useradd --create-home --uid 10001 flightdeck \
 && mkdir -p /data /var/cache/spearhead \
 && chown flightdeck /data \
 && chown -R flightdeck /var/cache/spearhead
USER flightdeck
VOLUME /data
EXPOSE 8080
# At startup the server compiles the kernels for this CPU in the background
# (python -m spearhead.sitl.warmup); flight starts queue until it finishes and
# /healthz reports it under "kernels". SPEARHEAD_JIT=required: if Numba or the
# cache directory is unusable the server does not start (JitUnavailable in the
# log); if the warm-up fails, /healthz is not ok and flights are refused.
HEALTHCHECK --interval=30s --timeout=5s --start-period=30s \
  CMD python -c "import urllib.request; urllib.request.urlopen('http://127.0.0.1:8080/healthz', timeout=4)"
CMD ["sh", "-c", "exec python -m spearhead.gui --host 0.0.0.0 --port 8080 --no-show --public \
  --sitl-binary .sitl/arduplane --recordings-root /data/flight-deck \
  --max-flights \"$MAX_FLIGHTS\" --max-flight-minutes \"$MAX_FLIGHT_MINUTES\" \
  --idle-stop-seconds \"$IDLE_STOP_SECONDS\" \
  --keep-recordings-hours \"$KEEP_RECORDINGS_HOURS\" --recordings-max-gb \"$RECORDINGS_MAX_GB\" \
  --min-free-gb \"$MIN_FREE_GB\""]
