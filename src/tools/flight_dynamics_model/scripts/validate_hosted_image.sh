#!/bin/sh
# Validate a hosted Flight Deck image before deployment (see docs/preview_validation.md).
#
#   CPUS=3 MEMORY=3g scripts/validate_hosted_image.sh flight-deck:validate
#
# Runs only local containers of IMAGE; never contacts the live preview and never touches
# a production kernel cache. Every run writes to a new directory under $OUT (default
# ./flight-deck-validation) and never reads results of an earlier run. Results leave the
# containers with "docker cp", so the output directory needs no special permissions.
# Pass/fail decisions are made from JSON by check_hosted_validation.py, which needs
# Python 3.8 or later (standard library only) on this machine as $PYTHON; the Markdown
# summaries are for people.
#
# STEPS selects the steps (default "image server failure cold warm"):
#   image    image facts, user, versions, kernel status
#   server   normal hosted startup with the background warm-up (empty cache), a restart
#            with the warm cache, then two simultaneous warm forward flights inside the
#            running server container (memory then includes the web server)
#   failure  an unusable kernel cache must stop the server (bounded wait)
#   cold     cold-cache stress tests, each in its own fresh container with its own
#            empty cache: one forward flight; two simultaneous forward flights
#   warm     the normal production path in a fresh container: warm-up, then every
#            visitor scenario (including two simultaneous forward flights) with the
#            performance criteria applied
#   long     optional: two simultaneous 600-second forward flights ending together (about 25 minutes)
#
# Exit status: 0 all checks passed; 1 a functional check failed; 2 a performance
# criterion failed; 3 a required measurement was unavailable (unverified).
set -u
IMAGE=${1:?usage: $0 IMAGE}
OUT=${OUT:-$PWD/flight-deck-validation}
CPUS=${CPUS:-3}
MEMORY=${MEMORY:-3g}   # the Openship preview's limit
PORT=${PORT:-18080}
STEPS=${STEPS:-image server failure cold warm}
DOCKER=${DOCKER:-docker}
PYTHON=${PYTHON:-python3}
WARMUP_TIMEOUT_S=${WARMUP_TIMEOUT_S:-600}            # the server's own warm-up limit
RESTART_TIMEOUT_S=${RESTART_TIMEOUT_S:-300}
FAILURE_POLICY_TIMEOUT_S=${FAILURE_POLICY_TIMEOUT_S:-180}
WARM_SCENARIOS="hover20 fbwa22 hover_to_forward forward_to_hover two_fbwa fbwa_and_transition"
HERE=$(cd "$(dirname "$0")" && pwd)
CHECK="$HERE/check_hosted_validation.py"

for step in $STEPS; do
  case $step in image|server|failure|cold|warm|long) ;; *) echo "unknown step: $step" >&2; exit 1 ;; esac
done
if ! "$PYTHON" -c 'import sys; sys.exit(sys.version_info < (3, 8))' 2>/dev/null; then
  echo "needs Python 3.8 or later as \$PYTHON (now: $PYTHON)" >&2; exit 1
fi
mkdir -p "$OUT" || exit 1
RUN=$(mktemp -d "$OUT/run-$(date +%Y%m%d-%H%M%S)-XXXXXX") || { echo "cannot create a run directory in $OUT" >&2; exit 1; }
RUN_ID=$(basename "$RUN")
LABEL="spearhead-validation=$RUN_ID"
echo "validation run $RUN_ID (steps: $STEPS; limits: $CPUS CPUs, $MEMORY): results in $RUN"

functional=0
performance=0
unverified=0
pass() { echo "PASS $1"; }
fail() { echo "FAIL $1"; functional=$((functional + 1)); }
outcome() {  # NAME STATUS: classify a checker's exit status
  case $2 in
    0) pass "$1" ;;
    2) echo "FAIL $1 (performance)"; performance=$((performance + 1)) ;;
    3) echo "UNVERIFIED $1"; unverified=$((unverified + 1)) ;;
    *) fail "$1" ;;
  esac
}
cleanup() {
  for id in $($DOCKER ps -aq --filter "label=$LABEL" 2>/dev/null); do $DOCKER rm -f "$id" >/dev/null 2>&1; done
}
trap cleanup EXIT
trap 'cleanup; exit 130' INT TERM
wants() { case " $STEPS " in *" $1 "*) return 0 ;; esac; return 1; }

# Container memory counters (cgroup v2, else v1), one line, read inside the container.
# Usage includes the page cache; anon is the processes' own memory.
MEMORY_SNAPSHOT='c=${CGROUP_ROOT:-/sys/fs/cgroup}
if [ -r $c/memory.current ]; then
  printf "v2 current=%s peak=%s max=%s" "$(cat $c/memory.current)" "$(cat $c/memory.peak 2>/dev/null || echo na)" "$(cat $c/memory.max)"
  while read -r k v; do printf " %s=%s" "$k" "$v"; done < $c/memory.events
  while read -r k v; do case $k in anon|file) printf " %s=%s" "$k" "$v" ;; esac; done < $c/memory.stat
elif [ -r $c/memory/memory.usage_in_bytes ]; then
  m=$c/memory
  printf "v1 current=%s peak=%s max=%s failcnt=%s" "$(cat $m/memory.usage_in_bytes)" "$(cat $m/memory.max_usage_in_bytes)" "$(cat $m/memory.limit_in_bytes)" "$(cat $m/memory.failcnt)"
  while read -r k v; do printf " %s=%s" "$k" "$v"; done < $m/memory.oom_control
  while read -r k v; do case $k in total_rss) printf " anon=%s" "$v" ;; total_cache) printf " file=%s" "$v" ;; esac; done < $m/memory.stat
else
  printf unavailable
fi
echo'
sample_memory() {  # CONTAINER PHASE FILE
  line=$($DOCKER exec "$1" sh -c "$MEMORY_SNAPSHOT" 2>/dev/null) || line=unavailable
  echo "$(date +%s) $2 $line" >> "$3"
}

collect() {  # CONTAINER PATH DEST: copy a container directory out
  $DOCKER cp "$1:$2/." "$3/" > "$3/copy.log" 2>&1 || echo "no results could be copied from the container" >> "$3/copy.log"
}

verify() {  # NAME DIR STATUS CACHE "SCENARIOS": check a preview_validation report.json
  vname=$1 vdir=$2 vstatus=$3 vcache=$4 vscenarios=$5
  echo "$vstatus" > "$vdir/tool-exit-status.txt"
  set --
  for scenario in $vscenarios; do set -- "$@" --scenario "$scenario"; done
  "$PYTHON" "$CHECK" report "$vdir/report.json" --run-id "$RUN_ID-$vname" --cache "$vcache" \
    --tool-exit-status "$vstatus" "$@" > "$vdir/check.txt" 2>&1
  vcode=$?
  sed 's/^/  /' "$vdir/check.txt"
  outcome "$vname: $vscenarios ($vcache cache; tool exit status $vstatus)" "$vcode"
}

run_tool() {  # NAME CACHE "SCENARIOS": preview_validation in a fresh container of IMAGE
  tname=$1 tcache=$2 tscenarios=$3
  tdir="$RUN/$tname"
  mkdir "$tdir" || { fail "$tname: cannot create $tdir"; return; }
  set --
  for scenario in $tscenarios; do set -- "$@" --scenario "$scenario"; done
  if ! tcid=$($DOCKER create --label "$LABEL" --cpus "$CPUS" --memory "$MEMORY" --entrypoint python "$IMAGE" \
      scripts/preview_validation.py --output /tmp/validation --cache "$tcache" --run-id "$RUN_ID-$tname" "$@"); then
    fail "$tname: the container could not be created"; return
  fi
  echo "== $tname: $tcache cache, scenarios $tscenarios (fresh container)"
  $DOCKER start -a "$tcid" > "$tdir/tool.log" 2>&1
  tstatus=$?
  collect "$tcid" /tmp/validation "$tdir"
  $DOCKER rm -f "$tcid" >/dev/null 2>&1
  [ -f "$tdir/summary.md" ] && sed 's/^/  /' "$tdir/summary.md"
  verify "$tname" "$tdir" "$tstatus" "$tcache" "$tscenarios"
}

wait_for_warmup() {  # CONTAINER SINCE PREFIX DIR TIMEOUT: wait for the warm-up result, sampling memory
  wcid=$1 wsince=$2 wprefix=$3 wdir=$4 wtimeout=$5
  wstart=$(date +%s)
  wphase="$wprefix-startup"
  while :; do
    if $DOCKER logs --since "$wsince" "$wcid" 2>&1 | grep -Eq 'kernel warm-up (done|FAILED)'; then
      sample_memory "$wcid" "$wprefix-ready" "$wdir/memory-$wprefix.log"
      return 0
    fi
    if [ "$($DOCKER inspect -f '{{.State.Running}}' "$wcid" 2>/dev/null)" != true ]; then
      echo "the server container stopped before the warm-up finished"; return 1
    fi
    if curl -s --max-time 2 "http://127.0.0.1:$PORT/healthz" > "$wdir/healthz.tmp" 2>/dev/null; then
      wphase="$wprefix-warmup"   # the server answers; the warm-up runs in the background
      { printf '%s ' "$(date +%s)"; cat "$wdir/healthz.tmp"; echo; } >> "$wdir/healthz-during-$wprefix.log"
    fi
    sample_memory "$wcid" "$wphase" "$wdir/memory-$wprefix.log"
    if [ $(( $(date +%s) - wstart )) -ge "$wtimeout" ]; then
      echo "no warm-up result after $wtimeout s"; return 1
    fi
    sleep 1
  done
}

if wants image; then
  echo "== image facts"
  dir="$RUN/image"; mkdir "$dir"
  $DOCKER run --rm --label "$LABEL" --entrypoint sh "$IMAGE" -c '
    id; python --version
    python -c "import numpy, scipy, numba, llvmlite; print(\"numpy\", numpy.__version__, \"scipy\", scipy.__version__, \"numba\", numba.__version__, \"llvmlite\", llvmlite.__version__)"
    env | grep -E "^(SPEARHEAD_JIT|NUMBA_CACHE_DIR|OPENBLAS_NUM_THREADS|MAX_FLIGHTS|MAX_FLIGHT_MINUTES)="
    pip freeze' > "$dir/image.txt" 2>&1
  status=$?
  sed -n '1,12p' "$dir/image.txt"
  if [ "$status" = 0 ]; then pass "image facts collected"; else fail "image facts (exit status $status)"; fi
  if grep -q 'uid=10001' "$dir/image.txt"; then pass "runs as uid 10001"; else fail "runs as uid 10001"; fi
  $DOCKER run --rm --label "$LABEL" --entrypoint python "$IMAGE" -c \
    'import json; from spearhead import _jit; print(json.dumps(_jit.status()))' > "$dir/jit-status.json" 2> "$dir/jit-status.err"
  "$PYTHON" "$CHECK" jit "$dir/jit-status.json" > "$dir/jit-check.txt" 2>&1
  code=$?; sed 's/^/  /' "$dir/jit-check.txt"; outcome "kernels compiled in the image" "$code"
fi

if wants server; then
  dir="$RUN/server"; mkdir "$dir"
  echo "== normal hosted startup: empty kernel cache, background warm-up"
  if scid=$($DOCKER run -d --label "$LABEL" --cpus "$CPUS" --memory "$MEMORY" -e MAX_FLIGHTS=2 \
      -p "127.0.0.1:$PORT:8080" "$IMAGE"); then
    started=$(date +%s)
    wait_for_warmup "$scid" "$started" cold "$dir" "$WARMUP_TIMEOUT_S"; wstatus=$?
    echo "warm-up result $(( $(date +%s) - started )) s after container start" | tee "$dir/cold-timing.txt"
    $DOCKER logs "$scid" > "$dir/server-cold.log" 2>&1
    curl -s --max-time 5 "http://127.0.0.1:$PORT/healthz" > "$dir/healthz-cold.json" 2>/dev/null
    $DOCKER stats --no-stream "$scid" > "$dir/stats-cold.txt" 2>&1
    $DOCKER exec "$scid" sh -c 'ls -la /var/cache/spearhead/spearhead-kernels; du -sh /var/cache/spearhead' > "$dir/cache.txt" 2>&1
    grep "kernel warm-up" "$dir/server-cold.log"
    if [ "$wstatus" = 0 ] && grep -q 'kernel warm-up done' "$dir/server-cold.log"; then
      pass "startup warm-up done"; else fail "startup warm-up done"; fi
    "$PYTHON" "$CHECK" healthz "$dir/healthz-cold.json" > "$dir/healthz-cold-check.txt" 2>&1
    code=$?; sed 's/^/  /' "$dir/healthz-cold-check.txt"; outcome "/healthz ready and compiled after startup" "$code"
    "$PYTHON" "$CHECK" memory "$dir/memory-cold.log" --json "$dir/memory-cold.json" > "$dir/memory-cold-check.txt" 2>&1
    code=$?; sed 's/^/  /' "$dir/memory-cold-check.txt"; outcome "server container memory during startup and warm-up" "$code"

    echo "== restart with the warm kernel cache"
    since=$(date +%s)
    $DOCKER restart "$scid" >/dev/null
    wait_for_warmup "$scid" "$since" warm "$dir" "$RESTART_TIMEOUT_S"; wstatus=$?
    echo "warm-up result $(( $(date +%s) - since )) s after restart" | tee "$dir/warm-timing.txt"
    $DOCKER logs --since "$since" "$scid" > "$dir/server-warm.log" 2>&1
    grep "kernel warm-up" "$dir/server-warm.log"
    if [ "$wstatus" = 0 ] && grep -Eq 'kernel warm-up done.* 0 compiled' "$dir/server-warm.log"; then
      pass "warm restart compiles nothing"; else fail "warm restart compiles nothing"; fi
    curl -s --max-time 5 "http://127.0.0.1:$PORT/healthz" > "$dir/healthz-warm.json" 2>/dev/null
    "$PYTHON" "$CHECK" healthz "$dir/healthz-warm.json" > "$dir/healthz-warm-check.txt" 2>&1
    code=$?; sed 's/^/  /' "$dir/healthz-warm-check.txt"; outcome "/healthz ready and compiled after restart" "$code"

    echo "== two simultaneous warm forward flights inside the server container (includes the web server)"
    tname=server-two_fbwa
    tdir="$RUN/$tname"; mkdir "$tdir"
    $DOCKER exec "$scid" python scripts/preview_validation.py --output /tmp/validation-with-server \
      --cache warm --scenario two_fbwa --run-id "$RUN_ID-$tname" > "$tdir/tool.log" 2>&1
    tstatus=$?
    collect "$scid" /tmp/validation-with-server "$tdir"
    [ -f "$tdir/summary.md" ] && sed 's/^/  /' "$tdir/summary.md"
    verify "$tname" "$tdir" "$tstatus" warm two_fbwa
    $DOCKER rm -f "$scid" >/dev/null 2>&1
  else
    fail "the server container could not be started"
  fi
fi

if wants failure; then
  echo "== failure policy: an unusable kernel cache must stop the server"
  dir="$RUN/failure-policy"; mkdir "$dir"
  if fcid=$($DOCKER run -d --label "$LABEL" -e NUMBA_CACHE_DIR=/proc/not-writable "$IMAGE"); then
    deadline=$(( $(date +%s) + FAILURE_POLICY_TIMEOUT_S ))
    while [ "$($DOCKER inspect -f '{{.State.Running}}' "$fcid" 2>/dev/null)" = true ] && [ "$(date +%s)" -lt "$deadline" ]; do
      sleep 1
    done
    running=$($DOCKER inspect -f '{{.State.Running}}' "$fcid" 2>/dev/null)
    code=$($DOCKER inspect -f '{{.State.ExitCode}}' "$fcid" 2>/dev/null)
    $DOCKER logs "$fcid" > "$dir/failure-policy.log" 2>&1
    $DOCKER rm -f "$fcid" >/dev/null 2>&1
    if [ "$running" = true ]; then
      fail "unusable kernel cache: the server was still running after $FAILURE_POLICY_TIMEOUT_S s"
    elif [ -n "$code" ] && [ "$code" != 0 ] && grep -q JitUnavailable "$dir/failure-policy.log"; then
      pass "unusable kernel cache stops the server (exit status $code, JitUnavailable)"
    else
      fail "unusable kernel cache stops the server (exit status ${code:-unknown}; see $dir/failure-policy.log)"
    fi
  else
    fail "the failure-policy container could not be started"
  fi
fi

if wants cold; then
  run_tool cold-fbwa22 cold fbwa22        # one cold forward flight
  run_tool cold-two_fbwa cold two_fbwa    # two simultaneous cold forward flights
fi
if wants warm; then
  run_tool warm warm "$WARM_SCENARIOS"
fi
if wants long; then
  run_tool long-two_fbwa_600 warm two_fbwa_600
fi

echo "== $functional functional failures, $performance performance failures, $unverified unverified; results in $RUN" \
  | tee "$RUN/result.txt"
[ "$functional" -gt 0 ] && exit 1
[ "$performance" -gt 0 ] && exit 2
[ "$unverified" -gt 0 ] && exit 3
exit 0
