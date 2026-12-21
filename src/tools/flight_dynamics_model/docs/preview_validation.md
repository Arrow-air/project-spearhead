# Validating a hosted Flight Deck image

This page is for whoever deploys the hosted Flight Deck. It describes how to check a new
image before it serves visitors: that the compiled numerical kernels work on the
server's CPU, how start-up behaves, how fast the visitor scenarios run and how much
memory they need. The tools named here are not part of the server; they never contact
the live preview and never touch a production kernel cache.

## Settings this validation assumes

| Setting | Value | Where |
|---|---|---|
| `SPEARHEAD_JIT` | `required` | Hosted image (Dockerfile). The server never falls back to interpreted kernels |
| `SPEARHEAD_JIT` | `auto` | Ordinary local runs: compiled if Numba works, otherwise interpreted |
| `SPEARHEAD_JIT` | `0` | Explicit interpreted execution |
| `MAX_FLIGHTS` | 2 | Preview validation |
| CPU and memory | 3 CPUs, 4 GB | Suggested initial validation configuration (`CPUS`, `MEMORY`). This is not a production memory limit; Openship's actual capacity is assessed separately |

Simulation frequency, flight duration limits and the wall-time limit are those of the
image and are not changed for validation.

## What to run

From the repository root on a Linux x86-64 machine with Docker and Python 3.8 or later,
ideally the same kind of machine as the preview server:

```sh
docker build -f src/tools/flight_dynamics_model/Dockerfile \
    --build-arg GIT_SHA=$(git rev-parse HEAD) -t flight-deck:validate .
CPUS=3 MEMORY=4g src/tools/flight_dynamics_model/scripts/validate_hosted_image.sh flight-deck:validate
```

Every run writes to a new directory `./flight-deck-validation/run-<date>-<id>/` (set `OUT`
for another parent directory) and never reads results of an earlier run. Results leave
the containers with `docker cp`, so the directory needs no special permissions. The
default steps take about 30 minutes; `STEPS="... long"` adds about 25 minutes.

Exit status: 0 everything passed; 1 a functional check failed; 2 a performance criterion
failed; 3 a required measurement was unavailable (unverified). The last line, also in
`result.txt`, counts each kind.

| Step (`STEPS`) | What it checks | Files |
|---|---|---|
| `image` | User id (10001), Python, numpy, scipy, Numba, llvmlite, `pip freeze`; the kernels compile in `required` mode | `image/` |
| `server` | **Normal hosted startup**: the image's `CMD` with an empty kernel cache, `MAX_FLIGHTS=2`. The server answers `/healthz` at once and warms up in the background; the step waits for `kernel warm-up done` (up to the server's own 600 s), then requires `/healthz` ok, `kernels` ready and compiled. A `docker restart` must then compile nothing. Finally **two simultaneous warm forward flights inside the running server container**, so the memory includes the web server | `server/`, `server-two_fbwa/` |
| `failure` | With an unusable `NUMBA_CACHE_DIR` the server must stop with `JitUnavailable` and a non-zero exit status. The wait is bounded (`FAILURE_POLICY_TIMEOUT_S`, default 180 s): a server that keeps running fails the check | `failure-policy/` |
| `cold` | **Cold-cache stress tests**, each in its own fresh container, each scenario with its own new empty cache: one forward flight; two simultaneous forward flights. Not the production path: performance is reported, not judged | `cold-fbwa22/`, `cold-two_fbwa/` |
| `warm` | **The normal production path** in a fresh container: the warm-up, then every visitor scenario, including two simultaneous forward flights, with the performance criteria applied | `warm/` |
| `long` | Optional: two simultaneous 600-second forward flights (warm cache), mainly for memory at the end of long flights | `long-two_fbwa_600/` |

Each scenario directory holds `report.json` (all measurements and verdicts),
`summary.md` (for people), `tool.log`, `tool-exit-status.txt` and `check.txt`, the
checker's findings. The server directory also holds the logs, `/healthz` answers during
and after the warm-up, `docker stats` and container memory samples
(`memory-cold.log`, `memory-warm.log`, summarised in `memory-cold.json`).

## How results are judged

`scripts/check_hosted_validation.py` decides from `report.json`, never from the Markdown.
A report fails when it is missing, empty, malformed, of another run (each run passes its
own id to the tool), not marked complete, of the wrong cache mode, lacks an expected
scenario or flight or a measurement field, or when the tool's exit status disagrees
with the report. It then recomputes both verdicts from the measurements with the same
code as the tool and fails if the recorded verdict differs.

**Functional validation** passes when every flight's runner exited with status 0,
passed and completed its simulated duration, no scenario timed out, the end-of-flight
analysis succeeded, and, with a warm cache, the warm-up succeeded: exit status 0, a
summary that is ok, kernels compiled when `SPEARHEAD_JIT=required`, and nothing compiled
in its second pass. A failed warm-up fails validation even if the flights then compile
their kernels themselves and pass.

**Performance validation** is applied to the warm production path only. Each criterion
is reported with its measured value, its threshold and, when it fails, the reason:

| Criterion | Initial threshold |
|---|---|
| Sustained real-time factor after release, per flight | at least 0.98 |
| Every complete 10-second slice after release, per flight | at least 0.95 |
| Timeouts | none |
| Unexpected process exits | none |
| OOM events (cgroup `oom`, `oom_kill`) | none |
| Kernel compilation during released flight (cache files written after release) | none |

The result is `passed`, `failed` or `not_measured`. A criterion that cannot be measured
(for example no cgroup OOM counter) is `unverified` and makes the result `not_measured`,
never `passed`. Cold-cache stress tests report the same measurements with the result
`not_applied`. Thresholds are set with `--criteria criteria.json` (keys as in
`DEFAULT_CRITERIA` in `scripts/preview_validation.py`) or `--min-sustained-rtf` and
`--min-slice-rtf`; the simulator, its pacing, the physics rate and the inputs are never
changed to meet them.

## What preview_validation.py measures

`scripts/preview_validation.py` starts flights exactly as the server does (the Flight
Deck's `SITLManager`, its `FlightSetup` presets, firmware and port blocks), 60 simulated
seconds of free flight each:

| Scenario | Flights |
|---|---|
| `hover20` | PT1.5 default: hover at 20 m |
| `fbwa22` | Forward trim 22 m/s, FBWA hold |
| `hover_to_forward` | Hover at 80 m, transition to forward flight |
| `forward_to_hover` | Forward trim 22 m/s, back-transition to hover |
| `two_fbwa` | Two FBWA flights at the same time |
| `fbwa_and_transition` | One FBWA and one hover-to-forward flight at the same time |
| `two_fbwa_600` | Optional: two FBWA flights of 600 simulated seconds at the same time |

Per flight (`report.json`): start-up wall time to the first physics frame and to
release, and the FDM CPU before the first frame; the sustained real-time factor from
release to the end of the flight; the median, minimum and 5th-percentile real-time
factor of the 0.5-second sampling windows (`slowest_windows` lists the slowest with
their neighbours: a slow window followed by a fast one is the record being written in
bursts); every 10-second slice and flight phase; CPU seconds per simulated second of the
FDM and the firmware; each process's peak resident memory; the runner's result.

After the flights the tool does what the server does when a flight ends and when a
visitor opens a recording: it builds the final plots from the live snapshot, reopens the
recording from disk (`SITLManager.load_completed`) and plots it again.

Per scenario: cgroup CPU throttling, container memory, OOM events, and the kernel cache
files written before and after release.

**Container memory** comes from cgroup v2 (`memory.current`, `memory.peak`,
`memory.max`, `memory.events` with `oom` and `oom_kill`, and `memory.stat`) or cgroup v1
(`memory.usage_in_bytes`, `memory.max_usage_in_bytes`, `memory.limit_in_bytes`,
`memory.failcnt`, `memory.oom_control`, `memory.stat`). Where neither exists the report
says so and the OOM criterion is unverified. It is sampled every 0.5 s and labelled by
phase, grouped as startup, warm-up, single flight, simultaneous flights, end of flight
(the runner finishing, the plots and the reopened recording) and report generation. The
cgroup's cumulative peak is read at each phase boundary, so a short spike between
samples is still attributed to its phase (`raised_container_peak`). Container usage
includes the page cache of the recordings being written, which the kernel reclaims under
pressure; `max_anon_mb` is the processes' own memory.

Two kinds of measurement are kept apart (`context` in the report): `standalone`, a
validation container running only the tool and its flights (`cold`, `warm`, `long`
steps), and `with-web-server`, the tool run inside the running server container
(`server-two_fbwa`), whose memory includes the idle web server. The server step's own
memory samples cover the server's startup and warm-up.

To run scenarios by hand:

```sh
cid=$(docker create --cpus 3 --memory 4g --entrypoint python flight-deck:validate \
    scripts/preview_validation.py --output /tmp/validation --run-id manual-1 --scenario fbwa22 --scenario two_fbwa)
docker start -a "$cid"; echo "exit status $?"
mkdir manual-1 && docker cp "$cid:/tmp/validation/." manual-1/ && docker rm "$cid"
python3 src/tools/flight_dynamics_model/scripts/check_hosted_validation.py report manual-1/report.json \
    --run-id manual-1 --cache warm --scenario fbwa22 --scenario two_fbwa
```

## Measured on the development VM

Not on Openship. Representative setup without Docker: Python 3.12 with the hosted lock,
a read-only copy of the repository, the non-root `flightdeck` user, the image's
environment; two cores; cgroup v1 shared with the rest of the VM, so container figures
include unrelated processes and only differences between phases are meaningful there.

- Warm production path, `fbwa22` and `two_fbwa`: functional and performance passed;
  sustained real-time factor 1.000 for all three flights, slowest 10-second slice 0.999,
  FDM 0.49–0.51 CPU s per simulated s, FDM peak 564 MB per process, firmware 9 MB, the
  tool process (live observer, plots, reopened recording) 228 MB.
- Server startup (earlier measurement): first `/healthz` after 6.8 s with an empty
  cache and 1.8 s with a warm one; warm-up done after 13.4 s and 6.9 s; the server about
  300 MB, the warm-up process about 330 MB while it runs.
- Cold start, two flights at once: each spends 6.6 s of setup compiling (about one core
  each); the first flight with a cold cache and no warm-up compiles a kernel at the start
  of a transition (1.5 s at 0.74–0.83×).
- Cold-cache stress test, one forward flight: 75 kernel cache files written before
  release (setup 9.1 s to the first frame, a full core), none after; sustained 1.000;
  the configured cache unchanged.
- Two warm 60-second forward flights next to a running, idle web server
  (`with-web-server`): sustained 1.000, slowest slice 0.999; anonymous memory about 280 MB
  idle, 710 MB while the flights run and 1,150 MB at their end.
- Two simultaneous 600-second forward flights (`two_fbwa_600`, standalone): sustained
  1.000 and every slice at least 0.998, but each FDM process peaks at 2,175 MB at the end
  of its flight, against about 300 MB while flying. The peak is the runner's own
  end-of-flight analysis (`analyse_truth` in `spearhead/sitl/metrics.py` parses the whole
  `truth.jsonl` into memory, about 3 MB per simulated second; that code is unchanged since
  9197184). Both flights ending together needed 4.25 GB of anonymous memory, more than
  the suggested 4 GB validation limit, so the `long` step is expected to be OOM-killed
  there. The server's own end-of-flight work (plots, reopened recording) stays below
  250 MB. See the known issues below.

## Known, separate issues

These are tracked separately and not changed by this work:

- On this build the Start button stays disabled for "Hover · 80 m" with "Hover hold".
- `MAX_FLIGHT_MINUTES` limits wall time, not simulated time, so a slow server shortens
  flights.
- The runner's end-of-flight analysis holds the whole truth record in memory, about 2.2 GB
  for a 600-second flight, so two long flights ending together can exceed a 4 GB
  container. Until it is changed, size the memory for it or keep long flights out of the
  validation limit; it is not caused by the compiled kernels (Numba adds about 100 MB per
  flight).
