# Hosting the Flight Deck

This page describes how the Flight Deck runs as a public web service at
`https://sim.arrowair.com` and how it updates itself from `main`. Running the Flight Deck on
your own computer is covered in the [setup guide](setup_guide.md).

## How updates reach the website

```text
push to main (src/tools/flight_dynamics_model/**, the aerodynamic data in docs/ or the workflow)
  -> GitHub Actions "Flight Deck image": model tests, image build, container smoke test
  -> ghcr.io/arrow-air/spearhead-flight-deck:<commit>
  -> if this is the newest commit on main that changed those files: the "main" tag moves to
     this image and the workflow calls the Openship deploy hook; Openship pulls the "main" image
  -> https://sim.arrowair.com/embed, shown in an iframe on arrowair.com/spearhead/simulator
```

A failing test or smoke test stops the pipeline, so a broken model is never published. Pull
requests run the tests and the image build without publishing. The smoke test starts the image
and requires `/healthz` to report `"ok": true` and the commit being built, and `/embed` to
render. The model commit is shown in the Flight Deck under **Technical details**.

### Only the newest image is published

Every run on `main` publishes its image under its commit SHA. The `main` tag always holds the
image of the newest commit on `main` that changed the image sources (the paths that trigger the
workflow; for a merged pull request, the merge commit), and only that commit's run moves it and
deploys ([`scripts/image_is_current.sh`](../scripts/image_is_current.sh), which reads `main`
right before the tag moves). Commits to other files after it do not stop it. So:

- a re-run of an older run, or a run that finishes after a newer one, publishes only its SHA
  tag;
- a manual run on a commit that changed nothing in the image publishes only its SHA tag, so
  `main` never holds an identical image under another commit and a later re-run of the
  image commit is no rollback;
- on `main` each commit has its own concurrency group, so no run, re-run or manual run cancels
  another commit's run (pull requests still cancel their own older run).

Limitation: the check and the tag move are separate steps a few seconds apart. If a newer
image commit's run checks and moves the tag inside that gap, the older run can still move the
tag after it; the next image commit's run corrects it.

### The deploy hook

The deploy step ([`scripts/openship_deploy.sh`](../scripts/openship_deploy.sh)) needs two
repository secrets, `OPENSHIP_DEPLOY_HOOK_URL` and `OPENSHIP_DEPLOY_HOOK_TOKEN` (sent as
`Authorization: Bearer`, never printed; answers are not printed either). Openship queues a
deploy and answers 2xx at once; every accepted call pulls `main` and restarts the container,
ending the flights running at that moment. So the step first reads `/healthz` once and does
not call the hook if the server already runs this commit, or a newer commit from `main`, with
`"ok": true` (a re-run then restarts nothing). Otherwise the hook is called once:

| Answer to the call | What happens |
|---|---|
| URL not set | step skipped |
| URL set, token empty | fails |
| DNS or connection failure (request never sent) | sent again, at most 3 tries 5 s apart, then fails |
| 2xx | accepted; the server is checked (below) |
| 404 (wrong URL or token) | fails, no retry |
| 502 `DEPLOYMENT_IN_PROGRESS` | this call changed nothing; not repeated; the server is checked |
| other HTTP answer | fails |
| timeout (60 s) or lost answer | not repeated (it may have been accepted); the server is checked |

The check reads `https://sim.arrowair.com/healthz` with GET only: 20 times, 30 s apart, each
read waiting at most 10 s, so 10 to 14 minutes at most. It passes as soon as `/healthz`
reports `"ok": true` (a JSON boolean) with this commit, or with a newer commit that is on
`main` (checked against `main` fetched at that moment; its own run checks it). `model` must be
a full 40-character commit SHA; anything else counts as no commit. When the checks run out:

| Call answer | `/healthz` behind the password | Another commit, not ok, or no answer |
|---|---|---|
| accepted | warning | fails |
| `DEPLOYMENT_IN_PROGRESS` | warning | warning |
| timeout or lost answer | fails | fails |

The image is already published when this step runs. To deploy again, re-run the workflow run
of the newest commit on `main` that changed the image (older runs publish nothing, and the
step skips the hook if the server already runs that commit), or redeploy from Openship.

The iframe page is [`docs/simulator.mdx`](../../../../docs/simulator.mdx) in this repository;
the website imports it with the other Spearhead docs. Nothing in the website repository needs
to change when the model changes.

## How docs reach the website

The website imports this repository's `docs/` folder when it builds. The **Publish docs**
workflow (`.github/workflows/docs-deploy.yml`) sends the website's `deploy-docs` event with the
organization secret `REPO_ACCESS_TOKEN` whenever `docs/` changes on `main`, the same way
Arrow-Contracts publishes its docs. The website then rebuilds production and clears the
CloudFront cache.

## The image

[`Dockerfile`](../Dockerfile) builds ArduPlane at the pinned commit (currently `Plane-4.7.3`,
`d9c5097c`; the pin is defined in `spearhead/sitl/__init__.py`) in its own stage. That stage
depends only on the commit, so after the first build only the model and interface layers are
rebuilt. The build context is the repository root because the model reads the aerodynamic
database from `docs/information-note/phase-1/Aerodynamics`; the image keeps the repository
layout under `/repo` and receives only the model folder and that data
([`Dockerfile.dockerignore`](../Dockerfile.dockerignore)). The build checks the firmware
identity and that every aircraft profile loads, and the image runs as an unprivileged user.

```sh
docker build -f src/tools/flight_dynamics_model/Dockerfile -t flight-deck .
docker run --rm -p 8080:8080 -e MAX_FLIGHTS=2 flight-deck
# open http://127.0.0.1:8080/
```

| Variable | Default | Meaning |
|---|---|---|
| `MAX_FLIGHTS` | 1 | Flights that run at the same time. Each needs about one CPU core |
| `MAX_FLIGHT_MINUTES` | 25 | Wall-clock limit per flight, startup included |
| `IDLE_STOP_SECONDS` | 60 | A flight stops this long after its page is closed |
| `KEEP_RECORDINGS_HOURS` | 168 | Visitor recordings older than this are deleted |
| `RECORDINGS_MAX_GB` | 5 | Beyond this total, the oldest visitor recordings are deleted |
| `MIN_FREE_GB` | 2 | No new flight starts while the recordings disk has less free space |
| `FLIGHT_DECK_ANALYSIS_CACHE_MB` | 48 | Memory for decoded DataFlash messages shared by all Analyze pages of the server process |
| `FLIGHT_DECK_STORAGE_SECRET` | random per start | Signs the visitor cookie; set it so visitors keep their session across restarts |
| `SPEARHEAD_JIT` | `required` in the image | Compiled numerical kernels (Numba) are required: if they cannot be prepared the server does not start, and if the startup warm-up fails it refuses flights. `auto` (the default outside the image) falls back to the interpreter; `0` always interprets. See [real-time performance](realtime_performance.md#execution-policy-kernel-cache-and-hosted-use) |
| `NUMBA_CACHE_DIR` | `/var/cache/spearhead` in the image | Compiled kernels, in a directory per source and dependency version; inside the container, not on the recordings volume |

At startup the server compiles the kernels for the host CPU in the background (about 10 s
with an empty cache, a few seconds after a restart); flights started meanwhile wait in the
queue and `/healthz` reports the state under `kernels`. Before deploying a new image,
validate it as described in [Validating a hosted image](preview_validation.md).

`MAX_FLIGHT_MINUTES`, `KEEP_RECORDINGS_HOURS`, `RECORDINGS_MAX_GB` and `MIN_FREE_GB` take a
positive number or `off`; zero, negative and non-numeric values stop the server at start. The
25 min default leaves room for a 600 s flight at 0.73× real time plus startup.

Recordings are written to `/data/flight-deck`; a 60 s flight writes about 60 MB, and a flight
is at most 600 s. Mount a volume there to keep them across restarts; each visitor sees only
their own recordings. The server applies the recording limits at start, after every flight
and every 10 minutes, oldest recordings first. It keeps a recording that is flying, or
finished and shown on a page seen in the last 5 minutes, so the total can exceed
`RECORDINGS_MAX_GB` by the recordings in use (logged as a warning). Side files of a flight
that failed before writing a recording are deleted after an hour. A recording that cannot be
deleted is logged and kept intact, and cleanup errors are logged and retried after a minute.

`/healthz` returns the firmware, model commit, running and queued flights, free disk space and
whether recordings can be written (HTTP 503 if not). The image's health check uses it; it never
creates a visitor session.

## Public mode

The image starts the Flight Deck with `--public`. Compared with a local run:

- every browser has its own session, flights and recordings;
- at most `MAX_FLIGHTS` flights run at once; further visitors join a first-in, first-out queue,
  watch a running flight read-only and start automatically when a slot frees;
- a queued visitor who closes the page leaves the queue after about 30 s (15 s for the page
  to count as gone, then 15 s in the queue);
- **Compare with aircraft** is hidden and the server never reads a file path or keeps an
  uploaded log;
- only the Flight Deck page is served (`/`, `/sitl`, `/embed`); the analysis pages share one
  global session and accept uploads, so they stay local-only (Model tools);
- **Analyze** reads only the visitor's own completed recordings, resolved on the server for
  every request and CSV download. The first look at a recording builds an index next to it
  (`analysis/v2/`, a few MB) in a short-lived worker process, one job at a time per server;
  queries then read it memory-mapped, and decoded DataFlash messages share a bounded cache
  (`FLIGHT_DECK_ANALYSIS_CACHE_MB`);
- visitor recordings are deleted by the limits above.

Concurrent flights use separate port blocks (FDM, MAVLink and RC input ports offset by 20 per
slot), so firmware instances never share a port.

An open page refreshes ten times a second while the visitor's own flight runs or launches,
twice a second while they watch someone else's flight or wait in the queue, and once a second
otherwise; edits refresh at once. Flight plots are only built for a page showing the Flight
plots tab: every 2 s of flight time while it runs, and once more when it ends (finished,
stopped or failed), so the last samples are shown. They are built as plain Plotly JSON
(building them as Plotly objects took about 0.8 s each time) and shared through a small
per-server cache by every page showing the same flight, its pilot and spectators. A new page
starts with empty plots. Pages share the flight data instead of copying it; the shared rows
are read-only, so no page can change what another page shows. The list of recorded flights is
read from disk at most every 5 s.

Two server settings keep browser connections healthy under load. CPU-heavy helpers (the CG
card) run in worker processes that are started fresh ("spawn"): forked workers inherited the
server's open browser connections, so a browser or proxy reusing one of them waited
indefinitely for a page. And hosted pages use a 15 s reconnect window (NiceGUI's default is
3 s with a 2 s ping timeout), so a short stall no longer reloads every open page.

Measurements so far are local, on a 2-core 2.3 GHz Xeon test machine that also ran the test
browser; see the pull request for the numbers. On Openship (Haswell, 3 cores, `MAX_FLIGHTS=2`),
commit `acfd499` measured 0.93 of a core for the web server with two flights and their pages
open, and new visitors waited 56–121 s; this has to be measured again there.

## Going live

The Simulator page stays out of the website (`draft: true` in
[`docs/simulator.mdx`](../../../../docs/simulator.mdx)) and `sim.arrowair.com` stays behind a
password until the load test below passes on the Openship server. Then:

1. Run the load test against the preview on Openship (3 cores, `MAX_FLIGHTS=2`) and check the
   results against the targets.
2. Ask the Openship admin to set the repository secrets `OPENSHIP_DEPLOY_HOOK_URL` and
   `OPENSHIP_DEPLOY_HOOK_TOKEN`, run the current `main` image, and remove the password.
3. Check `https://sim.arrowair.com/healthz`: `"ok": true` and `model` equal to the newest image
   commit on `main`. Use three independent browser sessions with separate cookie stores
   (different browsers or browser profiles; private windows of one browser may share
   cookies). Start a flight in each of the first two (both slots with `MAX_FLIGHTS=2`), then
   press **Start** in the third and check that it queues and watches one of the running
   flights.
4. Merge a pull request that removes the `draft: true` line from `docs/simulator.mdx`. The
   **Publish docs** workflow rebuilds the website; check that
   `https://arrowair.com/spearhead/simulator` shows the Flight Deck.
5. Check that the next image run on `main` passes its deploy step without a warning.

To take the simulator offline again, put `draft: true` back and ask the admin to restore the
password.

## Load testing

[`scripts/load_test/`](../scripts/load_test) reproduces a busy public server: two long
flights, five queued visitors watching them (one on **Flight plots**), a visitor leaving the
queue, a queued visitor closing the page, a late visitor, a pilot pressing **Stop** and the
queue moving on. Run the browser on a different machine from the server where possible; on
one small machine the test browser competes with the server and the flights for CPU. The
scenario cannot type the site password, so run it while the password is off for the test
network, or have the server's admin run it.

```sh
cd src/tools/flight_dynamics_model
pip install playwright psutil && python -m playwright install chromium
# The server under test, with an event-loop lag probe (or point the scenario at a preview).
LAG_LOG=loop_lag.jsonl python scripts/load_test/serve_with_lag_probe.py \
    --host 0.0.0.0 --port 8080 --no-show --public --max-flights 2
python scripts/load_test/sample_processes.py <server pid> samples.jsonl &   # on the server
python scripts/load_test/queue_scenario.py http://<server>:8080/ 600 > scenario.jsonl
```

Each line of `scenario.jsonl` is one measurement: page HTML and interactive times (socket
connected) per visitor, Start-to-queue times seen by the server (`/healthz`) and by the page,
leave and closed-page times, each promotion, simulation speed and WebSocket bytes per page.
The last line is a summary. Its `result` is `fail`, and the script exits with 1, if a
functional check failed: a pilot's flight did not start, a Start was not queued (server or
page), leaving the queue or **Stop** did not work, the queue did not move up, a closed page
stayed queued, or the promotions were out of queue order or incomplete (order and
completeness are checked separately). Performance targets are reported separately
(`performance_targets`, `all_targets_met`) and do not change the result: every new page
interactive within 5 s and every Start registered by the server within 1 s.

`samples.jsonl` has CPU (cores) and memory every 10 s for the web server, the flight processes
and firmware; `loop_lag.jsonl` has event-loop lag every 5 s. Further targets read from them:
the web server below 0.35 of a core with two flights and their Overview pages, and no drop in
simulation speed. A page on **Flight plots** receives about 1.5 MB of plot data (0.5 MB
compressed) every 2 s of flight time.

## Server

`sim.arrowair.com` runs on Arrow's Openship server (an 8 vCPU, 2.4 GHz Haswell VPS), which
terminates TLS and pulls the new `main` image when the workflow calls its deploy hook. The
container needs port 8080, a volume at `/data`, `FLIGHT_DECK_STORAGE_SECRET`, and
`MAX_FLIGHTS` set to one less than its cores, so the web server keeps a core.

The simulation must keep up with real time; below about 0.2× real time a run is aborted.
Single-core speed sets the pace and extra cores only add parallel flights. Measured in December
2026 on a 60 s hover hold: a flight on its own core runs at 0.73× real time on the Openship
Haswell cores and at up to 2.6× on a 2.3 GHz Xeon test server.

### Another host

One Linux machine with Docker is enough; use a non-burstable instance. Example
`/opt/flight-deck/compose.yaml` with HTTPS (Caddy):

```yaml
services:
  flight-deck:
    image: ghcr.io/arrow-air/spearhead-flight-deck:main
    restart: unless-stopped
    environment:
      MAX_FLIGHTS: "2"
      FLIGHT_DECK_STORAGE_SECRET: "${FLIGHT_DECK_STORAGE_SECRET}"
    volumes:
      - recordings:/data
  caddy:
    image: caddy:2
    restart: unless-stopped
    ports: ["80:80", "443:443"]
    command: caddy reverse-proxy --from sim.example.org --to flight-deck:8080
    volumes:
      - caddy:/data
volumes:
  recordings:
  caddy:
```

Without a deploy hook, a timer on the host can follow the `main` tag instead. `docker compose
up -d` recreates the container only when `pull` fetched a new image:

```sh
# /etc/cron.d/flight-deck: check for a new image every 5 minutes
*/5 * * * * root cd /opt/flight-deck && docker compose pull -q flight-deck && docker compose up -d flight-deck
```

The host name must point to the machine before Caddy can obtain its certificate. If the image
is private, log in to GHCR on the host (`docker login ghcr.io`).

An update restarts the container and ends the flights running at that moment.
