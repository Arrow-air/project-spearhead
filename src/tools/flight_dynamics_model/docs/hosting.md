# Hosting the Flight Deck

This page describes how the Flight Deck runs as a public web service at
`https://sim.arrowair.com` and how it updates itself from `main`. Running the Flight Deck on
your own computer is covered in the [setup guide](setup_guide.md).

## How updates reach the website

```text
push to main (src/tools/flight_dynamics_model/** or the aerodynamic data in docs/)
  -> GitHub Actions "Flight Deck image": model tests, image build, container smoke test
  -> ghcr.io/arrow-air/spearhead-flight-deck:main and :<commit>
  -> the workflow calls the Openship deploy hook; Openship pulls the new "main" image
  -> https://sim.arrowair.com/embed, shown in an iframe on arrowair.com/spearhead/simulator
```

A failing test or smoke test stops the pipeline, so a broken model is never published. Pull
requests run the tests and the image build without publishing. The model commit is shown in
the Flight Deck under **Technical details**.

The deploy call needs two repository secrets, `OPENSHIP_DEPLOY_HOOK_URL` and
`OPENSHIP_DEPLOY_HOOK_TOKEN` (sent as `Authorization: Bearer`). While the URL is empty the step
is skipped; a URL without a token, or any answer other than HTTP 2xx (redirects included) after
three retries, fails the workflow. The image is already published at that point.

The smoke test starts the image and requires `/healthz` to report writable recordings and the
commit being built, and `/embed` to render.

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
| `FLIGHT_DECK_STORAGE_SECRET` | random per start | Signs the visitor cookie; set it so visitors keep their session across restarts |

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
- a queued visitor who closes the page leaves the queue after 15 s;
- **Compare with aircraft** is hidden and the server never reads a file path or keeps an
  uploaded log;
- only the Flight Deck page is served (`/`, `/sitl`, `/embed`); the analysis pages share one
  global session and accept uploads, so they stay local-only;
- visitor recordings are deleted by the limits above.

Concurrent flights use separate port blocks (FDM, MAVLink and RC input ports offset by 20 per
slot), so firmware instances never share a port.

An open page refreshes ten times a second while a flight runs, launches or waits in the queue,
and once a second otherwise; the flight data behind it is copied once per change, and the list
of recorded flights is read from disk at most every 5 s (and when a flight starts or ends). An
open page showing a finished flight costs about 0.004 of a 2.3 GHz core.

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
