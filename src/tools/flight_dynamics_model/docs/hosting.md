# Hosting the Flight Deck

This page describes how the Flight Deck runs as a public web service at
`https://sim.arrowair.com` and how it updates itself from `main`. Running the Flight Deck on
your own computer is covered in the [setup guide](setup_guide.md).

## How updates reach the website

```text
push to main (src/tools/flight_dynamics_model/** or the aerodynamic data in docs/)
  -> GitHub Actions "Flight Deck image": model tests, image build, container smoke test
  -> ghcr.io/arrow-air/spearhead-flight-deck:main and :<commit>
  -> a timer on the server pulls the new "main" image and restarts the container
  -> https://sim.arrowair.com/embed, shown in an iframe on arrowair.com/spearhead/simulator
```

A failing test or smoke test stops the pipeline, so a broken model is never published. Pull
requests run the tests and the image build without publishing. The model commit is shown in
the Flight Deck under **Technical details**.

The iframe page is [`docs/simulator.mdx`](../../../../docs/simulator.mdx) in this repository;
the website imports it with the other Spearhead docs. Nothing in the website repository needs
to change when the model changes.

## The image

[`Dockerfile`](../Dockerfile) builds ArduPlane at the pinned `Plane-4.7.1` commit (`dbe79216`)
in its own stage. That stage depends only on the commit, so after the first build only the
model and interface layers are rebuilt. The build context is the repository root because the
model reads the aerodynamic database from `docs/information-note/phase-1/Aerodynamics`; the
image keeps the repository layout under `/repo` and receives only the model folder and that
data ([`Dockerfile.dockerignore`](../Dockerfile.dockerignore)). The build checks the firmware
identity and that every aircraft profile loads, and the image runs as an unprivileged user.

```sh
docker build -f src/tools/flight_dynamics_model/Dockerfile -t flight-deck .
docker run --rm -p 8080:8080 -e MAX_FLIGHTS=2 flight-deck
# open http://127.0.0.1:8080/
```

| Variable | Default | Meaning |
|---|---|---|
| `MAX_FLIGHTS` | 1 | Flights that run at the same time. Each needs about one CPU core in real time |
| `MAX_FLIGHT_MINUTES` | 15 | Wall-clock limit per flight, startup included |
| `IDLE_STOP_SECONDS` | 60 | A flight stops this long after its page is closed |
| `FLIGHT_DECK_STORAGE_SECRET` | random per start | Signs the visitor cookie; set it so visitors keep their session across restarts |

Recordings are written to `/data/flight-deck`. Mount a volume there to keep them across
restarts; each visitor sees only their own recordings.

## Public mode

The image starts the Flight Deck with `--public`. Compared with a local run:

- every browser has its own session, flights and recordings;
- at most `MAX_FLIGHTS` flights run at once; further visitors join a first-in, first-out queue,
  watch a running flight read-only and start automatically when a slot frees;
- a queued visitor who closes the page leaves the queue after 15 s;
- **Compare with aircraft** is hidden and the server never reads a file path or keeps an
  uploaded log;
- only the Flight Deck page is served (`/`, `/sitl`, `/embed`); the analysis pages share one
  global session and accept uploads, so they stay local-only.

Concurrent flights use separate port blocks (FDM, MAVLink and RC input ports offset by 20 per
slot), so firmware instances never share a port.

## Server

`sim.arrowair.com` runs on Arrow's Openship server, which terminates TLS and deploys the new
`main` image when the workflow publishes it. The container needs port 8080, a volume at
`/data`, `FLIGHT_DECK_STORAGE_SECRET` and `MAX_FLIGHTS` set to the cores it may use.

For another host, one Linux machine with Docker is enough. Use a non-burstable instance; the simulation must keep up
with real time, and below about 0.2× real time a run is aborted. One flight at real time needs
about 0.7 of a 2.3 GHz server core (measured December 2026); single-core speed sets the pace,
and extra cores only add parallel flights. Size `MAX_FLIGHTS` to the CPU cores, leaving one core
for the web server.

Example `/opt/flight-deck/compose.yaml` with HTTPS (Caddy):

```yaml
services:
  flight-deck:
    image: ghcr.io/arrow-air/spearhead-flight-deck:main
    restart: unless-stopped
    environment:
      MAX_FLIGHTS: "3"
      FLIGHT_DECK_STORAGE_SECRET: "${FLIGHT_DECK_STORAGE_SECRET}"
    volumes:
      - recordings:/data
  caddy:
    image: caddy:2
    restart: unless-stopped
    ports: ["80:80", "443:443"]
    command: caddy reverse-proxy --from sim.arrowair.com --to flight-deck:8080
    volumes:
      - caddy:/data
volumes:
  recordings:
  caddy:
```

Automatic updates need only a timer on the host. `docker compose up -d` recreates the
container only when `pull` fetched a new image, so a run with no new image changes nothing:

```sh
# /etc/cron.d/flight-deck: check for a new image every 5 minutes
*/5 * * * * root cd /opt/flight-deck && docker compose pull -q flight-deck && docker compose up -d flight-deck
```

`sim.arrowair.com` must point to the host before Caddy can obtain its certificate. If the image
is private, log in to GHCR on the host (`docker login ghcr.io`) so the timer can pull it.

An update restarts the container and ends the flights running at that moment.
