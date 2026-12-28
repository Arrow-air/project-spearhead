# Project Spearhead

**An open-source fixed-wing VTOL aircraft for long-endurance missions.**

Project Spearhead is a ~25 kg MTOW hybrid quadplane developed by
[Arrow](https://arrowair.com): electric motors provide vertical takeoff
and landing, while an internal-combustion pusher engine is intended to provide
efficient long-range cruise.

Spearhead targets long-endurance work such as survey, rural surveillance, and
light cargo. Just as importantly, it is Arrow's first fixed-wing aircraft of
the current era — a deliberate learning platform for fixed-wing sizing, hybrid
propulsion, transition flight, and long-range operations on the path toward
larger aircraft.

## Status

**Phase 1 (electric flight validation) — PT1 prototype build in progress.**

The first prototype is being built in Ankara, Türkiye: laser-cut plywood ribs
and spars, carbon-fiber structure, Oratex fabric skin, 3D-printed structural
connectors, and a fully connectorized electrical harness. PT1 flies electric-only; the
internal-combustion cruise system comes in Phase 2.

The aircraft is still being validated, so requirements and component choices
are provisional unless captured in a dated document in `docs/`.

## Documentation

Start with the [project intro](docs/index.md). The `docs/` folder is the
living engineering record and is published to the Arrow docs site.

| Resource | Description |
|----------|-------------|
| [Flight Deck setup guide](src/tools/flight_dynamics_model/docs/setup_guide.md) | Install and run the aircraft model, ArduPilot 4.7.3 SITL and Flight Deck on macOS, Linux or Windows (WSL2) |
| [Flight dynamics model](src/tools/flight_dynamics_model/README.md) | Overview of the model, the Flight Deck and their documentation |
| [Flight Deck validation](src/tools/flight_dynamics_model/docs/validation_summary.md) | Concise simulator results, tested cases and remaining limits |
| [Electrical Master Document](docs/electrical-master.md) | Full electrical architecture (SPH-E-001) |
| [PT1 Parts List](docs/pt1-parts-list.md) | Electrical procurement for the PT1 build |
| [PT1 As-Built Note](docs/pt1-as-built-note.md) | PT1 and PT1.5 electrical state as flown, validation log and open checks (SPH-E-006) |
| [Information Notes](docs/information-note/) | Aerodynamics and flight-dynamics design notes |
| [Reference Guides](docs/reference-guide/) | Stable technical references (e.g. ArduPilot QuadPlane) |

## Repository structure

```
project-spearhead/
├── docs/                        # Documentation (published to arrowair.com)
│   ├── information-note/        # Dated engineering information notes
│   └── reference-guide/         # Stable technical reference material
└── src/
    └── tools/                   # Engineering tools
        ├── initial_sizing/      # Aircraft sizing studies
        ├── propulsion_model/    # Propulsion modeling
        └── flight_dynamics_model/  # Flight dynamics / stability analysis
```

## CAD reconstruction

The [PT1 main assembly](src/design/README.md) is under `src/design/`: the Fusion
STEP export, the part list and a Build123D loader, checks and web viewer. It is
a review model, not a manufacturing release.

## Project phases

1. **Electric flight validation** — build and fly the airframe on electric
   VTOL propulsion only; validate hover, transition surfaces, and structure.
2. **Hybrid integration** — add the IC pusher engine, fuel and cooling
   systems; validate vibration handling, transition, and cruise flight.
3. **BVLOS and long-range testing** — telemetry range, lost-link behavior,
   and recovery protocols.
4. **Operational tailoring** — mission configurations (survey/cargo pods),
   operating limits, and a performance manual.

## Getting involved

- Read the [project intro](docs/index.md) and [CONTRIBUTING.md](CONTRIBUTING.md).
- Join the [Arrow Discord](https://discord.gg/arrow) — Spearhead has a weekly
  technical call and active build discussion.
- The original project proposal lives on the
  [Arrow DAO forum](https://dao.arrowair.com/t/project-spearhead-proposal-discussion/153).

## License

Everything in this repository is licensed under the
**[CERN Open Hardware Licence Version 2 - Strongly Reciprocal (CERN-OHL-S v2)](LICENSE)**:
the hardware design (CAD files, drawings, manufacturing files and design
documentation) and the engineering tools under `src/tools/` (sizing,
propulsion and flight dynamics models). The licence requires that derivative
works remain open source under the same terms. Third-party components bundled
with the packaged tools (the `_internal/` folders under `src/tools/`) keep
their own licences.

Source location: <https://github.com/Arrow-air/project-spearhead>
