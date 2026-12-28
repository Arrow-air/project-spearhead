# Fly view aircraft model

`spearhead-pt15-v2.glb` is the approved PT1.5 visual study 02 (glTF 2.0 binary, 21 nodes), used
unchanged by the Fly view. Coordinates are metres, right/up/aft, with the CFD origin retained;
FRD body `(x, y, z)` maps to `(y, -z, -x)`. The nine pivots `AileronL/R`, `RuddervatorL/R`,
`M1_FR_prop`, `M2_RL_prop`, `M3_FL_prop`, `M4_RR_prop` and `Pusher_prop` rotate about their local
`extras.axis`.

It is a preliminary visual reconstruction: airfoil cuts, hinge lines, mount offsets, rotor plane
heights, blades, skids and colours are visual estimates, not engineering clearances. The model
shows the PT1.5 visual reference hardware (MAD V8013 PRO 150KV lift motors with FLUXER PRO
26×7.8, Hobbywing Platinum FW 5230 380KV pusher with APC 20×12); the simulated hardware comes from
each run's aircraft profile.

SHA-256 (checked by `tests/test_fly_view.py`):
- `spearhead-pt15-v2.glb`: `a70fe39e880a7a2be8c4174352a522603267502b4f617566f3eaf5e8c48107f3`
