# Executive Summary: CG-Referenced ADB Stability Trend

Eight Nondimit-generated aerodynamic databases were analyzed with the current FDM workflow, using each database metadata moment center as the aircraft CG/reference point. The cases move the reference x location from `-0.15 m` to `0.0 m` while keeping `y=0.0 m` and `z=0.15 m`.

The new M5p5 case at `x=-0.055 m` is the first sampled case that is both statically stable in pitch and dynamically stable in the identified longitudinal mode. It has `Cm_alpha = -0.2148 /rad` and short-period damping ratio `+0.9613`. M6 at `x=-0.060 m` remains statically stable but dynamically unstable, with short-period damping ratio `-1.0000`.

Linear interpolation places the `Cm_alpha=0` crossing near `x=-0.0695 m`, while the short-period damping sign crossing is near `x=-0.0575 m`. Directional and lateral static metrics remain favorable across all sampled cases. The stability trend is physically consistent: moving the reference/CG forward makes the pitching-moment slope more stabilizing.

The lateral-directional dynamic result is still not flight-test credible by itself because no Dutch-roll complex pair is identified in any case; the lateral reduced eigenspectrum remains all real, likely due to placeholder inertia/control-rate derivatives and alpha-beta-only ADB data. Recommended next Nondimit case for narrowing the dynamic transition is near `x=-0.0575 m`.
