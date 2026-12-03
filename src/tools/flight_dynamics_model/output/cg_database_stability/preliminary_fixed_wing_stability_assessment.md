# Preliminary Fixed-Wing Stability Assessment and CG Sensitivity Analysis

## Objective

This analysis was performed to understand how the preliminary fixed-wing aircraft stability characteristics change as the aerodynamic moment reference point, treated in this study as the CG/reference location, moves forward along the body x-axis. The work connects the latest Nondimit-generated aerodynamic databases with the current flight dynamics model (FDM) trim, linearization, and stability workflow.

The core engineering question was whether the delivered aerodynamic database could support a stable fixed-wing trim condition, and where the transition from unstable to stable behavior occurs as the reference location moves from `x = -0.15 m` toward `x = 0.0 m`. Additional intermediate databases were generated near the transition region to refine the stability boundary.

The results should be treated as a preliminary stability assessment. They are useful for trend identification, reference-location selection, and prioritizing follow-on validation, but they are not flight-clearance results.

## Methodology

The aerodynamic cases were generated from the drag-corrected ADB using Nondimit. Each database contains nondimensional aerodynamic force and moment coefficients, plus metadata describing the reference values and moment center used during export. The FDM consumes the nondimensional coefficient columns, reconstructs dimensional forces and moments using the database reference values, and applies the database moment center/CG location during the aerodynamic force and moment calculation.

For each database, the workflow was:

1. Load the aerodynamic database and verify metadata.
2. Trim the fixed-wing model using the current FDM longitudinal trim workflow.
3. Linearize the reduced fixed-wing model around trim.
4. Compute static stability derivatives.
5. Compute dynamic stability modes from the longitudinal and lateral-directional state matrices.
6. Compare stability metrics across reference locations.
7. Check that Nondimit moment transfer behavior is physically consistent across the generated databases.

The reference values used by the generated databases are:

| Quantity | Value |
| --- | ---: |
| Density, rho | `1.09 kg/m^3` |
| Reference velocity | `25 m/s` |
| Dynamic pressure | `340.625 Pa` |
| Reference area | `1.805 m^2` |
| Reference span | `3.95 m` |
| Reference chord | `0.457 m` |

The original four requested cases were:

| Case | Moment Center / CG, m | Database |
| --- | --- | --- |
| Nominal | `(-0.15, 0.0, 0.15)` | `adb_v1_1_drag_correction` |
| Case M10 | `(-0.10, 0.0, 0.15)` | `adb_v1_1_drag_correction_m10` |
| Case M5 | `(-0.05, 0.0, 0.15)` | `adb_v1_1_drag_correction_m5` |
| Case 0 | `(0.0, 0.0, 0.15)` | `adb_v1_1_drag_correction_0` |

Additional refinement cases were added to locate the stability transition more precisely:

| Case | Moment Center / CG, m | Database |
| --- | --- | --- |
| Case M8 | `(-0.08, 0.0, 0.15)` | `adb_v1_1_drag_correction_m8` |
| Case M65 | `(-0.065, 0.0, 0.15)` | `adb_v1_1_drag_correction_m65` |
| Case M6 | `(-0.06, 0.0, 0.15)` | `adb_v1_1_drag_correction_m6` |
| Case M5p5 | `(-0.055, 0.0, 0.15)` | `adb_v1_1_drag_correction_m5p5` |

The Nondimit moment transfer check showed that the force coefficients are consistent across databases, with maximum force coefficient differences at the `1e-4` level from export rounding. The dimensional moment differences matched the expected moment-transfer relation to within approximately `5e-5 N*m`, which supports the interpretation that the observed stability trend is caused by reference-location movement rather than unrelated aerodynamic changes.

## Individual Case Results

### Nominal: x = -0.15 m

Trim converged at approximately `alpha = 1.50 deg`, elevator `+1.52 deg`, and throttle `0.156`. The case is statically unstable in pitch, with positive `Cm_alpha = +0.9855`. Directional static stability is positive, with `Cn_beta = +0.0243`, and lateral static stability is negative, with `Cl_beta = -0.0100`.

Dynamically, the short-period mode is unstable. The phugoid mode is stable but lightly damped, with damping ratio about `0.119`. Roll is stable and spiral is stable. A Dutch-roll complex pair was not identified by the current reduced lateral-directional model.

Overall, this case is not suitable as a baseline for fixed-wing stability development. It provides the aft/reference starting point for the sweep and confirms the expected unstable pitch behavior at the original reference location.

### Case M10: x = -0.10 m

Trim converged at approximately `alpha = 1.74 deg`, elevator `-1.88 deg`, and throttle `0.161`. Pitch static stability improves relative to nominal but remains unstable, with `Cm_alpha = +0.4469`. Directional and lateral static derivatives remain in the expected sign directions, with `Cn_beta = +0.0286` and `Cl_beta = -0.0107`.

The short-period mode remains unstable. The phugoid is stable and more strongly damped than nominal, with damping ratio about `0.345`. The spiral mode is weakly unstable, with a very small positive real eigenvalue, while roll remains stable. No Dutch-roll complex pair was identified.

This case shows improvement in longitudinal behavior but is still not an acceptable stability baseline.

### Case M8: x = -0.08 m

Trim converged at approximately `alpha = 1.85 deg`, elevator `-3.32 deg`, and throttle `0.163`. Pitch static stability is close to neutral but still unstable, with `Cm_alpha = +0.1556`. Directional stability remains positive and lateral static stability remains negative.

The short-period mode is still unstable, although the longitudinal trend continues to improve. The phugoid remains stable and comparatively well damped. Roll is stable, and spiral is stable.

This case is important because it narrows the transition region: it is near neutral in static pitch stability, but it has not crossed into acceptable longitudinal dynamic behavior.

### Case M65: x = -0.065 m

Trim converged at approximately `alpha = 1.92 deg`, elevator `-4.43 deg`, and throttle `0.165`. Static pitch stability has crossed to the stable sign, with `Cm_alpha = -0.0657`. Directional and lateral static derivatives remain physically consistent.

Despite the stable static pitch sign, the dynamic longitudinal system remains unstable. The previous oscillatory phugoid/short-period separation becomes less clear in the current reduced model, and the longitudinal roots include unstable real behavior. Roll and spiral are stable. No Dutch-roll complex pair was identified.

This case is the first sampled case with stable static pitch derivative, but it is not dynamically acceptable.

### Case M6: x = -0.06 m

Trim converged at approximately `alpha = 1.95 deg`, elevator `-4.81 deg`, and throttle `0.165`. Static pitch stability improves further, with `Cm_alpha = -0.1388`.

The dynamic longitudinal response remains unstable in the current model. This case is close to the dynamic stability transition but does not yet provide a stable short-period response. Roll and spiral are stable. No Dutch-roll complex pair was identified.

This case helps bracket the transition: static stability has clearly improved, but dynamic stability has not fully recovered.

### Case M5p5: x = -0.055 m

Trim converged at approximately `alpha = 1.98 deg`, elevator `-5.19 deg`, and throttle `0.166`. Static pitch stability is stable, with `Cm_alpha = -0.2148`. Directional and lateral static derivatives remain in the expected directions.

This is the first sampled case where the longitudinal dynamic modes are stable in the current workflow. The short-period mode is stable and strongly damped, with damping ratio about `0.961`. The phugoid is stable but low frequency, with damping ratio about `0.262`. Roll and spiral are stable.

This case is the best current marker for the aft edge of the stable region in the sampled data. Because it sits near the dynamic transition, it should be treated as a boundary case rather than a high-margin baseline.

### Case M5: x = -0.05 m

Trim converged at approximately `alpha = 2.01 deg`, elevator `-5.57 deg`, and throttle `0.167`. Static pitch stability is stable, with `Cm_alpha = -0.2914`. Directional stability remains positive, and lateral static stability remains negative.

The short-period mode is stable, with damping ratio about `0.654` and natural frequency about `6.81 rad/s`. The phugoid is stable but very lightly damped, with damping ratio about `0.052`. Roll and spiral are stable. No Dutch-roll complex pair was identified.

This case is a stronger practical development candidate than Case M5p5 because it has more static and dynamic margin while remaining close to the identified transition region.

### Case 0: x = 0.0 m

Trim converged at approximately `alpha = 2.29 deg`, elevator `-9.73 deg`, and throttle `0.172`. Static pitch stability is strongest among the sampled cases, with `Cm_alpha = -1.0371`. Directional static stability also increases, with `Cn_beta = +0.0344`, and lateral static stability magnitude increases, with `Cl_beta = -0.0140`.

The short-period mode is stable and well damped, with damping ratio about `0.510` and natural frequency about `8.73 rad/s`. The phugoid is stable but very lightly damped, with damping ratio about `0.047`. Roll and spiral are stable. No Dutch-roll complex pair was identified.

This is the most stable sampled case by longitudinal static and dynamic metrics, but it requires the largest elevator trim deflection. That makes it useful as a forward-stability bound, not necessarily the best immediate baseline without additional control authority and mass-property validation.

## Comparative Analysis

### Trim and Static Stability Summary

| Case | x_ref, m | Alpha, deg | Elevator, deg | Throttle | Cm_alpha | Cn_beta | Cl_beta |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Nominal | -0.150 | 1.5005 | +1.5157 | 0.1563 | +0.9855 | +0.0243 | -0.0100 |
| M10 | -0.100 | 1.7432 | -1.8846 | 0.1608 | +0.4469 | +0.0286 | -0.0107 |
| M8 | -0.080 | 1.8458 | -3.3242 | 0.1630 | +0.1556 | +0.0286 | -0.0110 |
| M65 | -0.065 | 1.9248 | -4.4307 | 0.1647 | -0.0657 | +0.0286 | -0.0112 |
| M6 | -0.060 | 1.9516 | -4.8077 | 0.1653 | -0.1388 | +0.0286 | -0.0113 |
| M5p5 | -0.055 | 1.9787 | -5.1878 | 0.1659 | -0.2148 | +0.0286 | -0.0114 |
| M5 | -0.050 | 2.0061 | -5.5737 | 0.1665 | -0.2914 | +0.0287 | -0.0115 |
| 0 | 0.000 | 2.2937 | -9.7286 | 0.1719 | -1.0371 | +0.0344 | -0.0140 |

As the reference location moves forward, the model requires more negative elevator trim and slightly higher angle of attack and throttle. The pitch static derivative `Cm_alpha` decreases monotonically, crossing from unstable to stable between `x = -0.08 m` and `x = -0.065 m`. Linear interpolation places the static pitch-stability crossing near `x = -0.0695 m`.

Directional stability, represented by `Cn_beta`, remains positive across all cases and increases modestly toward the forward-most case. Lateral static stability, represented by negative `Cl_beta`, also strengthens slightly as the reference moves forward.

### Dynamic Stability Summary

| Case | Short-Period | Short-Period Damping | Phugoid | Phugoid Damping | Spiral | Roll |
| --- | --- | ---: | --- | ---: | --- | --- |
| Nominal | Unstable | -0.662 | Stable | 0.119 | Stable | Stable |
| M10 | Unstable | -0.865 | Stable | 0.345 | Weakly unstable | Stable |
| M8 | Unstable | -0.932 | Stable | 0.715 | Stable | Stable |
| M65 | Unstable | n/a | Not cleanly identified | n/a | Stable | Stable |
| M6 | Unstable | n/a | Not cleanly identified | n/a | Stable | Stable |
| M5p5 | Stable | 0.961 | Stable | 0.262 | Stable | Stable |
| M5 | Stable | 0.654 | Stable | 0.052 | Stable | Stable |
| 0 | Stable | 0.510 | Stable | 0.047 | Stable | Stable |

The dynamic longitudinal transition occurs later than the static `Cm_alpha` crossing. Static pitch stability appears near `x = -0.0695 m`, while the sampled dynamic transition occurs between `x = -0.06 m` and `x = -0.055 m`. Interpolation of the short-period stability trend places the dynamic transition near `x = -0.0575 m`.

The most sensitive response is longitudinal stability, especially the short-period behavior. Directional and lateral static metrics move in the expected direction but are less sensitive. The lateral-directional model does not produce a Dutch-roll complex pair in these analyses; this should be treated as a model limitation or missing-physics warning, not as evidence that Dutch-roll behavior is absent in the real aircraft.

### Stability Trend

The observed trend is physically consistent with moving the aerodynamic moment reference/CG forward. Forward movement increases the stabilizing pitch moment contribution from vertical aerodynamic force, driving `Cm_alpha` from positive to negative and eventually stabilizing the short-period mode. The trend is also consistent with the Nondimit moment-transfer verification: forces remain effectively unchanged while moments shift according to the reference-location offset.

The key transition points are:

| Transition | Approximate x Location |
| --- | ---: |
| Static pitch stability, `Cm_alpha = 0` | `-0.0695 m` |
| Dynamic short-period stability | `-0.0575 m` |
| First sampled dynamically stable case | `-0.055 m` |

Supporting plots are available in:

- `plots/cm_alpha_vs_reference_x.png`
- `plots/damping_ratio_vs_reference_x.png`
- `plots/natural_frequency_vs_reference_x.png`
- `plots/eigenvalue_locations.png`
- `plots/trim_trends.png`
- `plots/cn_beta_vs_reference_x.png`
- `plots/cl_beta_vs_reference_x.png`

## Findings

The nominal, M10, and M8 cases are statically unstable in pitch and dynamically unstable in the short-period response. M65 and M6 are statically stable in pitch, but still dynamically unstable in the current FDM linearization. M5p5, M5, and Case 0 are dynamically stable in the identified longitudinal modes.

The most stable sampled case by raw longitudinal stability metrics is Case 0. However, it requires the largest elevator trim deflection and is farthest forward, so it should not automatically become the development baseline without validating control authority, mass properties, and the full control model.

The recommended baseline for near-term development is Case M5, `x = -0.05 m`, because it has more stability margin than the first stable sampled case while still staying close to the identified transition region. Case M5p5, `x = -0.055 m`, should be retained as the current sampled estimate of the aft stability boundary. The acceptable CG/reference region from this preliminary model appears to begin near `x = -0.055 m`, but this boundary should be refined before being used as an operational envelope.

Important limitations remain:

- The FDM uses preliminary inertia, propulsion, and control assumptions.
- The aerodynamic database does not include full control-surface/rate-effect coverage.
- The lateral-directional model did not produce a Dutch-roll complex pair, which is physically suspicious for a complete aircraft model.
- Stability conclusions are based on linearization around modeled trim conditions and should be validated with higher-fidelity simulation and updated mass properties.
- The analysis treats each Nondimit-generated moment-center database independently and assumes the database metadata is the source of truth.

## Recommendations

Use the latest Nondimit-generated drag-corrected ADB metadata as the source of truth for reference values and moment centers. Future aerodynamic database exports should preserve explicit metadata for density, velocity, dynamic pressure, area, span, chord, and moment center so the FDM can detect stale assumptions automatically.

For near-term CG studies, focus refinement around `x = -0.06 m` to `x = -0.05 m`, with particular attention to the interval between the estimated dynamic transition at `x = -0.0575 m` and the more stable M5 case at `x = -0.05 m`. The M5p5 database should be treated as a boundary case, and M5 should be used as the practical development baseline until better validation is available.

The FDM should be improved by replacing placeholder mass properties with measured or authoritative values, adding control-surface and rate-derivative effects, and strengthening lateral-directional modeling so Dutch-roll behavior can be assessed directly. The trim and linearization tools should also report control authority margins, not just convergence.

Additional validation should include independent moment-transfer spot checks, time-domain perturbation simulations around trim, updated control authority checks, and comparison against any available higher-fidelity aerodynamic or flight-test data.

## Conclusion

The CG/reference sweep identified a clear and physically consistent stability trend: moving the aerodynamic moment reference/CG forward improves longitudinal stability. Static pitch stability appears near `x = -0.0695 m`, while dynamic short-period stability appears closer to `x = -0.0575 m`. The first sampled dynamically stable case is M5p5 at `x = -0.055 m`, and M5 at `x = -0.05 m` provides a stronger near-term baseline candidate.

The results support continuing fixed-wing stability development using the forward-shifted databases, especially M5 and nearby cases, while treating the current findings as preliminary until mass properties, control authority, and lateral-directional dynamics are validated more completely.
