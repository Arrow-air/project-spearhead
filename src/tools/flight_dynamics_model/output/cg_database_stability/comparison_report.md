# CG Database Stability Comparison

> Preliminary FDM result. Inertia, control/rate derivatives, and propulsion are placeholders; use for trend investigation, not flight clearance.

## Metadata and Nondimit Consistency

|case|metadata_center_x|max_force_N_error|max_moment_Nm_error|max_force_coeff_error|
|---|---|---|---|---|
|nominal|-0.1500|0.0000|0.0000|0.0000|
|case_m10|-0.1000|0.0000|5.000e-05|1.000e-04|
|case_m8|-0.0800|0.0000|5.000e-05|1.000e-04|
|case_m65|-0.0650|0.0000|5.000e-05|1.000e-04|
|case_m6|-0.0600|0.0000|5.000e-05|1.000e-04|
|case_m5p5|-0.0550|0.0000|5.000e-05|1.000e-04|
|case_m5|-0.0500|0.0000|5.000e-05|1.000e-04|
|case_0|-0.0000|0.0000|5.000e-05|1.000e-04|

The generated databases are force-consistent with the nominal drag-corrected export. Moment columns match the Nondimit transfer formula within rounding tolerance. The generated case metadata says `correction_frame=none`; this is acceptable for these recentered outputs only because they were generated from an already drag-corrected export, not from the raw dense table.

## Summary Table

|case|x_ref_m|alpha_deg|de_deg|throttle|Cm_alpha_per_rad|Cn_beta_per_rad|Cl_beta_per_rad|phugoid_damping_ratio|phugoid_natural_frequency_rad_s|short_period_damping_ratio|short_period_natural_frequency_rad_s|dutch_roll_damping_ratio|roll_damping_ratio|spiral_damping_ratio|
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
|nominal|-0.1500|1.5005|1.5157|0.1563|0.9855|0.0243|-0.0100|0.1188|0.7704|-1.0000|3.0609|n/a|1.0000|1.0000|
|case_m10|-0.1000|1.7432|-1.8846|0.1608|0.4469|0.0286|-0.0107|0.3450|0.9518|-1.0000|1.1421|n/a|1.0000|-1.0000|
|case_m8|-0.0800|1.8458|-3.3242|0.1630|0.1556|0.0286|-0.0110|0.7150|1.0422|-1.0000|0.5748|n/a|1.0000|1.0000|
|case_m65|-0.0650|1.9248|-4.4307|0.1647|-0.0657|0.0286|-0.0112|||-1.0000|0.2528|n/a|1.0000|1.0000|
|case_m6|-0.0600|1.9516|-4.8077|0.1653|-0.1388|0.0286|-0.0113|||-1.0000|0.1164|n/a|1.0000|1.0000|
|case_m5p5|-0.0550|1.9787|-5.1878|0.1659|-0.2148|0.0286|-0.0114|0.2624|0.1728|0.9613|4.5468|n/a|1.0000|1.0000|
|case_m5|-0.0500|2.0061|-5.5737|0.1665|-0.2914|0.0287|-0.0115|0.0517|0.4756|0.6539|6.8131|n/a|1.0000|1.0000|
|case_0|-0.0000|2.2937|-9.7286|0.1719|-1.0371|0.0344|-0.0140|0.0468|0.5413|0.5103|8.7319|n/a|1.0000|1.0000|

## Stability Transition Estimate

- `Cm_alpha = 0` crossing by linear interpolation: `x ≈ -0.0695 m` between `case_m8` and `case_m65`.
- Short-period damping-ratio sign crossing by linear interpolation: `x ≈ -0.0575 m` between `case_m6` and `case_m5p5`.
- First sampled case with stable longitudinal static sign and stable short-period mode: `case_m5p5`.

## Stability Evolution

- Longitudinal static stability improves strongly as x moves from -0.15 m toward 0.0 m. `Cm_alpha` remains positive/unstable through M8, becomes slightly negative at M65, and is more negative at M6/M5p5/M5.
- Directional static stability, using body `cmz` as `Cn_beta`, remains positive for all sampled cases and generally increases as the reference moves forward.
- Lateral static stability, using body `cmx` as `Cl_beta`, remains negative for all sampled cases and generally becomes more negative as the reference moves forward.
- The longitudinal dynamic mode is the limiting criterion. Nominal, M10, M8, M65, and M6 have a non-oscillatory unstable short-period/divergence root. M5p5, M5, and Case 0 have stable identified longitudinal modes.
- The lateral-directional reduced model does not produce a complex Dutch-roll pair in any case; all lateral roots are real. This remains physically suspicious for a complete aircraft model and likely reflects placeholder lateral/directional derivatives and the alpha-beta-only ADB.

## Case Ranking

- Most stable case for further longitudinal development: `case_0`.
- Least stable case: `nominal` because it has the largest positive `Cm_alpha` and a positive longitudinal real root.
- First dynamically unstable case in the requested sequence: `nominal`.
- Recommended next sampled reference location for narrowing the dynamic transition: generate a case near `x = -0.0575 m`.
- Recommended sampled reference location for further development can move to `x = -0.055 m` as the first currently sampled case with both static and identified dynamic longitudinal stability; `x=-0.05 m` has more margin.

## Physical Consistency Check

The observed trend is physically consistent with moving the moment reference / CG forward relative to the aerodynamic force resultant: the pitch moment slope becomes more nose-down with increasing alpha, driving `Cm_alpha` downward. M6 and M5p5 bracket the dynamic threshold: M6 is statically stable but dynamically unstable, while M5p5 is dynamically stable in the identified longitudinal modes. The Nondimit generated files also match the expected rigid-body moment transfer. Results that remain physically questionable are the absence of Dutch-roll oscillation and the all-real lateral spectrum; those should be treated as model limitations rather than proof of lateral-directional flight-test readiness.
