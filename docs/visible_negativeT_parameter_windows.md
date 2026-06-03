# Visible negative-temperature RJ parameter windows

## Baseline preserved on 2026-05-28

Script snapshot:

- `waveguide_subspace_rj_main_nlphase_visibleT_N14_baseline.m`

Physical/numerical setting:

- `N = 14`, so the array has `Ns = 2*N+1 = 29` waveguides.
- `V_step = 4*pi`
- `disorder = 0.35`
- `P_L0 = 1`, `P_R0 = 1`
- `chi = 2.5`
- `zmax = 160`
- `steps_per_unit = 12`
- `Nr = 30`
- `num_sel_L = 5`
- `num_sel_R = 6`
- `R_init_strategy = 'spread'`
- `R_offset = 2`
- `R_spread_span = 9`

Verified late-time diagnostics:

- `T_L_late = 0.0374147`
- `mu_L_late = -2.10731`
- `errL_late = 0.115256`
- `RJcontrastL = 55.8781`
- `T_R_late = -0.381755`
- `mu_R_late = -6.49353`
- `errR_late = 0.167949`
- `RJcontrastR = 2.00437`
- `leakL = leakR = 1.6389e-3`
- `UdriftL = 0.060731`
- `UdriftR = 0.0014656`
- `mean-trajectory max(dphi_NL/dz) = 0.885473 rad/unit-z`
- `worst-case max(dphi_NL/dz) = 1.94913 rad/unit-z`

Interpretation:

- This is a usable short-window baseline because `T_L > 0`, `T_R < 0`, leakage is small, and the right RJ curve is not close to uniform.
- `RJcontrastR = max(RJ_R)/min(RJ_R)` should remain appreciably larger than 1 when screening future negative-temperature candidates.
- The baseline intentionally accepts a relaxed right-side RJ error because visible negative-temperature curvature is more important than a nearly flat, negative-infinite-temperature fit.

## Short propagation scan with zmax <= 100

Scan script:

- `scan_short_z100_N18_window.m`
- Result file: `scan_short_z100_N18_window_result.mat`

Constraint:

- `zmax <= 100`
- `chi <= 2.5`
- `worst-case max(dphi_NL/dz) < pi`
- `T_L > 0`, `T_R < 0`
- visible right RJ shape, monitored by `RJcontrastR = max(RJ_R)/min(RJ_R)`

Validated candidate A, larger array:

- Script: `waveguide_subspace_rj_main_short_z100_N18_visible_candidate.m`
- `N = 18`, `Ns = 37`
- `zmax = 100`
- `chi = 2.5`
- `disorder = 0.35`
- `num_sel_L = 5`
- `num_sel_R = 7`
- `R_init_strategy = 'spread'`
- `R_offset = 2`
- `R_spread_span = 13`
- `T_L_late = 0.0218054`
- `errL_late = 0.350517`
- `T_R_late = -0.408545`
- `errR_late = 0.211955`
- `RJcontrastR = 1.68229`
- `leakL = leakR = 7.3735e-4`
- `UdriftL = 0.0491265`
- `UdriftR = 0.0021517`
- `worst-case max(dphi_NL/dz) = 1.69843 rad/unit-z`

Validated candidate B, shorter compact array:

- Script: `waveguide_subspace_rj_main_short_z80_N14_candidate.m`
- `N = 14`, `Ns = 29`
- `zmax = 80`
- `chi = 2.5`
- `disorder = 0.25`
- `num_sel_L = 7`
- `num_sel_R = 6`
- `R_init_strategy = 'spread'`
- `R_offset = 2`
- `R_spread_span = 10`
- `T_L_late = 0.0665330`
- `errL_late = 0.234213`
- `T_R_late = -0.757685`
- `errR_late = 0.196933`
- `RJcontrastR = 1.41897`
- `leakL = leakR = 1.6268e-3`
- `UdriftL = 0.0356359`
- `UdriftR = 0.0014841`
- `worst-case max(dphi_NL/dz) = 1.62002 rad/unit-z`

Interpretation:

- Under `zmax <= 100`, the larger `N=18` array improves leakage and can give a clearer negative-temperature right-subspace RJ slope, but the left subspace does not fully thermalize within this short propagation window.
- The compact `N=14, zmax=80` candidate is currently the most balanced short-propagation option.
- For a larger array to outperform the compact case at `zmax <= 100`, the next scan should change the left initial condition or add a more effective mixing mechanism rather than only increasing `N`.
