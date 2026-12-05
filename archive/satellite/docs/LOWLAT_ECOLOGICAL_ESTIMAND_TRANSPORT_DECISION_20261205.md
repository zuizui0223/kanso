# Ecological estimand transport: completed reference benchmark

2026-12-05. Protocol commit 1dcdf23128b3ed9826abc9b2f3952e0f0da94081, execution 3c58ab7561d85ec67844b8c069149b1aa20d4007, completed run 47420888891/job 145348812369, artifact 15888355586. Full result results/lowlat_ecological_estimand_transport_v1_20261205.json. Target and QA masks unchanged; all 473 cells had common-subcell MOD44B 2000–2015 reference, exact baseline reproduction (max error 0), stages 473/256/35 cells, 148/86/22 five-degree blocks. Separate reference optical product, not ground truth.

## Equal-cell main results
Outcome means (percentage points); gradients are percentage points per full-target SD of log(1+May–Aug precipitation).

| Reference estimand | Full | Primary | Strict | Strict minus full (paired 95% interval) |
|---|---:|---:|---:|---:|
| 2000 cover mean | 15.218 | 24.025 | 12.224 | -2.994 [-7.967,3.045] |
| 2000 cover marginal gradient | 12.419 | 37.981 | 40.888 | +28.469 [12.012,48.198] |
| 2000 cover adjusted gradient | 5.400 | 25.584 | 43.330 | +37.929 [23.062,50.534] |
| 2000–2015 cover change mean | 0.301 | 0.488 | 1.520 | +1.219 [0.176,2.246] |
| Change marginal gradient | 0.217 | 0.143 | 1.177 | +0.960 [-2.105,4.515] |
| Change adjusted gradient | 1.351 | 1.444 | -3.146 | -4.498 [-11.986,1.208] |

Baseline mean's opposing shifts +8.807 [5.996,11.782] and -11.801 [-17.322,-5.763] cancel substantially. Baseline marginal gradient instead increases 3.29-fold, predominantly at primary inclusion: +25.562 [18.045,35.201], then +2.907 [-14.187,22.489]. Same conclusions for 10-degree blocks and area weighting; baseline adjusted gradient contrast remains positive. Change mean strict-full remains positive under 10-degree [+0.237,+2.050] and area weights [+0.189,+2.266]; this is a reference-proxy mean difference, secondary to the fixed change-gradient diagnostic. The prespecified main diagnostic (change marginal gradient strict minus full) does not resolve a difference; adjusted change sign flips at point level but interval crosses zero, not a demonstrated reversal. No threshold or outcome rescue.

## Interpretation and limitations
A near-cancelled marginal composition or mean does not imply preservation of a climate gradient. These are different linear projections on different supports, not necessarily bias of an invariant structural parameter. Low rainfall support disappears: minimum log(1+rain) rises from 0.078 to 3.972 to 4.219, and strict maximum falls from 7.695 to 7.002; range restriction and nonlinearity are plausible contributors. Full-target forest cover is a known defining/calibration variable, not independent biological outcome. MOD44B change may share optical-product observation errors and is not measured mortality/biomass or causal climate response. Strict subset small (35 cells, only three rich). Reference benchmark conditional on this frame; no universal generalization. All shifts reconstructed from parent residuals across all paired multiplier draws and point WLS, max absolute residual identity error 1.24e-11 and telescoping error 1.43e-14. Algebraic identities are standard regression algebra, not a novel theorem. The empirical result supports estimand-specific support sensitivity, with the fixed change-gradient endpoint inconclusive. Original M1/M2, HOLD and previous joint gate unchanged. New sealed confirmatory endpoints 0.
