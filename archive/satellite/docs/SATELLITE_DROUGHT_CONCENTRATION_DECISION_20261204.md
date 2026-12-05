# Completed satellite drought concentration extension: terminal exploratory decision
2026-12-04. Run 47289840477, job 144895307072, artifact 15819802987, analysis commit 1bc8277e1c38b7a5af0521b2f7651b2427f21411. Full RESULT_JSON archived as results/satellite_drought_concentration_v1_20261204.json. Original M1/M2 manuscript/HOLD and sealed ledger unchanged.

## Pre-outcome eligibility
Quiet-year calendar repair 00d182d1ce190148184673d8b5e1488135093d2a reproduced all previous published counts: 504 cells/1493 events/301 blocks; forest-rich 39/113/31; stable forest 33/91; forest grid 1316/126/105. Regional forest counts exactly 21/57/17, 7/23/5, 11/33/9. Matching counts do not certify row-by-row equivalence to unavailable previous local code. A pandas area-weight array coercion was corrected without changing weights. Fixed NDVI mask leaves forest-rich 29 cells/81 events/24 blocks; below frozen 30-cell gate. NA forest 16/42/13 fails target rank; WE 5/16/4 and EA 8/23/7 fail support. No fitted forest primary or regional forest coefficients are authorized.

## All-vegetation secondary (182 cells/543 events/128 blocks)
Coefficients 100 x NDVI per unit antecedent summer rainfall asymmetry A; conditional 95% spatial multiplier intervals. A is half the absolute difference of standardized annual summer rainfall anomalies, not a measure of accumulated physical drought.
| Sector | Cells/events | During D | Post P | Phase P-D | Pre B | P-B |
|---|---:|---|---|---|---|---|
| All | 182/543 | +0.034 [-0.277,0.370] | -0.013 [-0.313,0.267] | -0.047 [-0.494,0.364] | -0.022 [-0.307,0.300] | +0.010 [-0.436,0.418] |
| NA | 56/168 | +0.105 [-0.580,0.707] | -0.661 [-1.164,-0.133] | -0.766 [-1.393,-0.082] | -0.646 [-1.100,-0.186] | -0.015 [-0.654,0.614] |
| WE | 54/159 | +0.477 [-0.114,1.114] | -0.131 [-0.603,0.459] | -0.608 [-1.331,0.126] | +0.263 [-0.208,0.576] | -0.394 [-0.950,0.364] |
| EA | 72/216 | -0.897 [-1.289,-0.554] | +0.012 [-0.444,0.375] | +0.909 [0.340,1.319] | +0.147 [-0.215,0.534] | -0.135 [-0.782,0.385] |

Pooled area, 10-degree, detrended and QC<=1 panels do not establish a delayed negative association; both-dry subset 36/76/32 has unresolved target rank. QC<=1 retains only 90/266 overall and 8/25 forest-rich. QC0 no vegetated support. Sparse-tree secondary 59/168 pooled and 36/98 QC<=1 do not meet compound phase criterion. No search across thresholds. The overall delayed concentration criterion fails. Regional opposite phase directions are noteworthy exploratory heterogeneity, not a formal cross-region interaction test. In NA the negative post association is already present before the focal drought; P-B is near zero. In EA a negative during association is not retained afterward; a positive P-D does not establish adaptive recovery or mechanism. This optical, coarse, selected panel cannot infer forest physiology or tree growth. Regional bins are longitude sectors, not precise continents. No causal claims or new confirmatory endpoints (increment 0).

## Next outcome-aware audit (descriptive, not independent confirmation)
Freeze all three regional pairwise phase contrasts, pre/post/local-reference decomposition, and exact common-cell primary versus QC<=1 comparison. Recompute point estimates by pairwise within-cell differences, independently of weighted demeaning; use same spatial block multipliers for paired QC differences and independent block weights across disjoint regions. No new selection, threshold changes, new sealed endpoint, or promotion of regional sign as global law. Preserve all results including unresolved and sign reversals.
