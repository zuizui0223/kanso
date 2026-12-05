# Understory drought: complete-trajectory compensation decision

2026-12-02. Follow-up to the previously opened exploratory endpoint ranking. Protocol fixed in commit 117fba836e13d609cbc592de6b8b022109a6931a before fitting. Original invited M1/M2 manuscript and HOLD unchanged. Same source DOI 10.5061/dryad.pnvx0k6x4, Zenodo 12748496; article DOI 10.1111/gcb.17424. Source ZIP SHA256 4c22bc870a80fec9c71a8e90b58dc9f642e704e268f6a148590f3d048745898c, CRC and all six published MD5 and captured SHA256 verified.

852 of 900 planned patches have complete trajectories (GR 148, LP 150, OA 139, BL 134, HS 146, HU 135); 569/750 HS and 454/750 HU shoots qualified, and every one of the 3,069 source increments agrees exactly with successive measured segment-length differences. Moss target is the 2021 marked growth segment, not new 2022 segments or total plant growth. Vascular counts and liverwort areas are recorded stock changes, not the paper's original fitted effects. Complete-case conditioning is post-treatment; no inference to all assigned plants or missing/dead individuals. Native units cannot be pooled.

| Species | Sites | Initial deficit D | Post-drought compensation R | Residual F=D-R |
|---|---:|---|---|---|
| BL (mm²) | 24 | 7.823 [1.758,14.443] | -3.338 [-10.817,4.505] | 11.161 [0.672,21.132] |
| GR (leaves) | 25 | 8.627 [4.253,13.040] | -9.240 [-18.281,-1.226] | 17.867 [8.679,27.974] |
| HS (mm) | 25 | 7.686 [6.489,8.990] | 4.497 [2.646,6.204] | 3.189 [1.692,4.711] |
| HU (mm) | 24 | 8.658 [7.262,10.269] | 1.319 [-1.879,4.333] | 7.340 [4.064,10.888] |
| LP (leaves) | 25 | 5.827 [-0.828,12.147] | 4.827 [-4.133,13.787] | 1.000 [-8.788,11.134] |
| OA (leaves) | 23 | 5.196 [2.167,8.362] | 0.877 [-2.740,4.638] | 4.319 [-0.435,9.471] |

Conditional 5,000 paired-site bootstrap percentile intervals. HS alone passes all three partial-compensation gates, recovered fraction R/D 0.585119 [0.367875,0.774677]. Stricter complete support (24 sites) fraction 0.588720 [0.352397,0.809343]; common all-six-species subset (22 sites) retains positive D,R,F intervals. GR additional post-drought loss is not robust to baseline normalization, though its residual deficit is. BL residual interval includes zero in stricter/common subsets. LP/OA zero-containing residual intervals do not establish full recovery.

## Independent-patch contrast

All possible disjoint early/late transplant assignments within each arm averaged per site; cross-site centering excludes same-site products. Exhaustive enumeration validates each site cross-product, and direct recomputation from exported patch CSV independently confirms every primary mean. Covariance scaled by fixed observed same-patch SD product (not a bounded correlation coefficient).

| Species | Sites | Ordinary scaled covariance | Distinct-patch scaled covariance [95% interval] |
|---|---:|---:|---|
| BL | 21 | -0.0413 | -0.1568 [-0.4660,0.2106] |
| GR | 24 | 0.0171 | 0.0648 [-0.2774,0.4488] |
| HS | 24 | 0.5573 | 0.2820 [-0.0821,0.6562] |
| HU | 23 | -0.0014 | -0.1388 [-0.5306,0.2290] |
| LP | 25 | 0.2115 | -0.2677 [-0.7261,0.1563] |
| OA | 23 | -0.0989 | 1.2171 [-0.4496,4.2099] |

HS ordinary covariance 8.593 [3.257,14.726] mm²; distinct-patch 4.348 [-1.266,10.118]. No species passes positive or negative distinct-patch interval gate. This does not establish that shared measurement caused the ordinary association; alternative site effects, attrition, loss of precision, and shared environmental covariates remain. The preregistered-in-branch recurrent association criterion fails. 

Decision: descriptive partial compensation in HS, consistent with the original paper's late-growth rebound and incomplete recovery. Rate/size distinction already established (10.1111/1365-2745.13576). Not integrated ecosystem recovery debt, all-cohort compensation, a demonstrated compensatory mechanism, or an independent confirmation. Close at frozen scope; do not search additional thresholds. New confirmatory endpoints 0.

Local verified ZIP 284b_understory_compensation_results_20261202.zip (461781 bytes), SHA256 7dbb57fc6bd419c19bc9639d77101a0639699dea38a85ce5aa84a5a125fe602d, CRC and ten manifest payloads verified. Includes original source ZIP, exact local analyze_compensation.py SHA256 6292bb197086bd7b1dd0e70b68a08bd1c75f4bb9419219c389056b767ceb0001, full summary.json SHA256 6abcaf6c959a071f75f53b9c5b8b02333bbab0cc1a3f7ebce75e5b7d2ad53f16, complete patch/shoot tables, paired-site results, covariance products and run log. Repository receives this durable result record and protocol; exact executed source and full outputs are in the local ZIP, not committed.
