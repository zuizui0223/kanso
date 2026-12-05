# VIIRS independent-sensor native QA result — terminal diagnostic
2026-12-04. Corrected native schema lock 2ed69dacaf4b3d7025ca4638b819a1e7c27ecb00. Raw acquisition run 47304418944, 2014/2015 artifacts 15825013030/15824673263. Final corrected native analysis run 47304991687, job 144945609498, artifact 15824609068, commit 2dc1aff212e9e11024fe7faf457714aaf26a6ee0. All eight fixed daily sources, 52,416 raw opportunities, all 182 cells eligible. Synthetic native QA checks passed. Native result receipt results/viirs_native_support_v2_20261204.json. Repeated computation after restoring literal NA sector label agrees on primary, all sensitivities, forest/day summaries and environment model to maximum numerical discrepancy 1.67e-16. The initial catalog-decoded analysis is invalid; do not use it.

## Results
| Forest context | Cells | Native cloud/shadow-clear fraction | Absolute clear per planned opportunity | Strict native fraction |
|---|---:|---:|---:|---:|
| Rich |29|0.22140|0.20761|0.21754|
| Middle |94|0.30316|0.29133|0.30013|
| Sparse |59|0.41822|0.40007|0.40727|

Primary rich-minus-sparse difference -0.19683 [-0.25227,-0.13604], conditional 5-degree spatial multiplier interval, 75 blocks. Absolute clear contrast -0.19246 [-0.24545,-0.13363]; 10-degree interval [-0.26078,-0.12673]; coastal-inclusive contrast -0.19538 [-0.25069,-0.13401]; stricter native criterion -0.18974 [-0.24429,-0.12926]. Forest-rich fraction lower on all eight fixed dates, not eight independent biological tests. Frozen corrected recurrence gate passes. Only one cell passes the fixed six-of-eight and 29-of-36 secondary gate, so that binary endpoint is sparse.

Across all 182 cells and 128 blocks, fixed environment model achieved spatial OOF R2=0.541, relative MSE reduction 54.6% vs training mean. Descriptive conditional slope per SD forest cover -0.0200 [-0.0386,-0.00093]; summer precipitation CV +0.0926 [0.0615,0.1187]; latitude and mean precipitation intervals cross zero. Prior AVHRR strict retained vs excluded native VIIRS clear fractions 0.34175 vs 0.31342, descriptive only.

## Interpretation and boundaries
Positive measurement-support recurrence across different sensors in the same AVHRR-conditioned domain: long-term AVHRR strict retention was lower in forest-rich cells, and VIIRS daily clear observation fraction is also lower there. Neither outcome establishes a causal effect of forests on clouds or that clouds explain prior AVHRR cohort selection. Eight snapshots over two years are not a 34-year replication, and geographic domain is shared, not independent. The earlier drought response and regional phase conclusions remain unsupported. Do not equate the distinct quality measures or claim global forest representativeness. The source-native QA correction and NA summary-label repair are documented. New sealed confirmatory endpoints 0; original M1/M2 manuscript/HOLD and ledger unchanged.

Next independent step, if pursued: use an outcome-blind geographic target defined independently of AVHRR coverage, fixed common seasonal dates and matched acquisition opportunities, so product recurrence can be assessed without conditioning on earlier observability. Do not tune thresholds or dates in this finished panel.
