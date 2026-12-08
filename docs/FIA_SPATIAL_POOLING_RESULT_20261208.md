# Spatial aggregation of concurrent mortality-offset budgets across US forests
2026-12-08. Protocol/execution 5eca8cd0cd1703553b2952e103917ea112c8a7d5, run 48034444401/job 147367488824/artifact 16156252241, complete. Source Hogan et al. (2024), [PNAS 121:e2311132121](https://doi.org/10.1073/pnas.2311132121), exact pinned Growth.Rdata SHA256, archived GPCC and original adult plot hashes verified. Prior filter counts and broad G/R/M/N/E point estimates reproduced to 1e-8; original adult positive-gain local coverage reproduced. No old inference rerun or external replication; broad and direct adult sources overlap FIA. 117,584 source records; 94,560 selected unharvested valid remeasurements, 92,752 climate-matched intervals/53,030 physical plots/154 cells. No repeated plot spans cells/blocks. Primary common-support 78,091 intervals/41,679 plots/102 2.5-degree cells/41 nested 5-degree blocks. 30,342 no-low-rainfall-year and 26,894 low-year plots represented (overlap). Equal plots within cell/exposure, average repeated intervals, equal base cells. Not forest-area weighted, not global, not causal drought mortality. Exposure >=1 full low-precipitation year within interval, as original processed source analysis.
 
## Broad scale dependence
H=N+M, implied signed nonmortality gain; A_H=max(H,0) at individual interval, O=min(A_H,M). Alternative A_T=max(T,0), incremental-method total growth with different expansion weights, not same as positive individual increments. H/T negative clipped before aggregation only for capped mortality accounting, not N. 5.26% of equal-plot/cell weighted dry intervals have H<0. For each higher level, cap pooled A by pooled M; preserve underlying equal-cell and plot weights. Nested GPCC grid array index groups 1,2,4,8 (2.5,5,10,20 degrees). Temporal pooling across repeated intervals at same plot within exposure distinguished from spatial pooling. Monotonicity is algebraic; empirical contribution is size/distribution of gaps, not proof of an ecological transfer.
| Level | No low year H | Low year H | Low year T |
|---|---:|---:|---:|
| Interval-local |54.975%|53.612% [48.241,58.867]|53.852%|
| Plot (repeat intervals pooled) |59.088%|55.399%|55.479%|
| 2.5deg cells |85.383%|87.028%|86.551%|
| 5deg |87.689%|88.699%|88.352%|
| 10deg |89.722%|92.868%|92.528%|
| 20deg |93.890%|96.833%|96.631%|
| All cells |100%|100%|100%|
Strictly, total 46.388 percentage-point gap includes 1.787 temporal pooling at repeated plot and 31.629 within-cell spatial pooling, followed by 12.972 coarser spatial pooling. H cell-minus-interval gap 33.416 pp [29.807,36.968], 5-degree block [29.381,37.477]; all-minus-interval 46.388 [41.133,51.759], block [39.971,53.363]. T cell gap 32.699 pp [28.727,36.695], block [27.897,37.070]; all gap 46.148, block [39.539,53.016]. 100% all-cell cap means aggregate A exceeds aggregate M in sampled support and bootstrap, not actual local replacement nor proof that all forests are stable. H gross clipped A/M 179.29%, not previous signed gross 175.31%. Net N retained signed (dry 1.12969 Mg/ha/yr). 

## Robustness and harmonized adult
| Fixed panel | Intervals / cells | Low-year H local | Low-year H 2.5deg | Low-year H all | Cell gap block CI |
|---|---:|---:|---:|---:|---:|
| >=10 plots per group/cell |76,288 / 81|56.98%|92.21%|100%|31.95–39.01 pp|
| Earliest eligible interval/plot |41,656 / 98|55.84%|89.90%|100%|29.96–38.59 pp|
| Paired same physical plots |40,637 / 81|59.98%|93.50%|100%|28.88–38.60 pp|
| Expansion match >=.95 |6,431 / 61|59.51%|88.69%|100%|24.37–33.79 pp|
| Strict adult original positive individual A |8,466 / 26|62.41%|100%|100%|31.56–40.71 pp|
| Strict adult harmonized signed H |8,466 / 26|59.36%|100%|100%|34.78–43.56 pp|
All fixed panels, both broad gain methods, show positive interval-to-cell and interval-to-all gap; no dependency on repeated plots, sparse cells or gain convention. Same adult cohort and identical weights for last two rows; signed H=G+R-Q and strict H=N+M. No inference of source-specific difference in magnitudes because broad/strict selection, regions, interval duration and measurement definitions differ. 

## Geography
East/west defined by base-cell CENTER longitude >=-100 or <-100; both adequate support. Dry east 73 cells/25 blocks/71,689 intervals (both groups); west 29 cells/16 blocks/6,402 intervals. H interval local east 61.747% [54.900,67.262], block [53.910,67.625], west 33.577% [28.187,39.784], block [28.598,40.720]. East 2.5deg 94.755%, all 100%; west 2.5deg 67.998%, all 97.677% [73.410,100], block [70.613,100]. West total unoffset local 66.42%, even though aggregate clipped gain nearly equals mortality. Signed N east +1.624 and west -.114 (western interval includes zero). T local east 61.725%, west 34.462%. Western all-region shortfall point 2.323 pp, uncertainty includes zero; no claim of robust net deficit. A direct east-west difference interval is not provided by original run; complete fixed comparison using archived cell-level summaries, not selecting a new model.
 
## Exposure contrast
Primary H low-year minus no-low-year local -1.363 pp [-8.307,5.162], block [-8.913,5.288]; cell pooling gap +3.008 pp [-2.326,8.330], block [-2.394,7.924]. T agrees direction, both unresolved. Several subsets suggest a larger exposure-related gap, but signs and CIs vary; same-plot local contrast -5.301 pp [-14.439,3.877], high-expansion +4.714 pp unresolved. No general drought-specific decline or increase in aggregation effect established. This study tests concurrent mortality-mass bookkeeping, not post-drought recovery or mortality-induced growth. 

## Decision
Broad selected FIA inventory confirms large quantitative masking of local mortality deficits by coarse aggregation, even with signed gain definitions, repeated-plot weighting and sampling-expansion sensitivity. This is a geographic biomass-budget result, not independent replication or proof of ecosystem-level stability. Monotonic pooling follows min inequality; biological significance is empirical large local mismatch, spatial distribution, and relative contributions of observed demographic processes. Integrate with exact adult growth/entry decomposition, mortality concentration and species allocation; avoid framing entire result as causal drought compensation. 
