# Species allocation beyond size-conditioned expectations (FIA, 2026-12-07)

Outcome-aware retrospective extension of the complete 15-state analysis, not independent replication and no new sealed 284b endpoints. Fixed protocol 7b07c77cd775ac5f6e5ebddae4fc050246aa2583; execution 1b56d32ba35a44acd3240af7a5c0fbdf57b0cada; successful run 47755532435/job 146418748825/artifact 16031288675. Initial run 47755419565 failed due to pandas Series.dt accessor collision with the numerical interval column; repaired explicit indexing, without changing the null or eligible cohort. All 15 state jobs and final summary successful, exact original 60 archive hashes and GPCC, state receipts and all original plot-level values verified. 17,455 plot pairs reconstructed only because prior artifacts lacked individual species increments. Primary 8,466 complete-accounting plots,26 GPCC cells; sensitivity 9,926 >=95% resolved plots,26 cells. All results, source hashes and state artifact IDs in [JSON](../results/fia_species_allocation_null_v1_20261207.json). No new independent sample.

## Estimand and result
Hold species, survivor identities, initial biomass, deaths and their species, entrant gains, positive survivor increments within baseline DBH x factor-of-two mass strata, and plot totals fixed. Shuffle positive survivor gains (including zero) across measured survivors in each stratum 499 times. X= min(total positive gains,total mortality) - within-species allocation. Thus X excess over null is an equal and opposite decrease in within-species allocation; total offset and net stock accumulation cannot change. No causal mortality-induced growth, drought physiology, functional replacement or net buffering inference.

| Mortality share | No dry | Dry | Dry minus no dry |
|---|---:|---:|---:|
| Observed X/M | 33.592% | 31.766% | -1.826pp [-7.853,3.707] |
| Fine null expected X/M | 32.745% | 30.258% | -2.488pp [-8.593,3.160] |
| Excess X/M | +0.847pp [.515,1.164] | +1.509pp [1.056,2.040] | +.662pp [.178,1.174] |

95% paired whole-cell bootstrap intervals. Five-degree block sensitivity (12 blocks) excess difference +.662pp [.057,1.250]. Dry excess in mass units .02354 [.01652,.03173] Mg aboveground dry biomass/ha/yr; dry MC SE .00854 percentage points. Leave-one-cell-out dry excess 1.342–1.608pp. Informative share of dry mortality 69.07% [62.43,74.87], above the 20% gate; 38.99% of weighted dry plots show nonzero permutation variance. Other plots retained, not selected out. Fine null expected amount is 95.25% of observed dry X/M at point estimates: the positive departure is modest, not 32% extra biological compensation.

| Alternative | No-dry excess (pp) | Dry excess (pp) | Difference (pp) |
|---|---:|---:|---:|
| Strict, coarse DBH-only shuffle | .651 [.124,1.167] | 1.872 [1.389,2.474] | 1.221 [.535,1.970] |
| Strict, proportional initial biomass within fine stratum | 1.134 [.782,1.497] | 1.735 [1.297,2.323] | .601 [.123,1.124] |
| Near, fine shuffle | .883 [.522,1.213] | 1.455 [.996,2.023] | .572 [.149,1.068] |
| Near, coarse shuffle | .744 [.210,1.291] | 1.819 [1.246,2.422] | 1.075 [.417,1.799] |
| Near, proportional allocation | 1.178 [.855,1.535] | 1.690 [1.221,2.270] | .511 [.051,1.024] |

Near fine block difference .572pp [.152,.886]. Proportional sensitivity is deterministic expectation, not a permutation test. Magnitudes differ with the conditioning set; all point estimates and cell intervals support higher conditional excess in dry intervals. This is a redistribution of the fixed offset, not an increase in actual total or cross-species offset under drought. Cross-species offset point estimate is lower in dry periods; its raw contrast is unresolved. Exchangeability conditional on size, fate and plot does not control all growth-relevant individual attributes or species differences. Dry-year associations can reflect selection and history, not a causal drought effect.

## Diversity pathway
Prior conditional WLS replicated on original weights and covariates; in dry intervals per +1 log unit effective biomass species number:
- Observed X slope +.32067 [.21996,.43219]; expected +.30689 [.20767,.41474]; excess slope +.01378 [.00346,.02446] Mg/ha/yr. At point estimates, ~95.7% of the observed slope is already in the conditional null. Not a variance explained statistic or formal causal partition.
- Near subset observed +.39665 [.25788,.59849], expected +.38822 [.25027,.58666], excess +.00844 [-.00087,.01729]; near spatial block interval [-.00153,.01632]. Residual diversity slope not robust to coverage. 
- Dry x diversity interaction on excess strict +.00381 [-.00957,.01859], near -.00001 [-.01124,.01146]; no evidence for diversity-dependent increase in the deviation under drought. No net-stock buffering claim. Coarse/proportional and block details retained.

## Decision
Strong bounded result: in this adult inventory, positive survivor increments are allocated across species in a way that yields a small excess in interspecific mortality-offset bookkeeping beyond the conditional size/fate/entry null; excess is larger in dry-year intervals and robust across the predefined checks. Most interspecific offset and its diversity association are consistent with the constrained expectation. Prior negative/unresolved net-accumulation and diversity-buffering endpoints unchanged. The major ecological distinction is between reallocation of the existing compensation budget and expansion of that budget. Do not call this functional redundancy, physiological drought tolerance, insurance effect on ecosystem productivity, or evidence of enhanced absolute cross-species compensation. Same observational inventory and coarse precipitation exposure; no causality or global generalization. Next discriminating question, if pursued: species-specific growth and mortality responses across independent census periods, with source-level baseline size and local environment, test whether learned species contrasts predict held-out absolute compensation and net stock change rather than another conditioned reallocation. Do not optimize the null or subset for favorable effects.
