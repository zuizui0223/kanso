# Local mortality replacement by survivor growth and adult threshold entry (2026-12-08)
Protocol and execution c76ffafd574c62d1c6b1fa5a552cf747f3aaf5b6, completed run 48031048300/job 147355828763/artifact 16154321222. Exact original five plot table hashes, matched climate inputs and original columns verified. 17,422 matched adult intervals from the same 15-state inventory. No raw tree re-extraction, prior permutation or prediction reruns, independent replication or new sealed 284b endpoints. Strict GPCC primary 8,466 plots/26 cells/12 five-degree blocks (4,524 no qualifying low precipitation year; 3,942 exposed); near 9,926/26/12; strict soil 8,970/27/14. All pass support. Census intervals 4–8 years. Adult DBH>=12.7 cm; R is threshold entry stock, not seedling germination. Climate exposure not death cause. Equal cells and equal plots in each cell/exposure, paired cell and block bootstrap (2,000 draws). 

## 1. Exact plot-level accounting
P=A-R positive increments of recorded adult survivors; G=P-shrink signed survivor increment. M explicit mortality; O=min(P+R,M) and U_M=M-O. All units Mg aboveground dry biomass/ha/year. Growth-first entry marginal R_marg=O-min(P,M); entry-first R_first=min(R,M). Symmetric two-order allocation R_sh=(R_marg+R_first)/2, P_sh=O-R_sh. This is an accounting convention, with order bounds, NOT a causal allocation, actual transfer or biological increase following death. Maximum identity residual 3.55e-15; O equals prior within+cross to 1.78e-15. 
| Strict GPCC | No low-rain year | At least one low-rain year |
|---|---:|---:|
| P |3.60512|3.55184|
| R |.63260|.57855|
| M |1.56908|1.55998|
| O |.98280|.97365|
| N |2.34491|2.33514|
| Local growth Shapley / M |54.63%|53.80% [47.82,60.54]|
| Local entry Shapley / M |8.01%|8.61% [7.32,10.26]|
| Local unoffset / M |37.36%|37.59% [29.88,44.36]|
| Total local offset / M |62.64%|62.41% [55.64,70.12]|
| R marginal / M (growth first) |3.14%|3.09% [2.39,3.86]|
| R first / M (entry first) |12.87%|14.14% [12.00,16.85]|
Exposed strict Shapley absolute growth .83929, entry .13435, unoffset .58633. Of local offset, 86.20% growth, 13.80% entry [12.08,15.85]. Block intervals growth/M 50.76–58.59%, entry/M 6.93–10.86%, marginal entry/M 2.23–4.30%. Growth alone covers 59.32% of mortality mass; including entry raises this to 62.41% (+3.09 pp). Entry is not negligible, but most gross entry occurs where positive growth already covers mortality or no mortality exists; marginal entry / gross R 8.33% [6.33,10.87]. Entry-first and growth-first bounds describe allocation ambiguity rather than confidence bounds. In mortality-positive plots, growth alone fully covers M in 75.28% (equal-cell weighted count ratio); both sources in 79.17%; entry makes the difference in 3.89% [2.66,5.23] (block [2.40,5.29]). This count fraction differs from mass coverage.
Near exposed local O/M 64.54%, growth Shapley 55.51%, entry 9.03%, entry marginal 3.35%, decisive 4.28%; soil 61.91%,52.97%,8.93%,3.41%,3.77%. Main proportions consistent. Dry-minus-no-dry primary O/M -.22 pp [-9.78,10.56], block [-10.83,12.81]; R_sh/M +.60 pp [-1.13,2.39], R_marg/M -.054 pp [-.79,.66], both block unresolved. Near and soil also unresolved. R declines -.05405 [-.10832,-.00167] strict, near -.04790 [-.09458,-.00296] in cell bootstrap, but block intervals include zero, soil unresolved. No established drought-specific compensatory response or equivalence. The earlier broader US cohort result differs in scope and is not independent validation. 

## 2. Spatial aggregation hides unoffset local death mass
O_cell=min(mean A,mean M) separately within each climate cell/exposure; O_all=min(equal-cell mean A,equal-cell mean M). These are pooled bookkeeping caps, not actual transfers between plots/cells. In strict GPCC exposed sample, each of the 26 cells has mean A>=mean M; pooled within-cell cap 100% versus local 62.41%. Thus 37.59% of actual death mass is locally unoffset despite every sampled cell's positive gain budget being sufficient in aggregate. Cell bootstrap resamples only observed cells; degenerate 100% is not proof of population-wide full replacement. Near and soil exposed local gap 35.46%,38.09%, pooled cap also 100%. No-low-rain strict local 62.64%, cell pooled 94.39%, across cells 100%; within-cell pooling gap 31.75%, across-cell gap 5.61%. Strict dry-minus-no-dry within-cell pooling gap +5.83 pp [.025,10.96], block [.30,11.51]; near +3.56 pp unresolved, soil +7.49 pp [3.53,11.32], block [3.48,11.35]. Do not generalize dry-specific change across sensitivity panels. Net N includes shrink, threshold exit and unresolved U separately; gross positive-gain caps are not net carbon balance. 

## 3. Most unoffset losses concentrated in high-mortality plots
Observed M upper decile independently ranked in each cell/exposure; exact fractional ties, not pre-exposure predictor or causal subgroup. Strict exposed:
| Quantity | Top mortality 10% | Other 90% |
|---|---:|---:|
| Positive survivor increment |3.580|3.549|
| Adult entry |.360|.603|
| Mortality |8.073|.836|
| Signed net N |-4.440|3.088|
| Local O/M |40.94%|85.45%|
| Growth Shapley/M |37.00%|71.82%|
| Entry Shapley/M |3.94%|13.63%|
| Entry marginal/M |3.43%|2.72%|
| Fully covered among mortality-positive |22.13%|88.54%|
Top-decile versus rest difference in local offset -44.51 pp [-50.75,-38.29], block [-50.38,-36.68]; entry -.24312 Mg/ha/yr [-.37247,-.13124], block [-.40999,-.12471]; P +.03131 [-.49664,.55245], block [-.48211,.70868]. Near and soil agree: offset gaps -43.74 and -47.46 pp; lower entry -.218 and -.249 cell/block negative, P contrasts unresolved. Mortality-defined selection mechanically favors high M and can depress ratio; no proof mortality suppresses entry or that lack of compensation causes death. Derived point share of unoffset death mass in mortality top decile strict 81.32%, near 80.88%, soil 83.20% (computed from .1*tail unoffset / total unoffset, not a new independent estimate; no CI for this derived share). This is unoffset M, not prior gross negative-net-change share.

## 4. Diversity: pathway changes without resolved total local offset increase
Within-cell/exposure-weighted WLS with initial B0/n0/large share, calendar, duration, rainfall/soil/VPD frequencies and anomalies, log effective species diversity and exposure interaction. Strict exposed coefficient per +1 log effective number: P -.69959 [-1.04184,-.33082], block [-1.16169,-.21238]; R +.00143 unresolved; P_sh -.00382 unresolved; R_sh +.01671 unresolved; R_marg -.00341 unresolved; O +.01289 [-.13119,.14522]; unoffset -.03763 [-.16613,.09239]. Prior species allocation W -.30372, X +.31660, both cell/block intervals exclude zero. Near W -.25921, X +.39412; soil W -.21284, X +.32170; robust. P negative all three panels; total offset and marginal entry effects unresolved all. Soil R_sh +.02845 cell/block positive but strict/near unresolved. Diversity interaction on R_sh -.02729 strict cell/block negative, near/soil do not establish generality; no robust net buffering. Marginal process allocation (growth vs entry) and marginal species allocation (same vs other species) cannot identify their joint species×process table. No claim diversity causes low productivity, confounding remains.

## Decision
Direct answer to the original question for these sampled adult forest plots: ~62–65% of recorded mortality mass can be matched with concurrent within-plot positive gains, primarily survivor growth (symmetric allocation ~53–56% of death mass); adult threshold entry contributes ~9%, and its extra coverage beyond growth alone is ~3%. Strong local heterogeneity: the high-mortality decile has much lower coverage and lower threshold entry than other plots, yet the coarse cell budget is fully sufficient at observed exposed cells. This supports a scale-dependent accounting distinction, not causal drought compensation, interplot transfers, or global resistance. All three prespecified panels completed; previous sealed endpoints unchanged. No new field or independent time-series evidence. Local unoffset does not mean biomass is permanently lost or replacement impossible after census end. The next substantive step is integration into a coherent ecological paper rather than repeatedly tuning unsupported forecasts; a distinct external inventory or longitudinal post-drought recovery cohort would be required for a causal/temporal response claim.
