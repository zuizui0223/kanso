# Biomass loss and species composition under sustained drought — completed decision
2026-12-05. Source Yu et al. Nature 2025, DOI 10.1038/s41586-024-08478-7, Zenodo 14004857. Fixed protocol 97472a8550c845dda94284db5e79984ffa16e24b. Initial run 47505860898 completed biomass estimates and stopped at an unfamiliar native label before group outcomes. Source-label clarification efcd52fd37cc338364bbc1d61bb1e64a00cf8102; source code confirms Ordinate is the dominant group and Subordinate is the complementary group. Published definition uses ambient cover and frequency over all four years, not pretreatment categories. Corrected run 47506036532, job 145630414288, artifact 15926727286, commit 2d8f30b330d120c5350e88de1ea2a3e9cc0a88fc. The entire biomass panel exactly reproduced the first-pass receipt. Complete results in results/grassland_biomass_composition_v1_20261205.json; first pass separately retained. No new sealed endpoints.

## Absolute and proportional biomass loss
92 complete paired blocks, all 12 sites. Equal-site mean annual ANPP (source g/m2):
| | Early years 1–2 | Late years 3–4 | Late minus early [hierarchical 95% range] |
|---|---:|---:|---:|
| Control | 175.689 | 171.044 | -4.645 [-38.535,25.329] |
| Drought | 128.757 | 97.796 | -30.961 [-57.863,-10.951] |
| Absolute deficit C−D | 46.932 | 73.248 | +26.316 [2.488,49.874] |
| Arithmetic mean fractional loss | .32030 | .49658 | +.17628 [.09496,.25418] |

Absolute deficit worsens at 8/12 sites, proportional loss at 12/12. Note arithmetic average annual relative loss differs from the previously reported back-transformed mean log ratio. Early control ANPP is a productivity proxy measured during treatment, not pre-treatment biomass.

Cross-half, continent-demeaned Pearson r (site is the unit, n=12): early log control ANPP vs late absolute loss +.6293/+.6488; vs late log drought/control ANPP +.5335/+.4825; vs late-minus-early log ratio +.2549/+.6955. Leave-one-site-out ranges for the first two relationships remain positive in both directions. Higher-productivity sites tend to lose more biomass in absolute units, while having a less negative proportional late response. Absolute-loss scaling is not evidence of a separate physiological mechanism. Cross-half results are descriptive and share sites; do not infer causality or geographic replication.

## Composition and biomass
87 complete common paired blocks, all 12 sites. 754 complete matched arm-year records before requiring complete trajectories. ANPP and cover shifts reproduce the earlier 87-block panel. Group-summed cover is NOT identical to source community cover (603/754 equal within 1e-8; max absolute discrepancy 15.583); group-summed richness agrees in 744/754 records (max discrepancy .5833). No forcing additivity with separate community variables. Group responses are signed differences normalized by annual control summed group cover or richness, not log ratios or species biomass.

| Endpoint | Late−early [hierarchical 95% range] | Negative sites |
|---|---|---:|
| ANPP log response | -.40348 [-.62406,-.20050] | 12 |
| Community cover log response | -.30338 [-.52093,-.12826] | 11 |
| Community richness log response | +.00153 [-.09402,.09510] | 7 |
| Dominant cover normalized response | -.11557 [-.20092,-.03297] | 10 |
| Subordinate cover normalized response | -.04539 [-.12287,.02950] | 8 |
| Dominant richness normalized response | -.00547 [-.01408,.00097] | 8 |
| Subordinate richness normalized response | +.01247 [-.07304,.09748] | 7 |

Mean richness response shifts in opposite directions by continent (CN -.09054, US +.09359; both intervals include zero), while biomass declines in both. This does not establish equal species composition or a causal contrast.

Independent block-half within-country Pearson r between each worsening measure and ANPP worsening (all predefined): total richness -.7644/-.0542; dominant cover +.6192/+.4997; subordinate cover -.2770/+.1134; dominant richness +.8381/+.3395; subordinate richness -.6466/+.1199. Dominant cover association is positive in both split directions and every leave-one-site-out calculation (ranges .358–.836 and .131–.782); dominant richness is sensitive to site omission in one direction. No consistent positive association of subordinate cover or richness across the two splits. Do not promote to a formal comparative test of dominance versus subordinate contribution; no correlation uncertainty test or causal effect. Group cover measures cannot yield group-specific biomass. Source paper reports importance of subordinate species using other estimands; current within-continent early-to-late descriptive contrasts address different questions, not a refutation. Continuous drought throughout; no recovery phase. 
## Ecological interpretation
Production loss can increase despite stable relative richness, and higher-productivity sites can have larger absolute losses despite higher proportional resistance. Dominant cover deterioration is the most stable candidate association among the predefined composition-change measures in this small study. A mechanistic test requires new sites, measured group biomass or functional traits, and independent baseline productivity and dominance measurements, plus actual exposure trajectories. Do not infer compensation by subordinates from a null correlation. All new work in kanso, original 284b unchanged.
