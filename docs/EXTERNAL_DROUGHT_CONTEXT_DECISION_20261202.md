# Independent drought context audit — decision

2026-12-02. Source capture [run 46842314936](https://github.com/zuizui0223/284b/actions/runs/46842314936), artifact 15584398136, execution commit 687e502e2f66d0b2ed94b21af149eb2722a96539. Source ZIP SHA-256 54630f0f5269d6c07edd3cbe6892de537f8d2a7beb0ead52e7a719cdd672ad43. All four captured files independently checked against acquisition SHA-256 and published MD5 (Zenodo 4970041 and 10048945). Original metadata inspected; Bennett primary-study supplementary context PDF download was blocked. The original invited 284b manuscript, sealed outcomes and closed FIA exploratory branch are unchanged.

## Bennett global drought synthesis

Bennett et al. 2015, doi:10.1038/nplants.2015.139; dataset doi:10.5061/dryad.2v8p8. Original publication reports 40 drought events; CSV 347 rows, 43 instance labels (includes subdivisions). Only six labels (6, 7, 8, 9, 33, 35) contain both growth and annual mortality rate. Inclusion code 1, positive controls, valid nonnegative drought values/ratios, finite matching valid diameter bounds; no pseudocounts, cumulative mortality substitution, or uncertain open upper bounds. No duplicate eligible event/size/endpoint keys. Exact-key intersection independently checked. 17 paired bins overall, 16 among three candidate labels with >=3 paired bins. The supplementary context (same original population, comparable time periods) could not be certified, so zero certified events, even though the table-key diagnostic can be computed. Fixed minimum 10 independent contexts cannot be met.

| Table event label | Matched bins | Spearman relative suppression vs mortality-rate ratio | Spearman absolute growth reduction vs mortality-rate increase |
|---|---:|---:|---:|
| 6 | 10 | 0.20060882941442132 | -0.006060606060606061 |
| 33 | 3 | 0.5 | -0.5 |
| 35 | 3 | 0.8660254037844387 | 0.5 |

All three relative correlations positive, but two absolute correlations negative (one effectively zero). Ratios and differences answer different ecological questions and can rank size classes differently. No inferential p-value, bootstrap or generalization; three table labels are not certified independent matched contexts. Do not reinterpret support failure as evidence against growth–mortality coupling.

## Black Forest temporal source feasibility

Spiecker & Kahle 2023, doi:10.1111/gcb.16897; data doi:10.5061/dryad.ns1rn8q07. All six figure-table members parsed. Observed growth (Norway spruce radial growth index), regional observed desiccated-tree loss (% annual allowable cut, not tree mortality probability) and 5-year running climate water balance can be joined in 66 years from 1953–2020, excluding 2000–2001; stricter Figure 3 exclusion yields 64 common years. No use of modeled mortality/growth as observations. This is not a matched species/individual cohort or raw annual drought exposure. Prior publication already identifies drought legacies. No new temporal model fitted.

## Decision

Insufficient joint support; no new confirmatory empirical endpoint. Stop fixed global event analysis at the declared support rule. A later independently motivated experimental study should use common measured individuals under controlled water/heat manipulation and measure survival and realized growth together. Do not mine alternative definitions to make the present results positive.

Local complete analysis bundle: 284b_external_drought_audit_20261202.zip; SHA-256 cee54d9777a413f7b89f921e9c93c9f24903d6f830209b22508579daf185c14b. Executed audit script SHA-256 597a2092b2c70adf0c5b26183d92a09690e584d6cbf424eade462d818ac9c768; full audit_result.json SHA-256 eb5c6c2342d1b671b799adfacbef84a497a55b61aadeaf2cbcf7da0d9dc44277; event_context_support.csv SHA-256 590e070f625a0868f09682949d05a81f208d323b58bac122f6947f26ba89a41a. The local ZIP contains exact executed script, full outputs and manifest; this commit is the compact decision record rather than a claim that local artifacts were committed.
