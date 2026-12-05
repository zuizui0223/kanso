# Stage stock versus realized passage: 15-state exploratory decision

2026-11-29. All five jobs in [run 46273198118](https://github.com/zuizui0223/284b/actions/runs/46273198118) completed successfully. Execution commit 3a2f26af10e872f1991223c179eaeba2243e14b7. All 61 distinct input archive SHA-256 values verified by regional jobs. Terminal log JSON is archived in results/stage_stock_passage_climate_v1.json, including GitHub-reported output artifact digests. Output ZIPs not independently downloaded/verified in this audit. Prior nine-state and six-state population forecast decisions and original M1/M2 manuscript remain unchanged.

Reference plots 12,510; separate evaluation plots 6,469; baseline saplings 57,824, explicitly resolved 57,285 (46,834 measured live, 10,441 dead/removed, 10 known alive shrunk below tally threshold), 539 unresolved. These are the pre-species/bin-filter denominators, not all modeled individuals. Regional species and plot counts are in the receipt. The actual primary early-to-late estimates use 34,027 baseline stems across four estimable regions; central hardwoods has only one qualified species (141 stems) and no region-level slope authorized. Late-to-adult estimable in three regions with 8,248 baseline stems; southern uplands has one qualified species and central hardwoods none.

| Region | Early→late eligible stems | Early→late pp per doubling (conditional 95% CI) | Late→adult eligible stems | Late→adult pp per doubling (conditional 95% CI) |
|---|---:|---:|---:|---:|
| northeast | 13153 | 0.400 [-1.692, 2.022] | 2998 | -0.924 [-4.726, 1.923] |
| appalachia | 3100 | -0.423 [-2.887, 2.155] | 570 | 1.057 [-2.601, 6.060] |
| great_lakes | 16094 | -1.672 [-4.285, 1.503] | 4680 | -2.481 [-7.047, 2.325] |
| central_hardwoods | 141 | unresolved | 0 | unresolved |
| southern_uplands | 1680 | 3.430 [-2.572, 8.646] | 159 | unresolved |

None of the four early-to-late primary intervals or three late-to-adult primary intervals excludes zero. The predeclared negative passage slope hypothesis fails. In the Great Lakes, worst-case unknown binary fates with all eligible design/weights fixed give negative coefficient bounds (early -2.689 to -0.302 pp, late -3.265 to -1.680 pp); in southern uplands the early bounds are positive (+3.251 to +3.925 pp). These are finite-cohort identification bounds conditional on fixed design and observed fates, NOT sampling confidence intervals. They cannot establish regional ecological reversal when primary spatial-bootstrap intervals include zero. North-east late passage after additional climate adjustment and Appalachian early measured-live growth show isolated negative secondary intervals, not replicated primary effects. No promotion by selecting secondary outcomes.

Interpretation: stock ratios are not sufficient to demonstrate either slow passage or favorable regeneration. The data support high traceability but not a coherent climatic residence-time bottleneck. Reference ratio measurement error, species-specific eligibility, stand composition, local competition, field sampling and spatial dependence remain limitations. Climate normals are not temporal exposure; operational diameter classes are not reproductive age. No causal climate effect or mechanistic residence time estimate. The five regions share the FIA network. New confirmatory empirical ledger increment 0.

Decision: close this exploratory stock–passage hypothesis at the frozen thresholds. Do not enlarge bins, weaken species/plot gates, change target endpoints, or use alternative states merely to recover a result. Next research choice should be motivated by an independent ecological prediction, not another search of the same outcomes. The original invited Method paper's scope and HOLD status are untouched.

Protocol: docs/STAGE_STOCK_PASSAGE_CLIMATE_PROTOCOL_20261129.md. Code: scripts/stage_stock_passage_climate.py.
