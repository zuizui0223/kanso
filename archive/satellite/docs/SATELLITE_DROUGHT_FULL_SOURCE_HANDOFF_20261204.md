# Full satellite source acquisition and locked analysis launch
2026-12-04. Source capture run 47251980107 completed successfully (all five jobs), head c9826f48a42141fd0cb9bb7481fa0b79aa35a589. The four fixed AVHRR-only decade artifacts and MOD44B forest artifact are pinned below. The former unsuccessful run is retained in provenance, not used for outcome estimates.

| Source | Artifact ID |
|---|---:|
| NDVI 1982–1990 | 15802471947 |
| NDVI 1991–2000 | 15802502365 |
| NDVI 2001–2010 | 15802197539 |
| NDVI 2011–2015 | 15802991441 |
| Forest cover | 15802881666 |
| Original NOAA+GPCC source (run 47002297147) | 15670227975 |

The new executable reconstructs the previously described analysis from the frozen protocol and prior preflight receipt (the original local executable ZIP was not available in the current workspace). Before fitting any NDVI outcomes it must reproduce 504 climate-eligible cells/1493 events, 39 forest-rich cells/113 events, and MOD44B grid support counts 1316/126/105. The threshold uses the reference 10th percentile with <=, reference standardization population SD, fixed 1982–2015 quiet years and exact grid match. These are documented implementation choices; agreement of counts is necessary but not proof of row-for-row equivalence with the prior local executable. Any mismatch stops fitting; resolve from source and prior executable rather than tuning against biological outcomes.

Assembly verifies pinned source hashes, NPZ hashes, 8 composites/year, exact 34-year coverage, permanent pixel eligibility, nested QC masks, and >=29/36 pixels. Unqualified QC3 is excluded. Regression uses the predeclared WLS covariates and shared spatial-block multipliers, preserves phase and local-reference contrasts, and reports missing support/rank without weakening gates. The regional forest upper bounds are fixed before NDVI opening: WE 7 and EA 11 cells, below the 15-cell minimum. The all-vegetation secondary outcome can be interpreted separately but cannot substitute for forest-rich primary. No causal drought, physiological memory, biomass, or demographic claims from optical NDVI.

Analysis run 47276598460 was launched from ed3738208d4fccbcbdcbb7af47471557d06b09d9. Source acquisition success is not outcome success. At launch no new biological endpoint is established; original M1/M2 manuscript and sealed ledger are unchanged.
