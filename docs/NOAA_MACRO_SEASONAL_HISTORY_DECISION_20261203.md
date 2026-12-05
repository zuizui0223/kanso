# Same-event audit and antecedent seasonal partition — completed exploratory decision

2026-12-03. Protocol fixed at aaf11b83c4e3262ba2026457f71802d6776ced93 after the previous macro results and before fitting this follow-up. Both pinned source and previous result ZIPs verified, including inner hashes. No new source, threshold, or species selection. Previous decisions and invited M1/M2 manuscript untouched.

## 1. Identical events

In the 686 chronologies common to the two previous north panels there were 2,841 summer and 2,702 annual events; 962 chronology/year intersections across 564 chronologies (4,581 union, 21.0% overlap). History-label counts summer/annual 00=457, 01=240, 10=127, 11=138. Requiring both history labels to vary under both definitions leaves 335 events in 118 chronologies, 39 5-degree blocks and 46 climate cells; joint counts 162,49,40,84; 49 chronologies have discordant labels. Identical response values and geographic keys verified. Equal chronology weights, identical covariates for the two separate regressions; jointly resampled spatial blocks. Estimates in 100 × RWI units, NOT relative percentage growth.

| History | During | Post (mean of 2 years) | Post minus during |
|---|---|---|---|
| Summer | -2.897 [-8.786,3.689] | -2.742 [-7.993,5.344] | +0.155 [-6.286,8.480] |
| Annual | -5.777 [-11.265,1.324] | +1.875 [-4.919,7.395] | +7.651 [-1.029,14.207] |
| Summer minus annual, paired draws | +2.880 [-4.444,10.265] | -4.616 [-11.987,5.885] | -7.496 [-15.659,2.100] |

Joint model phase contrast -13.024 [-30.406,5.018]. Previous response-phase differences are not established in this same-event panel; loss of support and a changed weighting estimand prevent concluding that event selection caused the earlier differences.

## 2. Disjoint seasonal histories on fixed summer focal events

Exactly the original 4,489 events, 1,128 chronologies, 151 5-degree blocks, 251 GPCC cells and 27 countries retained. Previous September–April precipitation plus May–August precipitation equals annual totals (all grid-years checked); reconstructed summer history/standardized current/post precipitation agrees with prior tables. Joint history cells summer/other 00=2168, 01=744, 10=1172, 11=405; other-season history varies within 792 chronologies. Both histories refer to at least one lower-decile precipitation year at t−3 or t−2. Both seasons' t−1/current/post1/post2 precipitation controlled; equal chronology total weight, each summer history group weight .5.

| Antecedent season | During | Post | Pre (3-year mean) | Post minus during |
|---|---|---|---|---|
| May–August | +1.122 [-2.145,3.748] | -4.952 [-7.610,-1.516] | -4.124 [-7.089,-1.057] | -6.073 [-9.490,-0.818] |
| September–April | -2.352 [-6.682,1.584] | -0.514 [-3.345,2.799] | -5.037 [-7.961,-1.971] | +1.837 [-1.596,6.715] |
| Summer minus other | +3.474 [-2.512,8.958] | -4.437 [-8.438,-0.321] | +0.913 (point) | -7.911 [-14.171,-0.754] |

All bootstrap intervals are conditional descriptive 95% intervals, 1000 draws. Positive or negative difference is an adjusted observational contrast, not causal response or change in growth rate. The compound criterion was not met because the other-season during-effect interval includes zero.

| Prespecified sensitivity | Summer-minus-other phase contrast [interval] |
|---|---|
| Year fixed effects | -5.180 [-8.878,-1.301] |
| Continuous standardized antecedent deficits (different units) | -7.079 [-9.824,-2.200] |
| Equal climate-cell weights | -3.530 [-8.936,1.675] |
| 10-degree spatial blocks | -7.911 [-13.976,0.874] |
| North America (814 chronologies) | -9.352 [-16.493,0.235] |
| Europe (206) | -5.261 [-12.017,5.028] |
| Asia (108) | -6.013 [-19.943,8.207] |

All three regional point contrasts agree in sign, but all intervals include zero. Primary summer-history post association is most pronounced in North America (-7.092 [-9.581,-3.311]); Europe -1.082 [-3.921,3.030], Asia +3.545 [-2.741,9.098]. Latitude-band phase contrasts 30–45: -9.148 [-17.189,-0.014]; 45–60: -8.970 [-20.355,2.178]; 60+: +5.021 [-4.639,13.968]; not an established latitude interaction. Other-season precipitation fraction groups <.5: -7.129 [-17.760,3.858]; >=.5: -8.163 [-15.314,0.545]. No sign-selected subgroups. The ten densest of 251 climate cells hold 335 chronologies (29.7%). North American weight is 72.2% under equal chronology vs 57.4% under equal cell; the latter changes the estimand, not proof of bias or a representative forest population.

## Decision

The observed summer-history post deficit and contrast with the other antecedent season survive a fixed focal-event analysis and calendar-year adjustment. Geographic weighting, spatial uncertainty, and the uncertain other-season during effect prevent a universal seasonal phase mechanism. Same-event audit does not reproduce the earlier timing contrast decisively. No new confirmatory endpoint, no change to invited M1/M2 or earlier biological results. Seasonal drought timing already has substantive prior art (Huang et al. 2018 doi:10.1111/gcb.14294; doi:10.1029/2021EF002530; doi:10.1111/1365-2745.12878). No inference of dormant-season physiology, recharge, soil moisture or causal memory from calendar precipitation bins.

## Reproducibility

Local archive 284b_noaa_seasonal_history_results_20261203.zip, 646433 bytes, SHA256 4d6cfc43a861211d448c28dd1d29a367527b954a3e6fcfa3149c88bc3ae7a827. Eight manifest payloads and CRC verified. Exact executed script SHA256 c690cf53780c598cde568ee4f597d7e14459598727ed21a9a18b078902232e02; full summary 04bcabacc049d72fec4a1e4008bad8fc947e905566768f13544dac01ca50e1f2; independent audit bc40de70d38e97eabf2f25f89adf24cb6a11193f3ab01fe645ea39b2f9206775. Independently reproduced 96 history coefficients by pairwise weighted differences; maximum discrepancy 6.384e-16. Exact local code and results in verified ZIP; repository stores this decision record and protocol, not a committed copy of the executed local script. Both prior input ZIPs required to rerun; original source records remain unchanged.
