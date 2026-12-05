# Functional-group compensation during sustained drought — completed ecological decision

2026-12-05. Protocol 043bff18c5062d1225fc313e6f671838732563d6. Source Yu et al. Nature 2025, DOI 10.1038/s41586-024-08478-7, Zenodo 14004857. Original paper already identifies subordinate species and functional composition (Extended Data Fig. 9); PMID 40289883 also addresses dominant grass decline and compensatory dynamics. Do not claim discovery of generic functional insurance. Initial run 47508269457 failed at JSON serialization (numpy int64), before a complete result receipt. Only native integer serialization changed in 98b230761a54cd49fbf444b31dcc4681c69d0074; no model, cohort or outcome changes. Corrected run 47508313117, job 145637568705, artifact 15927762367, full result results/grassland_functional_group_compensation_v1_20261205.json. Exact ten sites, 70 blocks, 653 site-species; every prior species-response value reproduced (max error zero). Native labels AB (annuals/biennials), PF (perennial forbs), PG (perennial grasses), SS (shrubs/subshrubs), NA (unclassified label retained). All-12 primary species-grid result remains unresolved; SBK/SBL desert grasslands absent.

## Within versus between functional groups
Each species annual signed treatment contrast normalized by total annual control species cover. At site and phase, T=min(gross gains, gross losses), W=sum over native groups of min(group gross gains, group gross losses). W/T is ratio of site-average offsets, not a fraction of all losses compensated or a direct measure of physiological functional replacement. In the ten-site cohort:
| | Early | Late | Late−early |
|---|---:|---:|---:|
| Within-category share of offset W/T | .78614 [.60246,.91499] | .66014 [.51836,.84726] | -.12600 [-.26508,.10543] |
| Within-category absolute offset | .09628 | .08263 | -.01365 (point) |
| Between-category absolute offset | .02619 | .04254 | +.01635 (point) |
| Total G/L | .42023 | .29719 | -.12305 [-.29013,.01700] |
Restricting to subordinate species retains within-group shares .77358→.63950. Primary time change of within share is unresolved. CN within share .78772→.79467, US prairie .78483→.60710; both changes have zero-containing intervals, no tested geographic difference. NA classified as its own bookkeeping category, not evidence that unknown species are functionally similar. All offset identities verified per bootstrap draw.

## Which groups contribute?
Late phase, equal-site pooled:
| Native group | Control cover share | Gross gain share | Gross loss share | Net response late−early [95% range] |
|---|---:|---:|---:|---:|
| AB | .08869 | .32033 | .09529 | +.00477 [-.04303,.05635] |
| PF | .19714 | .28295 | .18411 | -.01888 [-.06276,.02335] |
| PG | .64241 | .31659 | .65600 | -.10639 [-.17540,-.04166] |
| SS | .07150 | .07946 | .06411 | -.00076 [-.02447,.02304] |
| NA | .00025 | .00067 | .00049 | +.00003 [-.00030,.00034] |
PG contributes about 87.8% of the point-valued net worsening (.10639/.12122), a descriptive allocation, not a mediated proportion of biomass loss. PG worsening also observed in the six CN sites (-.11845 [-.22711,-.01603]) and four US prairie sites (-.08829 [-.15171,-.02820]); same network, small cohorts. AB gross gain per control opportunity .45209, PF .17965, PG .06169, SS .13909; no formal contrast proving group differences or per-species advantage. AB group net late is near zero (-.000039), despite contributing ~32% of gross gains. Regional distribution differs: CN late PF gain share .73983 (control .25823), PG .04178; US prairie AB .40597 (control .09590), PG .42495. No unqualified continental comparison. Independent-half heldout gain-class signed sum changes for AB +.00737/+.01431 and PF -.00331/-.01289 across ten sites; in CN PF -.00775/-.01627 and PG -.00758/-.02576; US AB +.01841/+.04693 and PG +.03870/+.02386. Descriptive without uncertainty; changes are not causal demographic replacement. AB apparent availability alone does not stably predict total late offset.

## Biomass connection
Country-demeaned independent-half correlations with late ANPP log response: net cover .687/.830, gross losses -.794/-.800, gross gains -.101/+.425, within-category offset -.072/-.046, between-category offset -.132/+.696; no consistent positive association of either offset component. AB net .410/.568 and PF net .412/.696, both leave-one-site-out ranges positive; PG net .165/.045, not a strong consistent association. These are descriptive small-site correlations, not tests of differences in function. No species-specific biomass. More cover gains need not indicate more production. Functional-group composition, canopy architecture, resource availability and exposure are possible explanations.

## Decision
The evidence is consistent with sustained drought disproportionately worsening perennial grass cover, while short-lived plants make substantial gross gains relative to their observed control representation. Most observed cover offset occurs within broad functional categories, but the time trend in within-category share is not established. This is not proof of functional redundancy or biomass replacement. Do not promote a causal gain-group mechanism or group-specific biomass. The study has only sustained drought, no recovery after rewetting. Next discriminating research should use an independent experiment with measured species or group biomass and explicit rewetting, rather than additional subgroup mining of these ten sites. All work in kanso; original 284b unchanged, new sealed endpoints zero.
