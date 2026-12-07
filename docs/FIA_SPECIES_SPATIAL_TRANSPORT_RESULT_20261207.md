# Spatial transfer of species-specific adult biomass response — descriptive result
2026-12-07. Frozen protocol and execution 4c148e4774c507ea746fc53e19d96d25df08bae2, successful run 47757336274/job 146423589479/artifact 16032726305. Exact 15-state input tables reused and SHA256 verified (7,976 plot intervals,63,380 baseline species-size cohorts); no raw-source download or re-extraction. Distinct geographical endpoint following the failed temporal common-support gate. Original temporal result remains unresolved; not independent external replication. No new sealed endpoints.

## Support and design
Strict:18 climate cells,10 whole five-degree blocks,3,351 plots (1,461 no dry,1,890 dry). Near:18 cells,10 blocks,3,974 plots (1,707 no dry,2,267 dry). Both miss fixed >=20-cell requirement. Each plot predicted once by models fitted without its entire block; all model fits converged; supported species per training fold 48–55 strict,53–61 near. Dry test known-species biomass fraction .566–.995. Models share entry prediction. B ignores species identity, S adds species main effects, I adds species-by-dry-year interactions. Pooled early and late periods with year and period terms; dry exposure known over each interval. Not out-of-time forecast. Conditional paired cell/block bootstrap on fixed out-of-fold predictions, not full model-refit uncertainty. Report as descriptive despite some intervals excluding zero. No gate relaxation.

## Dry-group prediction
MAE, Mg aboveground dry biomass/ha/yr:
| Outcome | B | S | I |
|---|---:|---:|---:|
| Strict net change N |2.68087|2.47388|2.47187|
| Strict locally offset mortality O |.95662|.93370|.92608|
| Strict signed survivor increment G |1.62649|1.42797|1.42824|
| Strict mortality M |1.37508|1.33195|1.32434|
| Near N |2.67257|2.47688|2.48371|
| Near O |.96536|.93124|.92368|
| Near G |1.64825|1.46643|1.46435|
| Near M |1.36195|1.30705|1.29996|

S versus B strict N improvement 7.72% (cell interval 4.53–11.54%, block 4.46–12.06%); G improvement 12.21% (8.00–17.51%, block 8.36–17.88%). Near N 7.32% and G 11.03%, corresponding cell and block intervals exclude zero. O strict +2.40% [-3.16,7.24], near +3.53% [-1.17,8.12]; unresolved. 
Primary I vs S strict N +0.081% [-.911,1.010], O +.816% [-.183,1.851]; block intervals include zero. Near N -.276% [-1.905,.992], O +.811% [-.042,1.708]. Both fail the dual-outcome rule and geographic support. Species main effects are associated with lower predictive error on survivor growth and net change in this limited spatial sample; adding species-specific dry responses provides no demonstrated additional benefit for net or absolute compensation. No claim that species identity is irrelevant or that interaction effects are absent; no equivalence test.
Observed dry-minus-no-dry strict N -.520 [-1.071,.064], O -.027 [-.180,.133], descriptive exposure associations only. Predictions of O use min of predicted component means, not conditional expectation of the nonlinear offset. Both original raw and null allocation findings remain; no expansion-of-compensation or biodiversity-insurance inference. Primary temporal and spatial transport endpoints closed unresolved, not new empirical confirmation. Do not relax support or choose favorable model/region to rescue. Next scientific direction: strengthen climatic water-stress exposure and seek external independent long-term forest demographic data with repeated plots, rather than repeating these endpoints.
