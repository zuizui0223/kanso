# Konza history-associated harvest balance: access and assignment audit

2026-12-06. Follow-up to the existing protocol and two source-access receipts. No outcome values acquired or analysed. The scientific question remains whether differences in production associated with earlier drought histories accumulate during 2018–2021 faster than the 2022 difference offsets them. The source is not replaced by a favourable dataset.

## Exact source, unresolved access

The article's biomass source is Smith & Knapp (2023), DOI https://doi.org/10.6073/pasta/97b5d9a9babaeb989bd08deb52239108 , EDI package `knb-lter-knz.128.6`. The DOI and DataCite identify that source, but neither is evidence of having obtained the measurements.

The current DOI landing and portal scope/identifier URL both returned HTTP 200 with **the same generic 16,621-byte homepage**, not source-specific metadata. Their SHA256 is `732ba6e07f5364645393fb7eeec02da61792bf61eded617a9b48aeac3c9174a3`. This corrects the interpretation of the earlier HTTP-200 receipt without erasing it.

An ordinary request to the documented official PASTA host, `https://pasta.lternet.edu/package/metadata/eml/knb-lter-knz/128/6`, returned 403. The previously attempted `pasta.edirepository.org` was an unverified guessed hostname; its DNS failure should not be used as evidence about PASTA availability. An exact-object public DataONE resolve request returned 503. The author-cited Zenodo record `10.5281/ZENODO.22899112` concerns traits/mycorrhiza and timed out; it is not an acquired substitute for the biomass table.

Full bounded attempts and hashes are retained in `results/konza_history_source_recheck_20261206.json`. No embedded application key was used. Exact data and source-level EML are still unavailable here.

## Historical assignment cannot be inferred from plot counts

| Primary source | Reported layout and assignment |
|---|---|
| Pehim Limbu et al. 2026, https://doi.org/10.1111/1365-2745.70469 | Four blocks with eight 4 × 4 m plots each, 32 plots. History categories 0, 1, 2. All plots receive the 2018–2021 drought and ambient rainfall in 2022. |
| Slette et al. 2023, https://doi.org/10.1111/oik.08899 , CEE design and treatments | Four 6 × 24 m shelters with ten 2 × 2 m plots each. The 2010–2011 drought is applied to two whole shelters; the other two receive ambient rainfall. The 2014–2015 drought is applied to five contiguous plots covering half of each shelter, yielding AA, DA, AD and DD histories. |

These descriptions require a verified original-to-current ID map. A retained subset, later layout change, or reporting discrepancy could explain some differences; none has been established here. This audit does not conclude that the published biological findings are wrong. It does establish that the latest plot count cannot by itself define independent historical-drought replicates.

Before analysis, require plot → shelter → historical half-shelter mapping, the two original drought assignments, retained/excluded plots and the disposition of the AD history. Resolve any original auxiliary treatments and their retained distribution. Confirm per-row biomass units, sampling area and whether repeated rows represent harvest subsamples or component species. Never infer a mass conversion by multiplying the number of subplots stated in the latest article. The original treatment scale remains relevant after any subset or renaming of plots.

## Estimand retained from the earlier protocol

For each documented categorical history h, define Δ(h,t) = mean ANPP(h,t) − mean ANPP(no-prior-history,t), on the same supported cohort. Then:

- L(h) = −Σ(2018–2021) Δ(h,t): signed history-associated production deficit during the common drought.
- G(h) = Δ(h,2022): next-year history difference.
- R(h) = L(h) − G(h): remaining signed difference over 2018–2022.

This compares histories that all experience the latest drought. It is not the absolute effect of that drought against an undroughted counterfactual. The 2017 observation is pre-common-drought but post-history-treatment; use it to describe the starting state, not to silently remove the legacy under study. Histories also differ in timing and recency, so no linear causal effect 'per previous drought' is identified.

Keep each trajectory intact. If original assignments carry through, contrasts involving the first drought have shelter-level replication; a later-history contrast may be within a formerly droughted shelter. These comparisons need distinct assignment-aware uncertainty. Do not bootstrap many harvested plots as if independently assigned histories or permute labels outside the original randomization restrictions. With only a few historical treatment units, describe their individual trajectories and retain the limited precision. Shared history-0 controls must remain shared in repeated calculations.

No significant difference in 2022 does not establish equivalence or repayment of the cumulative difference. Do not choose an equivalence margin from the observed standard error. The raw additive differences remain useful even when any ratio denominator is unstable.

## Current decision

Data and treatment mapping gates remain unresolved. No Konza ecological fit, new p value, or new sealed endpoint is produced. Obtain the exact EDI export and assignment metadata before implementing a definitive inferential model. The originally nominated question remains open.
