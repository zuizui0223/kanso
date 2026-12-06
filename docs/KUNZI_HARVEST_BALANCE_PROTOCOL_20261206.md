# Künzi four observed harvests: frozen additional analysis

Date: 2026-12-06 (Asia/Tokyo). Status at specification: original data bytes unavailable; no new estimates fitted. This is a publication-informed exploratory reanalysis, not a new sealed or confirmatory endpoint. The source was nominated before the latest Swiss neighbour fit; Swiss subgroup exploration remains closed.

## Ecological question and added value

Does a positive contrast in next-summer harvested yield coexist with a deficit across all four observed harvests? A next-period production rate and repayment of earlier production loss are different outcomes. This distinction is established in prior ecological literature; it is not a new concept. Künzi et al. already analysed rooting depth × drought duration for early, late, drought-year and next-year biomass. Repeating those regressions is not the planned contribution. This follow-up makes an additive harvest budget with explicit sampling support. It cannot validate the Swiss neighbour-complementarity mechanism.

## Sources and fixed identity

- Künzi et al. (2025), Journal of Ecology, https://doi.org/10.1111/1365-2745.14468 .
- Künzi et al. (2024), Dryad dataset, https://doi.org/10.5061/dryad.5mkkwh7g4 , published version 2024-12-10, Dryad version ID 333693.
- Public README and methods: https://datadryad.org/dataset/doi:10.5061/dryad.5mkkwh7g4 .
- Novelty boundaries: Ingrisch & Bahn (2018), https://doi.org/10.1016/j.tree.2018.01.013 ; Ovenden et al. (2021), https://doi.org/10.1111/1365-2745.13576 . These already distinguish disturbance/recovery metrics and post-recovery growth from cumulative size loss.
- Original byte counts and SHA256 are fixed in `results/kunzi_root_depth_source_20261206.json`. All four original files must match before data parsing. A readable metadata page is not a successful raw-data acquisition. A user-supplied official export is acceptable only after the same checks. No reconstruction from figures.

| File | Bytes | SHA256 |
|---|---:|---|
| Abundance_data.csv | 96732 | 77d07969f48651768326b5f16ec0c2232974b7b5cc192dfd09b0859af4c363f5 |
| Biomass_data.csv | 58661 | cc2efe49133e2fcf343238943eef4a38edaa126cac96f497eb0d22c0be8bba9c |
| Species_traits_data.csv | 2900 | 7c207b729f2476694a3f961bbf56cd151ed42df6af9e6928d3c53d196eccaf39 |
| README.md | 8813 | ab1db5004f1f110323f63999a7e379424ccce3723a56feb45e2fc3079218ee7b |

## Design established from the published methods, before raw-data estimates

Irrigation was assigned to 15 plots, three per treatment. Each plot contains one 0.45 × 1.20 m subplot from each of four fixed habitat-based species sets (FES, BRO, ARR, CYN). Species and subplots are not independent replicates of the irrigation treatment. The original 32-species analysis cohort is identified by nonmissing SLA in the trait table. The 32-species sum is a retained-cohort yield, not automatically the complete community yield.

Biomass is measured in t0 (control), t2 (134 days), t3 (177 days), and t4 (220 days). **The 79-day t1 treatment has no biomass measurements.** Do not create its outcomes or include it in a biomass duration model. Treat the three available drought arms categorically; do not search for a duration threshold.

Harvests h1, h2 and h3 occurred in June, July–August and September 2021; h4 occurred in June 2022. The droughts ended on 2021-09-10 (t2), 2021-10-08 (t3), and 2021-10-26 (t4). The h3-to-h4 accumulation interval therefore includes some drought time for the longer treatments. **h4 is next-summer harvested yield, not an integral of production exclusively after rewetting.** Duration is coupled to starting date, ending date, weather and time available for recovery. The four-harvest sum is not total ecosystem NPP, carbon balance, or complete two-year production.

Maximal rooting depth is compiled from literature, not measured experimental water uptake. Neighbour identities are not independently manipulated. No root-causal or neighbour-complementarity conclusion is admissible from this comparison.

## Input and cohort gates

Before calculating effects, validate exact files, required named columns, dates, numeric types and the documented treatment-duration mapping. Retain the source-author 32 species, not a set selected by response sign. Require positive finite MRD for this cohort and document the cohort list/hash, even though no root regression is planned. Require three distinct irrigation plots per biomass treatment, four habitat subplots per plot, unique plot × species rows, identical species membership within each habitat across plots, and complete finite nonnegative h1–h4 biomass. Validate that a subplot maps to one plot and habitat. Record the exact harvest dates rather than deriving phases from h1–h4 numbers alone.

Missing values, duplicate keys, unknown treatment assignments, contradictory dates, or an incomplete cohort stop the analysis and produce an explicit unresolved receipt. No missing-as-zero, pseudocount, beneficial-species selection, or silent complete-case change. Any necessary parsing correction must be documented before an outcome fit; any change in the target cohort requires a separate amendment rather than an overwritten protocol.

## Estimands

First sum the retained species within each habitat subplot and divide by its area (0.54 m²). The overall outcome is the equal-weighted average of the four habitat yields within each irrigation plot. Preserve the repeated harvest vector within the plot. For each available drought arm, compare its plot mean with the control plot mean; the arms are unpaired.

Let C_h and D_h be control and drought means on this common support, in g dry matter/m². Report:

- L = Σ(h=1..3)(C_h − D_h): the signed 2021 observed-harvest deficit.
- P = D_4 − C_4: the signed next-summer harvest surplus; negative means a further deficit.
- R = L − P = Σ(h=1..4)(C_h − D_h): the remaining signed four-harvest deficit.

Do not truncate negative differences before summing. Report each arm in original units and display L, P and R together. Positive P and positive R describe simultaneous later overproduction and remaining earlier loss; their absence is retained, not redefined as success. A nonsignificant P does not establish equivalent or complete recovery.

Secondary offset P/L is reported only if the point denominator L is positive and at least 95% of resampling draws have a positive denominator. Otherwise the ratio is unresolved and the additive estimates remain the result. Negative ratios or ratios above one are not clipped. This ratio describes observed harvests, not post-rewetting physiological compensation.

Keep per-harvest, per-habitat and all 32 species additive tables for transparency. No species-level significance screening, novel functional subgroup, or root-trait regression is part of this version. Habitat contrasts and per-species signs are descriptive components, not extra independent replications.

## Uncertainty and verification

Use 5,000 bootstrap draws, seed 202612064. Resample whole irrigation plots within each arm. Keep all species, habitats and harvests together, and reuse the same sampled control plots across all three drought contrasts. Do not pair treatment plots by arbitrary identifiers. Preserve raw plot summaries alongside any percentile 95% conditional ranges. With three plots per arm at one location, these ranges are small-sample resampling descriptions, not strong geographic/population generalization. The original spatially constrained randomization is not fully reconstructed; do not give an unrestricted permutation p value.

The fraction of bootstrap draws with P > 0 and R > 0 may be saved as a conditional sign-stability description only. It is not a posterior probability, a p value, or a criterion for confirmed mechanism. Do not label significance from this joint fraction.

Verify the mass identity R = L − P for every arm and draw, units and area conversion, stable order under row shuffling, and preservation of clustered observations. Small artificial fixtures may test the computation but must be clearly separated from measured ecological results. The executable must stop before estimation if verified source bytes are absent.

## Completion rule

Archive all resulting positive, negative and unresolved contrasts. Retain the prior access-failure receipt. If data remain blocked, report a ready specification/implementation with zero empirical analyses executed, not an ecological result. No expansion of Swiss subgroup analyses or replacement source selected by favourable outcomes.
