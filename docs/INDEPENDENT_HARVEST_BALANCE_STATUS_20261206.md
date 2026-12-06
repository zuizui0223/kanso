# Independent harvest-balance follow-up: implementation complete, source blocked

2026-12-06 (Asia/Tokyo). **New empirical analyses executed: zero.** This record completes the current preparation and source/design audit; it does not announce a new ecological finding.

## Scientific decision

Keep the already-completed Swiss findings at their current exploratory strength. Do not add further favourable species/partner subsets from the same small experiment. The next targeted result is an independently measured harvest budget: whether later positive production differences have offset earlier negative differences on a consistent experimental cohort.

This is not a new general concept. Ingrisch & Bahn (2018), https://doi.org/10.1016/j.tree.2018.01.013 , address the distinction between resistance and recovery in resilience assessment. Ovenden et al. (2021), https://doi.org/10.1111/1365-2745.13576 , explicitly distinguish post-recovery growth and cumulative size deficits. The possible additional contribution is a precise, independently observed comparison and the conditions under which its components diverge, not rediscovery of recovery-versus-loss accounting.

## Künzi implementation

Source: Künzi et al. 2025, https://doi.org/10.1111/1365-2745.14468 ; data https://doi.org/10.5061/dryad.5mkkwh7g4 . The source already analysed root depth, drought duration and the separate biomass periods. Our additional specification is [the frozen four-harvest budget](KUNZI_HARVEST_BALANCE_PROTOCOL_20261206.md).

The distinction is:

| Quantity | Meaning |
|---|---|
| L | Control-minus-drought difference summed over three 2021 harvests |
| P | Drought-minus-control difference in the next-summer harvest |
| R = L − P | Deficit remaining in the four observed harvests |

All three quantities remain signed. P is not exclusively post-rewetting production because the final regrowth interval overlaps the end of the longer droughts. The 79-day treatment has no biomass data. Use the 32-species author cohort, the three actual irrigation plots per measured treatment, and common contemporaneous controls. Four habitat subplots and species are dependent within a plot. These conditions are now explicit in both the specification and code.

Implemented in `scripts/analyze_kunzi_harvest_balance.py`:

1. Require exact sizes and SHA256 of all four source files before parsing.
2. Validate treatment, plot/subplot, source-author species membership, measurement and date definitions; stop on unresolved schema/design rather than impute values or alter the cohort.
3. Calculate signed additive balances, descriptive components and whole-plot bootstrap ranges with one shared control draw across contrasts.
4. Stop without touching any prior files when an output directory is nonempty; a blocked run cannot overwrite a completed receipt or leave stale outputs appearing current.

### Verification actually run

Six focused tests passed: signed mass identity; area conversion and habitat weights; row-order invariance; whole-plot/shared-control sampling; denominator validity; and input/output provenance gates. The missing-source command returned exit 2 with `analysis_performed: false` and `empirical_analyses_executed: 0`. The tests use artificial computation fixtures, not measured ecological values. Source CSV parsing and the complete real-data analysis are **not yet validated end to end**. See `results/kunzi_harvest_balance_validation_20261206.json` for the executed receipt and code hashes.

Execution after extracting the verified original files, with Python, numpy and pandas available:

```bash
python scripts/analyze_kunzi_harvest_balance.py \
  --source-dir /path/to/original/files \
  --output-dir /path/to/fresh/empty/output
```

The supported parser is UTF-8 with comma, semicolon or tab delimiters selected by unambiguous named headers, decimal-point numeric values and ISO dates. A documented source-format correction may be needed once original bytes can be inspected; this would not authorize changing the endpoint or cohort after seeing estimates.

### Required input

The official archive is named `doi_10_5061_dryad_5mkkwh7g4__v20241210.zip`. It contains `Abundance_data.csv`, `Biomass_data.csv`, `Species_traits_data.csv`, and `README.md`. The expected original bytes are fixed in `results/kunzi_root_depth_source_20261206.json` and in the protocol. An official export supplied by the user can unlock the analysis after the same exact verification.

The current bounded recheck found public metadata and README accessible, public file and full-archive download routes returning 403, and the advertised preview check returning 422. No raw measurement file or verified public mirror was acquired. This is documented in `results/kunzi_root_depth_source_recheck_20261206.json`.

## Konza remains a distinct unresolved test

[The access and historical-assignment audit](KONZA_HISTORY_RECOVERY_DESIGN_AUDIT_20261206.md) records two new constraints. First, the apparently successful HTTP-200 portal routes return an identical generic homepage, not dataset metadata. Second, source descriptions of the latest plots must be reconciled with historical whole-shelter and half-shelter drought assignments before defining independent treatment replication. A later retained subset could explain layout differences, but no verified map is available here.

The question remains the cumulative difference among prior drought histories under the common 2018–2021 drought and 2022 ambient year. It is not absolute drought loss against a never-droughted counterfactual. Data acquisition, units and the treatment map remain unresolved; no biological estimate was produced.

## Other sources considered, not analysed

The independently located Jena–Ecotron PANGAEA package https://doi.org/10.1594/PANGAEA.877687 is publicly downloadable and contains roots and water-use measurements, but it does not supply the needed drought-control recovery budget. It was not used to replace the fixed recovery question. No additional subgroup exploration or source selected for a favourable outcome was performed.

All previously archived ecological results and their non-replications retain their interpretation. No new sealed endpoint or independent mechanism confirmation is added.
