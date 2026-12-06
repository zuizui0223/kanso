# Forage production during and after drought: a reanalysis of Swiss grassland experiments

**Working synthesis, 6 December 2026.** This draft assembles completed, outcome-aware exploratory analyses in `kanso`. It adds a figure, explicit estimand definitions and an assessment of contribution. It does not add a fit, bootstrap, hypothesis test, independent replication or confirmatory endpoint. The present evidence supports a quantitative pilot, rather than a general mechanism paper. All numerical ranges below are the archived conditional 95% bootstrap ranges described in Methods.

## Abstract

High forage yield under drought, reduced proportional yield loss and compensation after drought describe different production outcomes. We assembled archived reanalyses of two Swiss grassland experimental contexts to quantify these outcomes within their observed harvest windows. In a mixture experiment at two sites, seasonal dry-matter yield in drought-treated plots averaged 9.80 t/ha across four monocultures, 11.65 t/ha across six binary mixtures and 13.54 t/ha in an equal four-species mixture. The mixture advantages in harvested yield were clear in the archived estimates. Differences in proportional seasonal loss relative to monoculture references were +0.54 percentage points for binary mixtures and +1.81 points for the four-species mixture, with both conditional ranges including zero. A separate accounting of species yields on common measured harvests assigned 302.7 kg/ha of the four-species mixture's 783.2 kg/ha additional loss to its greater contemporaneous control-yield scale; allocation and remaining response components were uncertain. In a separate perennial ryegrass experiment, eight complete control–drought pairs lost 115.9 g/m² over two drought harvests and gained 52.2 g/m² above controls over two subsequent harvests. The latter offset 45.0% [36.7, 58.4] of the earlier loss, leaving 63.7 g/m² [43.2, 79.4] unrecovered within that window. These findings retain the practical benefit of mixture yield and the biological reality of compensatory growth while specifying their relation to observed losses. They do not establish a common mechanism, a failure of diversity insurance or a broadly replicated resistance–recovery trade-off.

## 1. Introduction

Forage production during a drought event depends on both the production attainable without that event and the fraction of that production retained under water limitation. Subsequent growth can also replace some of the lost harvest. For management, the useful outcome may therefore be harvested mass during a shortage, seasonal supply, variability among plots or years, or the amount of production recovered before the next shortage. These quantities share information but need not give the same ranking of plant communities. The distinction is established in the resilience literature, including the separation of resistance and recovery components by [Ingrisch and Bahn (2018)](https://doi.org/10.1016/j.tree.2018.01.013). Growth above a reference after drought can also coexist with a remaining cumulative size deficit, as demonstrated for trees by [Ovenden et al. (2021)](https://doi.org/10.1111/1365-2745.13576).

The relevant grassland experiments already provide strong reasons to consider several production outcomes. [Hofer et al. (2016)](https://doi.org/10.1111/1365-2664.12694) reported mixture overyielding and species-specific resistance or resilience, including yield aggregated across drought and post-drought periods. [Haughey et al. (2018)](https://doi.org/10.1038/s41598-018-33262-9) considered both mean yield and yield variability. [Alou et al. (2026)](https://doi.org/10.1016/j.ecolecon.2025.108852) examined natural insurance against drought risk. These publications must not be counted as independent experimental replications merely because they are separate papers. The Swiss data used here overlap this experimental lineage.

Compensatory growth has a separate mechanistic context. [Schärer et al. (2023)](https://doi.org/10.1111/nph.19291) used field observations and plant–soil transplantation to distinguish positive soil legacies from negative plant legacies after drought. That mechanism is an existing contribution of the original study. A harvest budget can add a specific quantitative question: how much of the earlier measured forage loss was offset by the subsequent measured excess?

We bring together completed estimates to address two limited questions. First, did mixtures' higher seasonal yield coincide with a demonstrably smaller proportional seasonal loss relative to monoculture references? Second, in the separate ryegrass experiment, did the observed post-drought harvest surplus eliminate the earlier harvest deficit? Species-level yield accounting provides an intermediate description of the mixture results. It is not used to infer a mechanism linking the two experiments. The contribution is an explicit quantitative interpretation of these experiments and observation windows; the distinction among yield, resistance and recovery is not proposed as a new concept.

## 2. Materials and methods

### 2.1 Archived analyses and synthesis boundary

The synthesis uses three completed result files frozen at repository commit `9c4b475ab845e12a470a06e761f52c2789bc478e`: [seasonal mixture yields](../results/swiss_mixture_yield_v1_20261206.json), [species-component accounting](../results/swiss_mixture_mass_at_risk_v1_20261206.json) and [Schärer field/transplant harvest balance](../results/schaerer_field_transplant_balance_v1_20261206.json). Their original executed analyses and decisions remain unchanged. Figure 1 presents selected archived estimates after unit or sign conversion. The source manifest records exact JSON pointers, Git blob identities, execution provenance, sample support and transformations. Rendering verifies those identities and extracted values before producing the figure.

The mixture source is associated with the dataset [10.3929/ethz-c-000786416](https://doi.org/10.3929/ethz-c-000786416) and Alou et al. (2026); the relevant original experimental reports are Hofer et al. (2016) and Haughey et al. (2018). The ryegrass source is Schärer et al. (2023), dataset [10.6084/m9.figshare.23584764](https://doi.org/10.6084/m9.figshare.23584764), version 1. The experiments are distinct, but the ryegrass experiment and the Zurich mixture site share the Zurich-Reckenholz region. They provide limited geographic breadth.

### 2.2 Seasonal yields and proportional losses

The mixture comparison includes *Lolium perenne*, *Cichorium intybus*, *Trifolium pratense* and *T. repens*: four monocultures, six binary mixtures and one equal four-species mixture. The three site-years are Tänikon 2011 and Zurich 2012–2013. Zurich's two years follow the same physical plots. The displayed common 11-composition set comprises 174 plot-years, 120 unique physical plots and 978 plot-by-harvest records. The larger source file contains 1,170 records and 206 plot-years, including Zurich-only dominated mixtures that are outside this displayed pool.

Whole-plot dry-matter yields were summed over five seasonal harvests at Tänikon and six in each Zurich year. Composition means receive equal weight within a category. Site-year masses receive weights 0.5, 0.25 and 0.25, giving equal total weight to each site. Let these pooled control and drought-treatment yields be C and D. Proportional seasonal loss is (C − D)/C. It is calculated from pooled masses, rather than by averaging individual-plot or site-year ratios. The reference loss uses the corresponding sowing-weighted monoculture yields, averaged over the same compositions and site-years.

Figure 1B shows the mixture loss fraction minus its monoculture reference, multiplied by 100. Positive values indicate a larger fractional loss in the mixture. The seasonal records do not provide an exact date/phase key for assigning harvests to drought and recovery in this reanalysis. Panels A and B consequently address seasonal performance of drought-treated plots, not a phase-specific estimate of resistance during water exclusion.

### 2.3 Species-component accounting

Species yields are derived from subplot measurements of the four sown species. They need not sum exactly to whole-plot yield. The complete common harvest sets are cuts 1–5 at Tänikon 2011, cuts 1, 2, 4, 5 and 6 at Zurich 2012, and cuts 1, 2, 4 and 5 at Zurich 2013. The displayed four-species contrast uses the equal mixture and four monoculture references: 90 plot-years, 60 unique physical plots and 420 plot-by-harvest records, with three control–drought replicate pairs for each of these five compositions in each site-year. The broader common-composition preprocessing set determines cut eligibility but is not the effective sample size of this contrast.

Within each stand and site-year, let cᵢ and dᵢ denote mixture species yields under control and drought, mᵢ and nᵢ the corresponding monoculture yields, and pᵢ the sowing fraction. Define eᵢ = pᵢmᵢ, rᵢ = (nᵢ − mᵢ)/mᵢ, and k = Σcᵢ/Σeᵢ. The actual signed response is A = Σ(dᵢ − cᵢ), the sowing-weighted monoculture expectation is E = Σeᵢrᵢ, and the response after reweighting to observed mixture control yields is Z = Σcᵢrᵢ. The exact accounting identity is:

> A − E = (k − 1)E + Σ(cᵢ − keᵢ)rᵢ + (A − Z).

The three terms describe control-yield scale, species allocation and the remaining response difference. Components were calculated within stand/site-year before weighted averaging. They are not reconstructed from pooled masses. Figure 1C reverses the signs so that additional loss is positive; interval bounds become [−upper, −lower].

This is algebraic reference accounting. Control yield is contemporaneous harvested production, not a measurement of biomass stored before drought. Neither the terms nor their shares identify causal mediation, facilitation, competitive release or actual water uptake depth. Because its measurement and harvest window differ, panel C is not a decomposition of the exact whole-season totals in panels A/B.

### 2.4 Four-harvest balance in the ryegrass field experiment

Schärer et al. studied a pure *L. perenne* ‘Allodia’ sward at Zurich-Reckenholz in 2020. The original field design had four spatial replicates, each containing four randomized control–drought paired blocks, for 16 pairs and 32 plots. The archived balance uses the eight pairs with both treatment arms observed at all four selected harvests: four pairs in each of two nitrogen strata, 16 plots and 64 arm-by-harvest measurements. All drought losses and recovery surpluses in the main balance use this identical cohort. The available 16-pair drought-only comparison is retained separately and is not substituted into the eight-pair recovery budget.

For cuts 3 and 4, drought-period loss L equals the negative sum of drought-minus-control yields. For cuts 5 and 6, recovery surplus S equals the sum of those differences after drought release. Remaining harvested loss is L − S, and the offset proportion is S/L. Means give equal weight to the two nitrogen strata and equal weight to complete pairs within each stratum. The reported offset is a ratio of pooled means, not an average of pairwise ratios. Measured zero yield at the fourth harvest is retained as a measured value.

The budget covers four nonoverlapping harvested regrowths. It is not total annual aboveground net primary production, a carbon balance, a test of eventual recovery after observation ended, or a measure of species compensation in a mixture. Plant–soil transplantation results are relevant published context, but their pot units are not added to the field budget.

### 2.5 Meaning of uncertainty

All displayed ranges are existing 2.5th–97.5th bootstrap percentiles from 5,000 draws. In the mixture analyses, control/drought replicate pairs and their harvest sequences were retained; Zurich's resampling indices were shared across years, and shared monoculture references remained shared. Tänikon pairing was based on stand/replicate identifiers, without establishing adjacent physical pairing. The small composition-specific replicate counts and two-site design limit generalization.

For the ryegrass budget, the archived procedure resamples complete paired blocks within nitrogen stratum, retaining four harvests together. The original design also contains four higher-level spatial replicates. Their mapping to the eight retained pairs has not been reconstructed in this synthesis. These intervals therefore describe the archived paired-block procedure; they should not be presented as validated randomization-level or geographic confidence intervals. The paired point estimates and the signs of all eight observed budgets remain descriptive evidence independently of that interval caveat. No new interval, fit or sensitivity analysis was added here.

## 3. Results

### 3.1 Mixtures retained a seasonal yield advantage

Control seasonal yield was 10.54 t/ha [10.30, 10.77] for the mean monoculture, 12.61 [12.34, 12.89] for binary mixtures, and 14.85 [13.65, 15.73] for the equal four-species mixture. Under drought treatment, the corresponding values were 9.80 [9.60, 9.99], 11.65 [11.41, 11.91] and 13.54 [12.75, 14.28] t/ha (Figure 1A). The binary mixture advantage relative to its monoculture reference was 1.85 t/ha [1.54, 2.17], and the four-species advantage was 3.74 t/ha [2.93, 4.48].

Proportional seasonal loss from the pooled means was 7.04% for the monoculture reference, 7.58% for binary mixtures and 8.85% for the four-species mixture. Differences from the respective references were +0.54 percentage points [−3.31, 4.28] and +1.81 [−2.60, 6.21] (Figure 1B). These estimates do not resolve a proportional-loss benefit or establish a harmful mixture effect. They also do not establish equivalence. Higher harvested mass under drought treatment is the clearly supported practical benefit in this comparison.

### 3.2 Extra component-species loss included a control-yield scale term

On the common species harvests, four-species control yield was 12,611.2 kg/ha and its sowing-weighted monoculture expectation was 8,398.7 kg/ha. Actual drought-minus-control yield was −1,322.9 kg/ha, compared with an expected −539.7 kg/ha. The additional loss was 783.2 kg/ha [203.8, 1,363.7] (Figure 1C).

The positive-loss accounting assigned 302.7 kg/ha [142.5, 448.3] to control-yield scale, 291.2 [−32.7, 638.3] to species allocation, and 189.3 [−365.8, 821.9] to the remaining response difference. The point components sum to the total by construction. The latter two ranges cross zero, and component intervals cannot be added to obtain a valid interval for their sum. The results neither allocate all additional loss to production scale nor establish a remaining interaction mechanism.

### 3.3 Recovery surplus incompletely offset the observed prior loss

The eight complete ryegrass pairs lost 115.945 g/m² [102.137, 126.623] over the two drought harvests and produced a subsequent surplus of 52.210 g/m² [45.060, 60.353]. The surplus offset 45.0% [36.7, 58.4] of the prior harvested loss, leaving 63.735 g/m² [43.193, 79.392] at the end of the four-harvest window (Figure 1D). Every retained pair had a positive recovery surplus and a positive remaining deficit. Those observed signs are not eight independent replications across locations.

The archived nitrogen-stratified estimates further illustrate the need to retain denominators. The offset was 29.4% without nitrogen and 53.0% with nitrogen; the difference was 23.5 percentage points [5.8, 46.7] under the archived resampling procedure. However, drought-period loss was also larger with nitrogen, 153.590 rather than 78.300 g/m². Remaining loss was 72.223 versus 55.247 g/m². The difference in remaining loss, 16.977 g/m² [−24.113, 48.190], was unresolved. A larger fraction offset therefore did not establish a smaller absolute remaining deficit in these data.

## 4. Discussion

### 4.1 A yield benefit is useful even when the loss fraction is unresolved

The mixture results support a concrete production benefit: more seasonal forage was harvested from mixtures under the drought treatment. A productive stand can retain more yield under drought while losing a similar or somewhat larger fraction of its control yield. This follows from D = C(1 − loss fraction). The positive yield advantage should therefore remain central to interpretation. Additional absolute loss relative to a lower-yield monoculture reference does not imply that the mixture supplied less forage or was a worse management option.

The species accounting locates part of the additional observed loss in the scale of contemporaneous control yield. It helps distinguish a large absolute difference associated with a large production base from an established change in species response. The remaining component is too uncertain to support a general claim about facilitation, competition or trait complementarity. Earlier exploratory neighbour-class analyses in this repository also do not provide an independently replicated mechanism; their status remains recorded in the [ecological results ledger](../ECOLOGICAL_RESULTS.md).

Our proportional seasonal-loss contrast is not the same estimand as plot-to-plot variance, temporal asynchrony, risk of falling below a forage threshold or utility under risk. Consequently, it does not overturn the stability results of Haughey et al. or the insurance analysis of Alou et al. Failure to resolve an improvement in one mean-response contrast is not evidence that diversity provides no insurance.

### 4.2 A recovery pulse has an amount and a duration

The ryegrass experiment demonstrates a substantial recovery surplus, but the measured surplus was smaller than the measured earlier loss. This statement requires no assumption that recovery ceased at the final harvest. Additional compensation could have occurred later; the present result ends with the observed window. Nor does the budget imply that the plants failed to resume growth: yields were above control at both recovery harvests.

Schärer et al.'s manipulation of soil and plant histories provides a plausible interpretation of enhanced post-drought growth alongside negative plant legacy effects, but that mechanism was established by the original authors. The field harvest balance cannot by itself apportion the residual deficit to plant versus soil processes. The original transplantation effect and the field offset ratio also have different denominators and units and must not be treated as interchangeable measures.

The nitrogen estimates are a useful descriptive warning against selecting an apparently favourable recovery metric without reporting its production base. A larger recovery surplus can coexist with a larger earlier loss. Inference about the treatment contrast remains subject to the incomplete reconstruction of the upper spatial replicate structure. The strongest observation here is the common-cohort mass budget and its consistently positive residual deficits, rather than an assertion of a general nitrogen mechanism.

### 4.3 Contribution relative to the original literature

The present contribution is narrow and explicit. It quantifies seasonal mixture overyielding beside proportional seasonal loss, provides a reference-based species accounting on its own measurement support, and reports how much of a separately observed field loss was offset within four harvests. Hofer et al. already combined drought and post-drought periods, so the current seasonal and common-cut summaries cannot be presented as revealing a cumulative loss that the original authors ignored. They also cannot contradict the original phase-specific resilience conclusions without matching those phase definitions.

Likewise, neither multiple resilience components nor cumulative deficits after growth recovery are new conceptual discoveries. The synthesis is valuable as a reproducible quantitative pilot and as a basis for selecting independent tests. It does not yet establish a new general ecological law, a resistance–recovery trade-off, or a mechanistic bridge from mixture composition to later compensation.

## 5. Evidence limits and next empirical tests

| Candidate statement | Current status |
|---|---|
| Mixtures provided higher seasonal forage yield under drought treatment in this Swiss comparison. | Supported by archived yield contrasts; restricted to the tested species, compositions, sites and weighting. |
| Mixtures reduced proportional seasonal loss relative to monoculture references. | Unresolved; both displayed difference ranges include zero. |
| Species interactions caused the additional mixture loss. | Not established; the accounting is noncausal and the remaining component is uncertain. |
| Recovery surplus fully offset the earlier ryegrass loss within four observed harvests. | Contradicted by the observed common-cohort budget; all eight retained pairs remained below their cumulative controls. |
| Diversity insurance fails, or grasslands generally remain unrecovered after drought. | Unsupported; these are different estimands and broader populations than the present evidence. |
| The two experiments establish the same underlying mechanism. | Unsupported; community composition, treatment context and measurement windows differ. |

The principal limitations are two mixture sites, repeated Zurich plots, a single ryegrass location, small numbers of complete replicate pairs, uncertainty about the upper replicate structure in the archived field bootstrap, and different measured components and harvest windows. Complete-cohort restriction also defines the target population: the eight-pair budget is not automatically the budget for all original field plots. No missing species values were converted to zero, and no unmeasured interval was filled by interpolation. The figure is not a meta-analysis; its panels must not be treated as independent effect estimates of one common parameter.

Two ecological predictions warrant independent data. First, the proportional-yield benefit of mixture composition may depend on the water remaining in the soil layers that plants actually use, beyond nominal species richness or root-depth classes. A useful independent experiment would combine common-window harvests with soil moisture profiles, measured water uptake, species yields and nitrogen conditions. The prediction concerns available water and realized uptake; it does not assert that a nominally deep-rooted species always confers protection.

Second, enhanced nutrient availability after rewetting may promote an early growth pulse, while cumulative loss compensation also depends on surviving regenerative tissues and the remaining growing season. An independent experiment could compare nutrient supply, tiller or meristem survival, and successive harvest surpluses against a fixed prior loss window. These are proposed ecological hypotheses, not newly registered confirmatory endpoints of the present data.

The existing [Künzi protocol](../docs/KUNZI_HARVEST_BALANCE_PROTOCOL_20261206.md) is the next operational harvest-budget analysis when its official raw files become available. Its four-harvest window and overlap with the longest drought treatment remain explicitly bounded. [Konza](../docs/KONZA_HISTORY_RECOVERY_DESIGN_AUDIT_20261206.md) additionally requires a defensible mapping of historical treatment assignment and retained experimental units. Neither source currently contributes an empirical result to this figure. Further subgroup searches within the present Swiss data are not required to finish this synthesis.

## Figure and reproducibility

![Figure 1. Forage yield and remaining drought losses.](../figures/drought_performance_synthesis_20261206.png)

The [full figure caption](DROUGHT_PERFORMANCE_FIGURE_CAPTION_20261206.md) specifies each panel's support, weighting and uncertainty. Vector versions are available as [PDF](../figures/drought_performance_synthesis_20261206.pdf) and [SVG](../figures/drought_performance_synthesis_20261206.svg). The [source manifest](../results/drought_performance_synthesis_source_values_20261206.json), [displayed-values CSV](../results/drought_performance_synthesis_20261206_figure_values.csv) and [render receipt](../results/drought_performance_synthesis_render_receipt_20261206.json) preserve exact values and transformations. Run `python scripts/render_drought_performance_synthesis.py` from a checkout with numpy and matplotlib installed to verify the source objects and regenerate the outputs. The renderer does not execute any original analysis script.

## References

- Hofer, D., et al. (2016). Yield of temperate forage grassland species is either largely resistant or resilient to experimental summer drought. *Journal of Applied Ecology*, **53**, 1023–1034. [https://doi.org/10.1111/1365-2664.12694](https://doi.org/10.1111/1365-2664.12694).
- Haughey, E., Suter, M., Hofer, D., Hoekstra, N. J., McElwain, J. C., Lüscher, A., & Finn, J. A. (2018). Higher species richness enhances yield stability in intensively managed grasslands with experimental disturbance. *Scientific Reports*, **8**, 15047. [https://doi.org/10.1038/s41598-018-33262-9](https://doi.org/10.1038/s41598-018-33262-9).
- Alou, N., Schaub, S., Suter, M., Lüscher, A., & Finger, R. (2026). Plant diversity to cope with increased drought risk in grasslands. *Ecological Economics*, **241**, 108852. [https://doi.org/10.1016/j.ecolecon.2025.108852](https://doi.org/10.1016/j.ecolecon.2025.108852). Final volume year is 2026; the DOI contains 2025.
- Schärer, M.-L., Lüscher, A., & Kahmen, A. (2023). Post-drought compensatory growth in perennial grasslands is determined by legacy effects of the soil and not by plants. *New Phytologist*, **240**, 2265–2275. [https://doi.org/10.1111/nph.19291](https://doi.org/10.1111/nph.19291).
- Ingrisch, J., & Bahn, M. (2018). Towards a Comparable Quantification of Resilience. *Trends in Ecology & Evolution*, **33**, 251–259. [https://doi.org/10.1016/j.tree.2018.01.013](https://doi.org/10.1016/j.tree.2018.01.013).
- Ovenden, T. S., et al. (2021). Life after recovery: Increased resolution of forest resilience assessment sheds new light on post-drought compensatory growth and recovery dynamics. *Journal of Ecology*, **109**, 3157–3170. [https://doi.org/10.1111/1365-2745.13576](https://doi.org/10.1111/1365-2745.13576).
