# Measured species biomass at risk and mixture-context responses — completed decision
2026-12-06. Outcome-aware protocol 7df6aa6d24ff7c46a9a098b0f9bb779eeec20e5b, following the completed Swiss mixture yield study. Source Alou et al. DOI 10.3929/ethz-c-000786416, exact artifact 15955563119. Analysis run 47604315330, job 145939342916, artifact 15967934287, execution 67c6f098a64e3bdcfae0d03b31f9d0390c2c9318. Full receipt results/swiss_mixture_mass_at_risk_v1_20261206.json. Exact earlier 11 stands and measured component support: Taenikon 2011 cuts 1–5; Zurich 2012 cuts 1,2,4,5,6; Zurich 2013 cuts 1,2,4,5. Two sites (Zurich same plot pairs in both years); 2–3 matched pairs per stand; all 192 previous point comparisons reproduce within 5.69e-14 kg/ha. All 5000 draws valid for category decomposition. No harvest date/phase inferred. Sown-species subplot-derived DMY, not necessarily whole-plot total. Source already establishes overyielding and diversity insurance. This is a distinct descriptive comparison, not proof of a mechanism.

## Amount at risk, species allocation and changed responses
For each mixture and species, measured control biomass c, corresponding mono control/drought m,n, sowing fraction p, e=p*m, r=(n-m)/m. Expected D-C E=sum(e*r); actual A=sum(d-c); reweighted reference Z=sum(c*r). Scale=(sum(c)/sum(e)-1)*E; allocation=sum((c-k*e)*r); context=A-Z. Exact A-E=scale+allocation+context throughout all draws. c is contemporaneous control yield on the sampled cuts, not measured pretreatment biomass. The reweighted reference is a constructed comparison, not a biological intervention.

Equal-site weighting (Taenikon .5; Zurich each year .25), different sampled cuts, conditional 5000 paired-plot bootstrap draws:
| Endpoint (kg/ha) | Binary mixtures | Equal four-species mixture |
|---|---:|---:|
| Observed control mass | 10380.30 | 12611.17 |
| Sowing-weighted expected control mass | 8398.69 | 8398.69 |
| Expected net D-C | -539.71 | -539.71 |
| Reweighted net D-C | -787.10 | -1133.62 |
| Actual net D-C | -793.88 | -1322.94 |
| Actual minus expected | -254.17 [-771.97,242.74] | -783.23 [-1363.73,-203.79] |
| Scale | -150.57 [-201.54,-54.47] | -302.66 [-448.31,-142.46] |
| Allocation | -96.83 [-179.24,9.29] | -291.25 [-638.34,32.68] |
| Context | -6.78 [-589.21,489.13] | -189.32 [-821.88,365.85] |

Larger control mass at risk contributes to the additional observed deficit under the weighted monoculture proportional-response reference. No established pooled extra context loss after reweighting; no claim that all differences are explained by mass. Components vary by site-year. Four-species context: Taenikon 2011 +278.29 [-822.71,1136.08], Zurich 2012 -1426.31 [-2268.71,-620.16], Zurich 2013 +112.43 [-626.70,939.64]. Do not generalize the negative context response across years. Taenikon allocation -640.39 [-1172.32,-154.43]; different mechanisms compatible with the same net contrast. Pooled binary actual gross gain 637.19 vs reweighted 227.93; actual gross loss 1431.07 vs reweighted 1015.03; four actual gain 972.58 vs reweighted 272.01, actual loss 2295.52 vs reweighted 1405.63. These are point estimates; no separately bootstrapped gain differences in this protocol. Pooled G/L actual .4453/.4237 vs reweighted .2246/.1935 (binary/four). The ratio alone does not establish improved net mass response or physiological substitution.

## Species patterns and independent pair-half checks
Equal four-species stand, observed D-C kg/ha:
| Species | Taenikon 2011 | Zurich 2012 | Zurich 2013 |
|---|---:|---:|---:|
| Lolium perenne | -15.05 | -755.01 | +1264.44 |
| Cichorium intybus | -717.18 | +371.91 | +396.14 |
| Trifolium repens | +928.92 | -315.42 | -159.35 |
| Trifolium pratense | -1101.78 | -1032.78 | -3251.51 |
T. pratense context term negative in all three site-years (-1486.41 [-2572.81,-477.84]; -613.23 [-3079.58,1258.33]; -1537.50 [-2872.63,-266.85]). This is a candidate species-specific pattern across two sites, not three independent ecological replications. Strong positive L. perenne context in Taenikon +1427.72 [1020.77,1826.53], weak negative in Zurich 2012, positive but uncertain in Zurich 2013. C. intybus is not universally a positive responder (four-species loss in Taenikon).
In each site-year, the only species among the predefined mixture-by-species cases exhibiting strict sign reversal in both disjoint pair halves (positive D-C in mixture and negative D-C in mono) is C. intybus. Exact stable cases: Taenikon Bi Ci-Tp (mix +589.37/+2717.58; mono -1300.19/-287.32); Zurich 2012 Bi Ci-Tr (+1277.70/+117.33), Bi Lp-Ci (+362.23/+524.94), Equal (+32.41/+1050.90), mono -250.34/-598.07; Zurich 2013 Bi Ci-Tp (+1785.38/+643.66), Bi Ci-Tr (+841.36/+208.68), Equal (+91.58/+1005.26), mono -802.34/-624.39. Seven repeated mixture-by-site-year cases, shared monoculture controls and repeated Zurich pairs, not seven independent experiments. Retain all failed sign reversals; selection is split-wise descriptive. No formal trait mechanism (e.g. rooting depth) inferred, no causal competition/facilitation claim. Gain identities and signed pooled heldout contributions are much less stable in 2011/2012 than 2013; do not claim general compensation recurrence.

## Ecological decision
A high-yield mixture can suffer a larger absolute harvested mass deficit even if its species' proportional drought response is unchanged. The observed reference decomposition establishes a mass-at-risk component in these fixed plots, not an ecological law. The repeated Cichorium sign reversals are a testable species-neighbourhood hypothesis; Trifolium pratense losses can outweigh gains. Species identities and realized relative biomass matter beyond richness. Need independent experiments, directly measured traits/soil exposure and exact harvest dates to distinguish competition release, facilitation, root access and legacy; no further subgroup mining of the same small study to establish causality. All work in kanso; original 284b unchanged, new sealed endpoints zero.
