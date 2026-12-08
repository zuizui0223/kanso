# Chronic moisture environment and within-plot sensitivity to water shortage
2026-12-08. Fixed exploratory protocol and execution ce7699143bf36c5708adc8e3502b849cdaf7f46d; successful run 48052256744/job 147428688187/artifact 16163439040. Same previously verified broad FIA Growth.Rdata, GPCC source, and archived 151-cell annual moisture table from run 48050495158/artifact 16163026963. Original filters and repeated-plot cohort counts reproduced exactly; maximum reconstructed soil standardized anomaly error 1.31e-7. No new climate downloads, previous biological fits rerun or independent replication. Anonymous interval archive (92,646 intervals/52,970 physical plot ordinals/151 cells) SHA256 29ce1447f728bdebc3ce1e9621b6d10e8e3ce201e4c8e53961962057916e8e56; retain for subsequent work without raw input reacquisition. No raw plot IDs or plot coordinates. 
Primary repeated sample 66,607 intervals/26,931 plots/91 cells/29 nested five-degree blocks; binary paired sample 40,605/15,543/78/26. Equal cell, equal physical plot, equal interval weights; within-plot FE, census midpoint and square and duration; joint soil and rainfall standardized interval anomalies and both interactions with long-run chronic soil dryness. Chronic dryness = negative centered soil normal / among-cell SD, mean 412.49 mm, SD 77.67 mm, observed standardized range -1.303 to +2.610. Static climate mean absorbed by plot FE, not identified as an independent temporal coefficient. D is locally unmatched death biomass, H=N+M, G=H-R implied survivor gain, not exact individual positive growth. All flux Mg aboveground dry matter/ha/year. Anomaly is interval-average local historical SD, not an annual event or physiological stress; sensitivity also scales rainfall by proportion of normal. 2,000 cell and block bootstrap refits; all primary draws valid; mass budget identities verified for point and draws.

## Primary interaction: no resolved amplification of unmatched death biomass
| Outcome | Rain anomaly × chronic soil dryness | Cell 95% interval | Block 95% interval |
|---|---:|---:|---:|
| Implied survivor gain G |-.23382|[-.38725,-.06552]|[-.37193,-.07227]|
| Adult entry R |+.05410|[-.00607,.11497]|[-.01895,.12908]|
| Signed nonmortality gain H |-.17971|[-.33396,-.03384]|[-.27287,-.05654]|
| Recorded mortality M |+.10674|[-.23949,.43636]|[-.22047,.45896]|
| Locally unmatched death mass D |+.09860|[-.24375,.40134]|[-.24166,.44104]|
| D_T from alternative tree increment |+.08625|[-.25310,.39042]|[-.26033,.43751]|
| Net change N |-.28645|[-.70372,.12888]|[-.69956,.10865]|
| Positive surplus S |-.16592|[-.33307,-.00703]|[-.28359,-.01372]|
Per +1 local rain-deficit SD and +1 among-cell chronic dryness SD. D interaction remains positive in all leave-one-block-out fits (.03054 to .25821) but spatial intervals broad. Stand adjustment D +.09804, binary-paired +.11586, paired+stand +.15417, all cell/block intervals include zero. Alternative chronic rainfall normal -.01760; rain-only -.06718, proportional rain +.03364, spatial interaction adjustment +.38155; all unresolved. No claim that dry-climate forests have universally higher mortality sensitivity, greater uncompensated losses or resistance adaptation. Previous conditional main rain-D association and prior soil-D primary failure remain unchanged.

## Secondary: conditional gradient in survivor growth response
| Chronic soil dryness | G slope per 1 local rain-deficit SD | 95% block interval |
|---|---:|---:|
| -1 SD (wetter climate) |-.02146|[-.28972,.18892]|
| 0 SD |-.25527|[-.41563,-.08347]|
| +1 SD (drier climate) |-.48909|[-.66929,-.28022]|
Direct slope contrast +1 vs -1 = -.46763 [-.74385,-.14454] block. This is not inference from different significance of the two slopes; it is the estimated interaction. Values ±1 are within the observed climate range, but model slopes are linear summaries conditional on the model, not matched experiments.
| Fixed sensitivity | G interaction | Block 95% interval |
|---|---:|---:|
| Joint stand adjustment |-.27998|[-.41673,-.09738]|
| Binary-paired |-.24056|[-.41015,-.00837]|
| Binary-paired stand adjustment |-.30106|[-.46331,-.00391]|
| Chronic log-rain normal |-.19976|[-.41737,.08194]|
| Proportional rainfall deficit (per 10% normal) |-.11433|[-.21824,.00074]|
| Lat/lon×both anomalies adjustment |-.06261|[-.43787,.39987]|
| Rain-only |-.10338|[-.23421,.03584]|
Cell and block intervals negative for primary, stand, paired and paired_stand; not robust across the alternative modifier, proportional deficit, spatial interaction adjustment, or rain-only specifications. Thus conditional secondary evidence of growth sensitivity, not general climate-dependent response or causal acclimation. H and S interactions negative in primary and stand but not paired; N interaction negative only in paired+stand block, cell unresolved. Soil anomaly × chronic dryness R interaction -.07947 block [-.13884,-.00598], near consistency in paired/stand but not proportional/spatial models; no identified physiology or proof different mechanisms. 
The driest third of cells has 3,795 repeated plots/9,932 intervals versus wettest third 12,392/30,333; rain-deficit 5–95% interval range -.956 to .528 versus -1.296 to .774. Mean within-plot rain SD .425 versus .563. Chronically dry climates have thinner temporal support and less observed anomaly variation; 1-SD interval slope is a model coefficient, not universal extreme-event response. Conditional coefficients may reflect correlated moisture variables and geographical response structure. 
## Decision and manuscript implications
Separate three levels: (1) established descriptive long-term moisture gradient in local coverage (previous -13.14 pp per SD, maintained with lat/lon and rainfall normal), driven principally by lower additions rather than resolved mortality gradient; (2) previously supported conditional within-plot association of rainfall deficit with D, with model-dependence; (3) newly tested cross-level interaction on D not established. Secondary growth interaction adds a plausible demographic route but is spatial/model-sensitive. Do not title the paper as proof that chronically dry forests amplify drought-induced mortality deficits. Keep continuous geography as main macroecological contribution, and report temporal main associations plus explicit interaction limitations. No new sealed 284b endpoint. Next useful step: an independently specified standardized stock/stand-age comparison of moisture geography and demographic budget components on the now-retained interval data, or a distinct external inventory for geographic transfer; no repeated tuning of this interaction.
