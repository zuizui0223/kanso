# NOAA macro drought: trait and within-species climate context decision

2026-12-03. Completed exploratory follow-up, not an independent or sealed 284b endpoint. Protocol cda68fa51caf07d9573870a62c36a8d7fed1fa8a. Prior main analysis and seasonal-history decisions unchanged. Original invited M1/M2 manuscript and ledger untouched.

## Inputs and eligible support

Fixed original 4,489 summer focal-event rows, 1,128 chronologies. Verified exact previous seasonal output, initial NOAA source and prior result archive hashes and manifests. New trait acquisition 47024734648; official species registry added before fitting in 47024927028 (artifact 15681130657; outer ZIP SHA256 9a08eb3a9f22548a0fdd1f5f16ac79336e17c0fc8c4f06e8455420fe1eb72175). GWDD v2.2 binomial table DOI 10.5281/zenodo.20815517, published MD5 2ce721e791fca2b5eb17c31f81a59228; SHA256 d7158322fa9b45e64d55a72990932630186c5dc5ddfb1d5cb71dda5fd49e975d. NOAA species search registry SHA256 85a8e8e46d5adddb6d6e2829513a1495eea021e450e2dcc26bb766eb87383bd5. WorldClim v2.1 10m bio10 SHA256 cf01e8d20c539310225f9d7af1d9e3492898f0a43c3a2ed243d42fbccbe7dc51. Original NOAA metadata lists codes only; leading binomial from official registry matched exactly to GWDD, no fuzzy synonym match or genus imputation. 23 codes/779 chronologies met climate range and spatial support; PCOB and PILO (26 chronologies) excluded because explicit registry alternatives also have separate GWDD binomial rows. Final 21 nominal conifer taxa, seven genera, 753 chronologies, 2,976 events, 179 cells, 112 five-degree blocks, 21 countries. 498 North America, 182 Europe, 73 Asia chronologies. Complete bio10 and matched trunk WD within retained panel; WD 0.35–0.54. Four genera with within-genus WD variation. This is a nominal taxonomic linkage, not species delimitation (some labels include aliases).

## Fixed comparison

Within-chronology weighted regression with both history labels, both seasons' pre1/current/post1/post2 precipitation anomalies, year fixed effects and history interactions with within/between sampled-species climate, latitude, seasonality, region. Main moderator = (summer history by within-species log2 mean summer precipitation minus other-season counterpart) on post-minus-during RWI. Positive means the seasonal delayed deficit is more negative toward the drier sampled end of the species range. Equal species, within-species cells and within-cell chronologies, then balanced summer-history groups. 1000 crossed positive exponential multipliers over spatial blocks and species (genus for within-genus density model); conditional descriptive intervals, not calibrated general multiway coverage. No extrapolation to unsampled species or full climatic niches.

| Model / moderator | Estimate (100 x RWI units) | Conditional 95% interval |
|---|---:|---|
| Within-species precipitation, primary | -1.867 | [-20.233,13.640] |
| Equal chronology weights | +1.315 | [-13.853,12.531] |
| Temperature adjusted | -2.242 | [-21.233,13.059] |
| 10-degree blocks | -1.867 | [-21.028,13.204] |
| WD per across-species SD, temperature adjusted | -2.529 | [-11.516,5.252] |
| Within-genus WD (same SD unit) | -0.250 | [-13.943,9.337] |
| Genus mean WD (same SD unit) | -5.395 | [-14.657,4.927] |
| Retrospective species-specific history slopes | -5.567 | [-23.074,11.607] |
| Same + temperature | -5.709 | [-23.100,10.063] |

All intervals include zero. Neither primary directional gate nor a repeatable density modifier supported. Summer-history × within-species climate coefficients during +5.412 [-4.327,14.670], post +1.924 [-6.433,8.961], rebound -3.487 [-12.773,4.422]. Between-species sampled precipitation effect on phase -2.808 [-18.843,15.063]. No selected secondary positives promoted. Equal chronology weighting changes primary sign; leaving Larix out also changes sign, while leaving Pinus out loses density support (13 taxa, below 15). Separate spatial-only and taxon-only intervals also include zero for main contrast. Retrospective audit with separate history slopes for each species absorbs between-species climate differences; region interactions removed there to avoid nesting. Not a new primary test.

## Decision

Close these fixed moderator hypotheses without changing climate range gates, weights, taxa or trait. The preceding negative summer-history post association is not thereby disproved; its ecological heterogeneity remains unresolved. Climate context is sampled-site rainfall climatology, not the full species niche, temperature is a climatological proxy, WD not direct hydraulic vulnerability. Small number of taxa, conifer-only support, observational climate and geographic sampling, event selection and dependence preclude claims of physiological mechanisms or global forest universality. Prior art already addresses traits and drought growth and seasonal effects (10.1111/gcb.16123; 10.1029/2021EF002530; 10.1111/geb.70129). New confirmatory endpoints: 0.

## Reproducibility

Independent weighted pair-difference audit reproduced 432 coefficients in seven panels, maximum absolute difference 1.942890293094024e-15 RWI. All primary and bootstrap phase identities checked. Local delivered archive 284b_noaa_macro_trait_context_results_20261203.zip, 4,754,152 bytes, SHA256 c1c5fdc905bb28967e84cddd565b77219530b7f6402568d79a3e2ca34d3a16b8; CRC and 13 payload hashes verified. Exact executed analyze_trait_context.py SHA256 e78d6811baa9a7e5d473039d90ac1644ee867b380a3cf114c2519125353190e5; independent_audit.py SHA256 2f12fd255b45efcdc540b298d757f7bb984b727a4493de077792e23852f39e0b; summary d5e2fb5b7f19249412843a890d1736796bf9c8bdff880750d79c39a957ae54e9; audit f24b34ae0769f0cfbe522530a372045e8969199f8cdad142aaf6ea74217024c3; CSV 8eb40e91cccc8b62d3b6f29489dafb75c38349f348b37039a9ad8bda39bf2274. Archive contains exact analysis scripts, support tables, full fit outputs, audit and trait-source archive. The repository stores the protocol, acquisition code and this decision, not the full local executed script/results ZIP. Reproduction requires three earlier pinned NOAA ZIPs as documented in archive README.
