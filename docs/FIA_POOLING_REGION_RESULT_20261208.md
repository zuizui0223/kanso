# Fixed east–west contrast: completed addendum
2026-12-08. Original fixed geographic split in protocol 5eca8cd0cd1703553b2952e103917ea112c8a7d5; implementation bae6cbfa0f88d86552e5bde95806f2f067b4fad5, run 48034962047/job 147369283495/artifact 16155694342. Reused archived broad_primary_cells.csv from 48034444401; 204 cell×exposure rows; all region-specific point estimates reproduced to 1e-8. No raw data download, selection change, or repeat fitting. Joint resampling of 102 base cells and 41 blocks (2,000 draws each) preserves shared exposure pairing and regional membership. East 73 cells, west 29, based on cell-center longitude >= -100 vs < -100. 
| Exposed east minus west | Estimate | Cell 95% interval | Block 95% interval |
|---|---:|---:|---:|
| Local H offset (pp) |28.170|18.559,36.399|18.772,36.230|
| 2.5deg pooled H offset (pp) |26.757|11.149,40.010|9.594,39.905|
| All-region H offset (pp) |2.323|0,27.299|0,31.408|
| Local T offset (pp) |27.263|17.703,35.643|17.223,35.626|
| 2.5deg pooled T offset (pp) |26.983|10.129,41.178|8.580,40.852|
| All-region T offset (pp) |3.307|0,28.449|0,32.640|
| Signed net accumulation N (Mg/ha/yr) |1.737|1.192,2.259|1.101,2.375|
Tiny negative endpoints (-1.4e-14) from arithmetic at 100% are rounded to 0 for prose. Regional aggregation attenuates geographic differences in local offset; no established all-region contrast. H all-minus-local gap east minus west -25.846 pp [-32.643,-3.822], block [-33.115,-.231]; T -23.956 [-31.246,-2.027], block [-31.968,1.519]. Thus the point difference in total masking is large but not consistently significant across growth conventions and block sensitivity. No-low-year local east-minus-west H +36.432 pp, block [20.626,46.221]; T +37.557, block [21.193,47.367]. Difference of regional differences with dry exposure H -8.262 pp, cell [-18.211,4.353], block [-17.867,6.139]; T -10.294, block [-19.708,4.098]. The geographic contrast exists in both exposure strata; no evidence it is specifically induced by low precipitation. Same FIA inventory, no independent replication or causal claim. 
