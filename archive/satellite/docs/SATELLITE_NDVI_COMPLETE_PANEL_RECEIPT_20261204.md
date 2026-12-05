# Complete 34-year NDVI measurement support (no drought-response outcome)
2026-12-04. Run 47276598460, job 144851742212. Four successful AVHRR artifact receipts were independently checked by assembler (pinned source hashes, sample hashes, full years, dates, nested quality masks). Synthetic permanent-mask and WLS phase tests passed. Artifact 15813122545 includes verified annual panel; SHA256 3e9840d2ae3b49a673a663264b88b5cdec6a7eeea8a4f58c3f8558493ddbc455.

| Fixed 34-year mask | >=29/36 complete pixels | Also mean NDVI >=0.2 |
|---|---:|---:|
| Numeric and documented QC<=2 | 651 | 607 |
| QC<=1 | 327 | 292 |
| QC=0 | 5 | 0 |

These are pre-climate/pre-forest support counts, not dry-history effects. The strict no-interpolation/no-snow-cloud mask cannot support any vegetated analysis under frozen rules. Do not lower the permanent-pixel gate. QC<=1 loses approximately 52% of primary vegetated cells, so any sensitivity comparison must acknowledge different spatial support. All-vegetation secondary must not substitute for forest-rich primary.

Outcome regression did not start: initial reconstructed forest parser assumed a single netCDF, whereas the exact MOD44B archive has 22 annual files (source job 144769774490). Source-only fix fe90911766d8ca03fb0b31c770f8cbb15149324c parses exact annual names and preserves coverage/units/grid/threshold checks. Retry 47276785017 launched. Original preflight checkpoint remains unchanged and must pass before opening outcome regression. New confirmatory endpoints: 0.
