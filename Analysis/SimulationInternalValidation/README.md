# Internal model validation

[Simulation code](run_simulation.R) · [Global-null Type I error table](type1_error.csv)

Global-null rejection rates use raw `p < 0.05` across all 50 taxa. ANCOM-BC2 rejections also require passing its pseudocount sensitivity check.

| Median reads per sample (controls / cases) | Sample size (controls / cases) | Calibrated power | FDR (raw p + BH) | Global-null Type I error |
| --- | --- | --- | --- | --- |
| 8,000 / 8,000 (matched) | 80 / 80 | [PDF](figures/80_80_matched_power_calibrated_bh.pdf) | [PDF](figures/80_80_matched_fdr_raw_bh.pdf) | [PDF](figures/80_80_matched_type1_error.pdf) |
| 8,000 / 8,000 (matched) | 100 / 100 | [PDF](figures/100_100_matched_power_calibrated_bh.pdf) | [PDF](figures/100_100_matched_fdr_raw_bh.pdf) | [PDF](figures/100_100_matched_type1_error.pdf) |
| 8,000 / 8,000 (matched) | 120 / 120 | [PDF](figures/120_120_matched_power_calibrated_bh.pdf) | [PDF](figures/120_120_matched_fdr_raw_bh.pdf) | [PDF](figures/120_120_matched_type1_error.pdf) |
| 8,000 / 8,000 (matched) | 152 / 91 | [PDF](figures/152_91_matched_power_calibrated_bh.pdf) | [PDF](figures/152_91_matched_fdr_raw_bh.pdf) | [PDF](figures/152_91_matched_type1_error.pdf) |
| 5,855.5 / 3,678 (CDI) | 80 / 80 | [PDF](figures/80_80_cdi_power_calibrated_bh.pdf) | [PDF](figures/80_80_cdi_fdr_raw_bh.pdf) | [PDF](figures/80_80_cdi_type1_error.pdf) |
| 5,855.5 / 3,678 (CDI) | 100 / 100 | [PDF](figures/100_100_cdi_power_calibrated_bh.pdf) | [PDF](figures/100_100_cdi_fdr_raw_bh.pdf) | [PDF](figures/100_100_cdi_type1_error.pdf) |
| 5,855.5 / 3,678 (CDI) | 120 / 120 | [PDF](figures/120_120_cdi_power_calibrated_bh.pdf) | [PDF](figures/120_120_cdi_fdr_raw_bh.pdf) | [PDF](figures/120_120_cdi_type1_error.pdf) |
| 5,855.5 / 3,678 (CDI) | 152 / 91 | [PDF](figures/152_91_cdi_power_calibrated_bh.pdf) | [PDF](figures/152_91_cdi_fdr_raw_bh.pdf) | [PDF](figures/152_91_cdi_type1_error.pdf) |
