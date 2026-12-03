# Internal model validation

[Simulation code (50 taxa)](sample_size_and_depth/run_simulation.R) · [Global-null Type I error table](sample_size_and_depth/type1_error.csv)

## Figures by sample size and depth

| Depths | Controls / cases | Calibrated power | FDR (raw p + BH) | Global-null Type I error |
| --- | --- | --- | --- | --- |
| Matched | 80 / 80 | [PDF](sample_size_and_depth/figures/80_80_matched_power_calibrated_bh.pdf) | [PDF](sample_size_and_depth/figures/80_80_matched_fdr_raw_bh.pdf) | [PDF](sample_size_and_depth/figures/80_80_matched_type1_error.pdf) |
| Matched | 100 / 100 | [PDF](sample_size_and_depth/figures/100_100_matched_power_calibrated_bh.pdf) | [PDF](sample_size_and_depth/figures/100_100_matched_fdr_raw_bh.pdf) | [PDF](sample_size_and_depth/figures/100_100_matched_type1_error.pdf) |
| Matched | 120 / 120 | [PDF](sample_size_and_depth/figures/120_120_matched_power_calibrated_bh.pdf) | [PDF](sample_size_and_depth/figures/120_120_matched_fdr_raw_bh.pdf) | [PDF](sample_size_and_depth/figures/120_120_matched_type1_error.pdf) |
| Matched | 152 / 91 | [PDF](sample_size_and_depth/figures/152_91_matched_power_calibrated_bh.pdf) | [PDF](sample_size_and_depth/figures/152_91_matched_fdr_raw_bh.pdf) | [PDF](sample_size_and_depth/figures/152_91_matched_type1_error.pdf) |
| CDI | 80 / 80 | [PDF](sample_size_and_depth/figures/80_80_cdi_power_calibrated_bh.pdf) | [PDF](sample_size_and_depth/figures/80_80_cdi_fdr_raw_bh.pdf) | [PDF](sample_size_and_depth/figures/80_80_cdi_type1_error.pdf) |
| CDI | 100 / 100 | [PDF](sample_size_and_depth/figures/100_100_cdi_power_calibrated_bh.pdf) | [PDF](sample_size_and_depth/figures/100_100_cdi_fdr_raw_bh.pdf) | [PDF](sample_size_and_depth/figures/100_100_cdi_type1_error.pdf) |
| CDI | 120 / 120 | [PDF](sample_size_and_depth/figures/120_120_cdi_power_calibrated_bh.pdf) | [PDF](sample_size_and_depth/figures/120_120_cdi_fdr_raw_bh.pdf) | [PDF](sample_size_and_depth/figures/120_120_cdi_type1_error.pdf) |
| CDI | 152 / 91 | [PDF](sample_size_and_depth/figures/152_91_cdi_power_calibrated_bh.pdf) | [PDF](sample_size_and_depth/figures/152_91_cdi_fdr_raw_bh.pdf) | [PDF](sample_size_and_depth/figures/152_91_cdi_type1_error.pdf) |

## Joint effects and mechanism separation (original validation)

| Comparison | Figures |
| --- | --- |
| Joint effects, 80 per group | [Calibrated power](figures/power.pdf) · [FDR (raw p + BH)](figures/fdr.pdf) |
| Global-null Type I error (samples per group) | [60](figures/type1_error_60_60.pdf) · [80](figures/type1_error_80_80.pdf) · [120](figures/type1_error_120_120.pdf) |
| Mechanism separation, 80 per group | [Calibrated rejection probabilities](figures/mechanism_separation.pdf) |

[Analysis code](code/) · [Manuscript figure data](tables/main_plot_data.csv)
