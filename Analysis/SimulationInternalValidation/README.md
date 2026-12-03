# Internal model validation

This study examines how SACAT separates structural absence (SA) from relative
abundance (RA) conditional on presence. Counts are generated under the
latent-state model, allowing each source of variation to be controlled.

## Sample size, sequencing depth, and covariate strength

The [simulation code](sample_size_and_depth/run_simulation.R) crosses four sample-size pairs with two depth designs and four covariate coefficients (0, 0.25, 0.50, 0.75). A coefficient of zero omits the covariate. Matched depths use a common distribution with a target median of 8,000 reads. CDI depths are sampled within group from the Schubert cohort. Each of the 672 settings has 100 replications and 50 focal taxa.

| Controls / cases | Matched depths | CDI depths |
| --- | --- | --- |
| 80 / 80 | [Power](sample_size_and_depth/figures/80_80_matched_power_calibrated_bh.pdf) · [FDR](sample_size_and_depth/figures/80_80_matched_fdr_raw_bh.pdf) | [Power](sample_size_and_depth/figures/80_80_cdi_power_calibrated_bh.pdf) · [FDR](sample_size_and_depth/figures/80_80_cdi_fdr_raw_bh.pdf) |
| 100 / 100 | [Power](sample_size_and_depth/figures/100_100_matched_power_calibrated_bh.pdf) · [FDR](sample_size_and_depth/figures/100_100_matched_fdr_raw_bh.pdf) | [Power](sample_size_and_depth/figures/100_100_cdi_power_calibrated_bh.pdf) · [FDR](sample_size_and_depth/figures/100_100_cdi_fdr_raw_bh.pdf) |
| 120 / 120 | [Power](sample_size_and_depth/figures/120_120_matched_power_calibrated_bh.pdf) · [FDR](sample_size_and_depth/figures/120_120_matched_fdr_raw_bh.pdf) | [Power](sample_size_and_depth/figures/120_120_cdi_power_calibrated_bh.pdf) · [FDR](sample_size_and_depth/figures/120_120_cdi_fdr_raw_bh.pdf) |
| 152 / 91 | [Power](sample_size_and_depth/figures/152_91_matched_power_calibrated_bh.pdf) · [FDR](sample_size_and_depth/figures/152_91_matched_fdr_raw_bh.pdf) | [Power](sample_size_and_depth/figures/152_91_cdi_power_calibrated_bh.pdf) · [FDR](sample_size_and_depth/figures/152_91_cdi_fdr_raw_bh.pdf) |

The power figures use matched-null p-value calibration followed by Benjamini–Hochberg (BH) adjustment at 0.05. Panel (a) shows rejection among designated taxa when detection changes but structural absence (SA) stays fixed. Panel (b) changes SA while matching standardized detection probabilities. Panel (c) changes relative abundance (RA) conditional on presence. In (d1) and (d2), SA increases in cases. Abundance when present decreases for five targets in (d1) and increases for the other five in (d2).

The FDR figures use BH on the original p-values across all 50 taxa. Panel (b) reports FDR for SACAT SA. In (d1) and (d2), each plotted value averages the false discovery proportion among the five targets of that direction and the same 40 null taxa, counting a replication with no discoveries in that subset as zero. ANCOM-BC2 discoveries also pass its sensitivity filter.

The [global-null Type I error table](sample_size_and_depth/type1_error.csv) reports SACAT's omnibus test, the joint tests of MaAsLin 3 and ZINQ, and the six abundance tests. Rates use raw p < 0.05 before BH and before the ANCOM-BC2 sensitivity filter. Each rate uses all 5,000 taxon tests per design, with unavailable tests counted as nonrejections. Monte Carlo standard errors are calculated across replications.

## Validation at 60, 80, and 120 samples per group

### Design

Each setting has 100 replications, 50 focal taxa, and ten affected taxa under
the alternatives. Sample sizes are 60, 80, and 120 per group, with target
median sequencing depth of 8,000 reads in both groups. Settings either omit
the covariate or include a standard-normal covariate generated independently
of group and standardized within each replication.

The experiments examine:

- abundance-driven detection changes while SA remains fixed;
- SA changes while expected detection rates remain matched between groups;
- SA-only and RA-only effects; and
- joint effects, with five reinforcing and five opposing taxa.

Additional RA effects of 0.30, 0.50, and 0.60 are evaluated at 80 samples
per group. Exact grids are in `data/*_design.csv`.

### Figures and results

| PDF in `figures/` | Contents |
| --- | --- |
| [mechanism_separation.pdf](figures/mechanism_separation.pdf) | Distinguishing abundance-driven detection changes from SA changes |
| [power.pdf](figures/power.pdf) | SA-only, RA-only, and joint-effect power |
| [fdr.pdf](figures/fdr.pdf) | False discovery rate (FDR) for the same comparisons |
| [type1_error.pdf](figures/type1_error.pdf) | Raw global-null Type I error and Monte Carlo intervals |

The mechanism, power, and FDR figures use 80 samples per group. Their first
page uses original p-values followed by Benjamini–Hochberg (BH) adjustment at
0.05; the second uses matched-null p-value calibration followed by BH.
Rows distinguish settings without and with a covariate.

SA panels compare SACAT SA with ZINQ and MaAsLin 3 prevalence tests. RA panels
use abundance tests. Joint panels use the package-native omnibus or joint
tests of SACAT, ZINQ, and MaAsLin 3, together with six abundance methods.
The six abundance methods use the original RA effect grid; SACAT, ZINQ, and
MaAsLin 3 also use the supplementary effects.

Power is the proportion of affected taxa detected; FDR is the mean false
discovery proportion across replications. Type I error is the mean proportion
of null taxa with raw p < 0.05, shown for all three sample sizes with intervals
of ±1.96 Monte Carlo standard errors.

### Files and code

- `code/`: simulation, summary, and plotting scripts.
- `data/`: raw p-values, component-specific truth, designs, and software versions.
- `tables/`: setting-level and replication-level results.
- `figures/`: the four PDFs above.

`tables/main_plot_data.csv` supplies the internal-validation panel of the
[main simulation figure](../MainFigures/README.md).

With `data.table`, `R.utils`, and `ggplot2` installed, regenerate the tables
and figures from this directory:

```sh
Rscript code/summarize_results.R
Rscript code/plot_results.R
```
