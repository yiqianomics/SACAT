# Main manuscript figures

## Simulation figures

- [Robustness to model misspecification](../SimulationMisspecification/figures/medium_none_power_calibrated_bh.pdf) · [All results](../SimulationMisspecification/README.md)
- [Internal validation with CDI sample sizes and depths](figures/152_91_cdi_power_calibrated_bh.pdf) · [All results](../SimulationInternalValidation/README.md)

## Real-data figures

[The spike-in figure](figures/main_spike_in.pdf) shows recovery of the eight structural
targets and three abundance targets after BH adjustment in panels A–B. Panels C–D show
the fraction of all 11 taxa with raw p < 0.05, averaged over 111 balanced
partitions of the same 32 libraries.

[The CDI figure](figures/main_cdi.pdf) examines *Coprococcus*, *Enterococcus*,
and *Faecalibacterium* in the Schubert *Clostridioides difficile* infection
(CDI) cohort:

- A compares discoveries after BH adjustment. ANCOM-BC2 discoveries also
  pass its pseudocount sensitivity check.
- B shows SACAT's signed structural-absence (SA) and relative-abundance (RA) statistics.
- C places observed detection alongside model-estimated sources of zeros.
- D shows observed positive abundances and fitted abundance conditional on
  presence, standardized over the cohort's covariates.

The estimated SA and nondetection (ND) shares average posterior zero-source
probabilities from the fitted model allowing group and covariate effects over
all samples in each group.

Numerical inputs are in `data/real_data/`. The analyses are described under
[Schubert CDI](../RealDataAnalysis/cdi_schubert/README.md) and
[Rauer spike-in benchmark](../RealDataAnalysis/rauer_mock/README.md).
The spike-in figure also reads
`../RealDataAnalysis/rauer_mock/table/rauer_mock_null_results.csv`.
After rerunning those analyses, refresh these inputs from the completed
results and saved CDI fit:

```sh
Rscript Analysis/MainFigures/refresh_real_data_inputs.R
```

The exported CSVs contain the plotted zero-source shares, positive abundances,
fitted abundances, full method-result families, and spike-in recovery counts,
so generating the manuscript PDFs does not require a saved fit object.

## Generate the real-data figures

Use R 4.1 or later, `ggplot2` 3.5 or later, `patchwork` 1.3 or later, and
`systemfonts`. From the repository root:

```sh
Rscript Analysis/MainFigures/make_real_data_figure.R --split
```
