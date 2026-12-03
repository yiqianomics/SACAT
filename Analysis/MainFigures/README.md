# Main manuscript figures

[Simulation figures by sample size and sequencing depth](../SimulationInternalValidation/README.md)

## Real-data figures

In the combined figure, panels A and B show signal recovery in the spike-in
experiment as sequencing depth decreases. Panels C–F examine *Coprococcus*, *Enterococcus*,
and *Faecalibacterium* in the Schubert *Clostridioides difficile* infection
(CDI) cohort:

- C compares discoveries after BH adjustment. ANCOM-BC2 discoveries also
  pass its pseudocount sensitivity check.
- D shows SACAT's signed structural-absence (SA) and relative-abundance (RA) statistics.
- E places observed detection alongside model-estimated sources of zeros.
- F shows observed positive abundances and fitted abundance conditional on
  presence, standardized over the cohort's covariates.

The estimated SA and nondetection (ND) shares average posterior zero-source
probabilities from the fitted model allowing group and covariate effects over
all samples in each group.

Numerical inputs are in `data/real_data/`. The analyses are described under
[Schubert CDI](../RealDataAnalysis/cdi_schubert/README.md) and
[Rauer spike-in benchmark](../RealDataAnalysis/rauer_mock/README.md).
The separate spike-in figure also reads
`../RealDataAnalysis/rauer_mock/table/rauer_mock_null_results.csv`.
After rerunning those analyses, refresh these inputs from the completed
results and saved CDI fit:

```sh
Rscript Analysis/MainFigures/refresh_real_data_inputs.R
```

The exported CSVs contain the plotted zero-source shares, positive abundances,
fitted abundances, full method-result families, and spike-in recovery counts,
so generating the manuscript PDFs does not require a saved fit object.

## Generate the figures

Use R 4.1 or later, `ggplot2` 3.5 or later, `patchwork` 1.3 or later, and
`systemfonts`. From the repository root:

```sh
Rscript Analysis/MainFigures/make_real_data_figure.R
```

The output is [main_real_data_combined.pdf](figures/main_real_data_combined.pdf).

### Separate application figures

To save the spike-in experiment and CDI cohort as separate PDFs:

```sh
Rscript Analysis/MainFigures/make_real_data_figure.R --split
```

`figures/main_spike_in.pdf` shows recovery of the eight structural targets and
three abundance targets after BH adjustment in A–B. Panels C–D show the
fraction of all 11 taxa with raw p < 0.05, averaged over 111 balanced
partitions of the same 32 libraries.

`figures/main_cdi.pdf` contains the method comparison and component displays
for the three CDI taxa, labeled A–D.
