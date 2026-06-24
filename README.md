# PrEP Pharmacokinetic Modeling — DBS Snapshots

This provides code for the manuscript *"Dried Blood Spot Measurements as an Indicator of HIV
PrEP Adherence and Protection among MSM in HPTN 067."*

The pipeline simulates tenofovir-diphosphate (TFV-DP) concentrations in dried blood spots
(DBS), PBMC, and plasma from electronically monitored dosing data, calibrates the PK models
against published reference data, and produces the figures and tables in the manuscript main
text and supplement.

This analysis is replicable from the public input data and the code in this repository.

## Data

The two inputs are HPTN 067 clinical files: (1) PK concentrations and (2) the dosing /
sexual-activity diary, both as CSV. They are **not yet public but will be released soon via
Harvard Dataverse.** Once available, download them from Harvard Dataverse and place them under
`HPTN067/Data/`. The pipeline reads only these two files as input.

## Requirements

R (≥ 4.1). Install the required packages:

```r
install.packages(c(
  "deSolve", "data.table", "tidyverse", "zoo",
  "ggh4x", "ggrepel", "ggtext", "patchwork",
  "flextable", "officer", "metafor", "viridis", "gridExtra", "knitr"
))
```

## Reproduction

Run everything from the repository root.

1. **Prepare inputs** — convert the Harvard Dataverse CSVs into the long event format the
   pipeline uses:
   ```bash
   Rscript R/clean_hptn067.R bangkok
   Rscript R/clean_hptn067.R harlem
   ```
2. **Simulate** — generate the single-dose PK profiles, then the per-individual multi-dose
   simulation for each location (`bangkok`, `harlem`) and specimen (`dbs`, `pbmc`):
   ```bash
   Rscript HPTN067/param.hptn067.dbs.R
   Rscript HPTN067/param.hptn067.pbmc.R
   Rscript HPTN067/run.hptn067.R bangkok dbs
   Rscript HPTN067/run.hptn067.R bangkok pbmc
   Rscript HPTN067/run.hptn067.R harlem  dbs
   Rscript HPTN067/run.hptn067.R harlem  pbmc
   ```
3. **Calibrate and analyze** — derive the model scaling and summarize the results:
   ```bash
   Rscript calibration/Anderson_DBS/run.multi.andersons.R
   Rscript calibration/STRAND_PBMC/run.multi.strand.R
   Rscript HPTN067/analysis.hptn067.bangkok.R
   Rscript HPTN067/analysis.hptn067.harlem.R
   ```
4. **Figures and tables** — generate the figures, then knit the manuscript documents:
   ```bash
   Rscript figures/plot.hptn067.bangkok.R
   Rscript figures/plot.hptn067.harlem.R
   ```
   then knit `DBS_snapshots_main_v2.Rmd` and `DBS_snapshots_suppl_v2.Rmd`, which render the
   manuscript figures and tables.

## Note on reproducibility

The model uses Monte-Carlo sampling of PK parameters. **PBMC concentrations have high
inter-individual variability**, so PBMC-derived outputs can shift by a few percent across
machines or R versions, and values near classification thresholds may move between categories.
Medians and the overall conclusions are stable; DBS and adherence results are robust. Please
interpret small PBMC differences with this in mind.

## Repository layout

| Path | Contents |
|---|---|
| `R/` | Shared PK model and utilities; `clean_hptn067.R` prepares the inputs |
| `HPTN067/` | Per-individual simulation (`run.hptn067.R`) and analysis |
| `calibration/` | Model calibration against Anderson et al. (DBS) and STRAND (PBMC) |
| `figures/` | Figure-generation scripts |
| `DBS_snapshots_main_v2.Rmd`, `DBS_snapshots_suppl_v2.Rmd` | Manuscript main text and supplement |

