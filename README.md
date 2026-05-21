# Peanut allergy FMT — shotgun metagenomics analyses

R scripts accompanying the manuscript on fecal microbiota transplantation (FMT) for peanut allergy. This repository covers the human shotgun metagenomics (MGX) analyses described in the paper.

**Human cohort.** Patients with peanut allergy received FMT from healthy donors. Stool samples were collected at two time points (Baseline and Month 4) and subjected to whole-shotgun metagenomic sequencing. Patients were retrospectively classified as **Responders (R)** or **Non-Responders (NR)** based on clinical outcome. Taxonomic profiles were generated with MetaPhlAn.

## Repository layout

```
.
├── README.md                                    ← you are here
├── FA_FMT_MGX_analysis.R                        ← end-to-end analysis script
├── FMT samples ID 120224.xlsx                   ← sample metadata
└── FA_FMT_biobakery_merged_tables/
    ├── FA_FMT_metaphlan_taxonomic_profiles.tsv  ← MetaPhlAn4 taxonomic profiles
    └── FA_FMT_kneaddata_read_count_table.tsv    ← per-sample read counts (kneaddata)
```

## Required input files

The R script expects the following files relative to the working directory:

| File | Description |
| ---- | ----------- |
| `FA_FMT_biobakery_merged_tables/FA_FMT_metaphlan_taxonomic_profiles.tsv` | MetaPhlAn merged taxonomic profiles (all samples) |
| `FA_FMT_biobakery_merged_tables/FA_FMT_kneaddata_read_count_table.tsv` | kneaddata QC read counts |
| `FMT samples ID 120224.xlsx` | Sample metadata (host, patient ID, timepoint, response status) |

## Software environment

* **bioBakery** workflow ≥ 3.0 (MetaPhlAn4, kneaddata) — preprocessing only; outputs already included
* **R** ≥ 4.0 with the following CRAN/Bioconductor packages:

| Package | Source | Used for |
| ------- | ------ | -------- |
| Maaslin2 | Bioconductor | Multivariable feature-level association testing |
| ggplot2 | CRAN | Plotting |
| dplyr, tidyr, tibble, purrr | CRAN | Data manipulation |
| stringr | CRAN | String utilities |
| readxl | CRAN | Reading Excel metadata |

Install Bioconductor packages with:

```r
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
BiocManager::install("Maaslin2")
```

## Running the analysis

Set the working directory to the repository root and source the script:

```r
setwd("/path/to/FA_FMT_MGX_git")
source("FA_FMT_MGX_analysis.R")
```

Or from the shell:

```bash
Rscript FA_FMT_MGX_analysis.R
```

A fixed random seed (`set.seed(1)`) is used for reproducibility.

## Outputs

The script writes all outputs into the current working directory:

### Maaslin2 results — Responder vs Non-Responder (human only)

Four Maaslin2 runs comparing Responders to Non-Responders at each time point. Each subdirectory contains `all_results.tsv`, `significant_results.tsv`, Maaslin2 model fit files, and per-feature plots. The p-values from these runs also annotate the Bacteroides dot-plots below.

```
results_MAL2/
├── mgx_h_b_taxa/        ← Baseline, species-level
├── mgx_h_b_taxa_g_up/   ← Baseline, genus-level and above
├── mgx_h_4m_taxa/       ← 4-Month, species-level
└── mgx_h_4m_taxa_g_up/  ← 4-Month, genus-level and above
```

### Bacteroides species dot-plots (human only)

Jitter dot-plots of all *Bacteroides* species detected in human samples, coloured by response status, with Maaslin2 p-value annotations (Responder vs Non-Responder within each time point):

* `Bacteroides_Human_BASE.pdf` — Baseline time point
* `Bacteroides_Human_4M.pdf`  — 4-Month time point

## Citation

If you use this code, please cite the accompanying publication (reference to be added on acceptance).
