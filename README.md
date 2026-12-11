# Lean body mass equations and propofol TCI: analysis code

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25090347.svg)](https://doi.org/10.5281/zenodo.25090347)

Code for the manuscript:

> **Does the lean body mass equation matter? A comparative evaluation of the Schnider and Eleveld propofol models against measured arterial concentrations.**
> Manuscript under review; the full reference will be added on publication.

**Code author:** Antonio Romanelli ([ORCID 0000-0002-6895-6485](https://orcid.org/0000-0002-6895-6485)), Department of Anesthesia and Intensive Care, AOU "San Giovanni di Dio e Ruggi d'Aragona", Salerno, Italy.

**Archived version:** Zenodo, doi: [10.5281/zenodo.25090348](https://doi.org/10.5281/zenodo.25090348) (v1.0.0, the exact code used for the manuscript). The DOI [10.5281/zenodo.25090347](https://doi.org/10.5281/zenodo.25090347) always resolves to the latest version.

The full pipeline goes from the public Open TCI source files to every table and figure in the
manuscript and the supplementary material. It is checked with SHA-256 checksums at each data step,
and package versions are pinned.

## Pipeline

| Step | Script | Output |
|---|---|---|
| 1. Check the raw Open TCI files | `data/SHA256SUMS_raw.txt` | — |
| 2. Build the analysis dataset (5 LBM/FFM equations; Schnider and Eleveld Cp/Ce predictions from the actual dosing histories) | `python/unisci_dataset.py` (uses `python/modelli.py`) | `data/derived/*.csv` |
| 3. Check the analysis dataset | `data/SHA256SUMS_derived.txt` | — |
| 4. Additional simulations (re-centred Schnider covariate; effect-site TCI scenario, real and virtual subjects) | `python/simulazioni_aggiuntive.py` | `output/sim/*.csv` |
| 5. Statistical analysis | `R/run_all.R` → `R/01_…` to `R/12_…` | `output/tables`, `output/figures`, `output/manuscript_figures` |

## How to reproduce

Requirements: [uv](https://docs.astral.sh/uv/) (it installs Python and the pinned packages from `uv.lock`), R ≥ 4.4 with the packages listed below, and `shasum`, which comes with macOS and Linux.

1. Download the 11 propofol arterial datasets from [opentci.org](https://opentci.org) and place them in `data/raw/` as described in [`data/README.md`](data/README.md).
2. Run, from the repository root:

```bash
./run_all.sh
```

The script stops at the first problem: a missing or altered source file, a dataset that does not match its checksum, missing simulations, or an R error. A full run takes a few minutes. `output/sessionInfo.txt` records the R environment that was used.

### Mapping to the manuscript

| Manuscript item | Produced by |
|---|---|
| Figures 1–3, S9 | `R/11_manuscript_figures.R` |
| Figures S1–S8 | `R/12_supplementary_figures.R` |
| Descriptive tables | `R/02_descriptive.R` |
| Varvel metrics (MDPE, MDAPE, wobble, divergence) | `R/03_varvel_metrics.R` |
| Friedman / Wilcoxon–Hodges–Lehmann / Cochran Q–McNemar | `R/04_primary_tests.R` |
| Mixed-effects models, equation × BMI interaction | `R/05_mixed_models.R` |
| Equivalence (TOST, ±5 MDAPE points) | `R/06_equivalence.R` |
| Sensitivity analyses | `R/07_sensitivity.R` |
| BIS / Emax secondary analysis | `R/09_emax_bis.R` |
| Simulated TCI scenario | `R/10_tci_simulation.R` |

Shared constants (reference equations, Varvel limits, equivalence margin, PD parameters, random seed `20261111`) and helper functions are in `R/00_setup.R`. Code comments are in Italian; variable names follow the Italian column names of the dataset (`SOGGETTO` = subject, `PESO` = weight, `ALTEZZA` = height, `SESSO` = sex, `ETA` = age, `DOSI` = doses, `CONCENTRAZIONI` = concentrations).

## Software versions used

Python 3.14 with numpy 2.4.4, pandas 3.0.2, scipy 1.17.1 and openpyxl 3.1.5, pinned in `uv.lock`.

R 4.6.0 (aarch64-apple-darwin):

| Package | Version |
|---|---|
| dplyr | 1.2.1 |
| tidyr | 1.3.2 |
| readr | 2.2.0 |
| purrr | 1.2.2 |
| stringr | 1.6.0 |
| forcats | 1.0.1 |
| ggplot2 | 4.0.3 |
| patchwork | 1.3.2 |
| scales | 1.4.0 |
| lme4 | 2.0.1 |
| emmeans | 2.0.3 |
| writexl | 2.0.1 |
| ragg | 1.5.2 |
| tibble | 3.3.1 |

## Data

The source data are the de-identified datasets of the Open TCI initiative. They are **not redistributed** in this repository. Please cite the original publications of each dataset, which are listed in `data/README.md`.

## Licence

Code: MIT licence (see `LICENSE`). The Open TCI data remain under the terms of their providers.
