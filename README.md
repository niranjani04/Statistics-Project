# How many days of CGM are enough?

Statistics project on continuous glucose monitoring (CGM) data from a randomized trial in young children.

**Aim:** find how many days of continuous glucose monitoring (CGM) a young child with type 1 diabetes needs for common glucose biomarkers to be reliable, and whether automated insulin delivery (AID) changes the answer.

Biomarkers: mean glucose, coefficient of variation (CV), time in range 70-180 mg/dL, time above 250 mg/dL, time below 70 mg/dL, and the glucose distribution (19 quantiles, compared with the 2-Wasserstein distance). "Enough days" is judged four ways: test-retest ICC between two separate k-day windows, ranking agreement with held-out days, precision against held-out days, and whether the trial's treatment effect is recovered from k days.

## Data

CGM data from the PEDAP (Pediatric Artificial Pancreas) randomized trial (Wadwa et al., N Engl J Med 2023;388:991-1001, ClinicalTrials.gov NCT04796779). Full details are in [`data/README.md`](data/README.md).

- 102 children aged 2 to 5 with type 1 diabetes, randomized 2:1 to closed-loop AID (CLC, n = 68) or standard care (SC, n = 34).
- Dexcom G6 readings every 5 minutes (2,367,655 readings), follow-up only: from day 4 after randomization to the 13-week visit. No baseline CGM is included, so the treatment effect is not baseline-adjusted.
- Files in `data/raw/`: `pedap_cgm_rct.parquet` (readings), `pedap_participants.csv` (arm and dates per child), `manifest.json` (how these files were built from the trial's public files: follow-up window, duplicate timestamps, sensor HIGH coded 401 and LOW coded 39 mg/dL, and checksums of the source files). The trial data are public from the Jaeb Center for Health Research (see [`data/README.md`](data/README.md)).
- Check: follow-up time in range on all readings is 69.4% (CLC) and 56.0% (SC), matching the published 69.3% and 55.9% (`results/tables/published_check.csv`).

## Requirements

- R 4.6.2 (recorded in `renv.lock`).
- Packages at the exact versions in `renv.lock`, installed by `setup.R` through renv. The analysis itself uses `lme4` (mixed models) and `nanoparquet` (reading the CGM file); the rest of the lock file is their dependencies plus `knitr`/`rmarkdown` for the notebook.

## Reproduce the results

From the project root (or open `Statistics-Project.Rproj` in RStudio):

```bash
Rscript setup.R     # once: installs the package versions in renv.lock
Rscript run_all.R   # runs analysis/01 to 07 in order
```

- A full run takes about 40 minutes, most of it the bootstrap in `06_bootstrap.R`. For a quick check, lower `n_draws` and `n_bootstrap` in `config.R`.
- Tables are written to `results/tables/` (CSV) and figures to `results/figures/` (PNG). `results/session_info.txt` records the R and package versions of the run.
- Every setting is in `config.R`: data files and columns, the valid-day rule (70% of 288 readings), the minimum of 56 valid days per child, the k grid, number of draws and bootstrap resamples, targets, and the random seed (2026). Every random step uses that seed, so reruns give the same numbers. The main analysis always uses consecutive-day windows; scattered days run as a built-in sensitivity check.
- Setting `raw_file = NULL` in `config.R` runs the same pipeline on simulated CGM data, to check the code without the trial data.

## Steps and outputs

| Step | What it does | Outputs (report item) |
|---|---|---|
| `01_prepare_data.R` | Cleans readings, summarises each child-day, keeps valid days of children with at least 56 valid days | `cohort_flow.csv` (Table 1a), `published_check.csv` |
| `02_descriptives.R` | Cohort by arm; weekly time in range | `cohort_by_arm.csv` (Table 1b), `drift_by_week.csv`, `tir_by_week.png`, `valid_days.png` |
| `03_variance_components.R` | Mixed model of daily values, one-day ICC, Spearman-Brown prediction | `variance_components.csv`, `spearman_brown.csv` |
| `04_reliability.R` | Two-window ICC, agreement with held-out and overlapping references, by arm, days needed (k*) | `reliability_block.csv`, `reliability_scattered.csv`, `reliability_by_arm.csv`, `k_star.csv` (Tables 2 and 3), `icc_curves.png` (Figure 2), `overlap_vs_heldout.png` (Figure 3) |
| `05_treatment_effect.R` | AID effect on time in range recomputed from k days per child | `effect_full.csv`, `effect_draws.csv`, `effect_by_k.csv` (Table 4), `effect_first_last.csv`, `effect_by_k.png` (Figure 4) |
| `06_bootstrap.R` | Bootstrap over children (within arm) for intervals on the ICC and k* | `bootstrap_icc.csv`, `bootstrap_k_star.csv` |
| `07_sensitivity.R` | k* with 50% or 80% wear, ICC targets 0.70 and 0.90, logit TIR and log mean glucose | `sensitivity_k_star.csv` (Table 5) |

Every biomarker for a set of days is computed from all readings of those days pooled, not by averaging daily values.

## Repository layout

```
.
├── README.md            this file
├── config.R             all settings, including the seed
├── setup.R              installs packages from renv.lock
├── run_all.R            runs every step in order
├── renv.lock            exact R and package versions
├── R/
│   └── functions.R      every function the analysis uses
├── analysis/            steps 01 to 07, run in order by run_all.R
├── data/
│   ├── README.md        source and description of the dataset
│   ├── raw/             trial data files (never edited)
│   └── processed/       made by 01_prepare_data.R (regenerated)
├── notebooks/
│   └── analysis.Rmd     step-by-step walk-through with outputs inline
└── results/
    ├── tables/          made by run_all.R (regenerated)
    └── figures/         made by run_all.R (regenerated)
```

## Data attribution

The source of the data is the PEDAP Study Group, but the analyses, content and conclusions presented herein are solely the responsibility of the author and have not been reviewed or approved by the PEDAP Study Group.

## AI use disclosure

I used an AI assistant (Claude, Anthropic) during this project to help draft and debug the R code, explain statistical methods, and edit the wording and formatting of the report. I reviewed, ran, and checked all code and results, and I take full responsibility for the content of this repository and the report.
