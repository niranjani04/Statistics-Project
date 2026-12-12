# Data

The analysis files are included in `raw/`, so the analysis runs without any download. They were built from the PEDAP trial data published by the Jaeb Center for Health Research, whose data use terms (attribution, no warranty) apply to anyone using them.

| Folder | What goes here | In git? |
|---|---|---|
| `raw/` | The analysis files below. Never edit them by hand. | Yes |
| `processed/` | Files made by `analysis/01_prepare_data.R`. | No, they are regenerated |

## Dataset

- **Name:** PEDAP trial CGM data (`pedap_wadwa_rct`, version `pedap_v2`, see `raw/manifest.json`)
- **Trial:** Wadwa RP et al. Trial of hybrid closed-loop control in young children with type 1 diabetes. N Engl J Med 2023;388:991-1001. doi:10.1056/NEJMoa2210834. ClinicalTrials.gov NCT04796779.
- **Content:** 102 children aged 2 to 5, randomized 2:1 to closed-loop insulin delivery (CLC, n = 68) or standard care (SC, n = 34). Dexcom G6 readings every 5 minutes during follow-up only: from the 4th day after randomization to the 13-week visit. No baseline CGM is included.
- **Source:** Jaeb Center for Health Research public datasets, "PEDAP Trial of Control-IQ Technology in Young Children in Type 1 Diabetes": https://public.jaeb.org/dataset/599. The analysis files were built from `PEDAPDexcomClarityCGM.txt`, `PEDAPVisitInfo.txt` and `PtRoster.txt`; `raw/manifest.json` gives the steps and the SHA-256 checksums of these source files.

| File in `raw/` | What it holds |
|---|---|
| `pedap_cgm_rct.parquet` | 2,367,655 readings: `PtID`, `DeviceDtTm` (local device time), `GlucoseMgDl` (sensor HIGH coded 401, LOW coded 39, as in the trial's analysis plan), raw value, event type, receiver |
| `pedap_participants.csv` | One row per child: arm (`TrtGroup`), age at enrolment, randomization and follow-up dates, status |
| `manifest.json` | How the analysis files were built from the trial's public files (follow-up window, duplicates, HIGH/LOW coding) |

**Check:** follow-up time in range on all readings is 69.4% (SD 11.1) for CLC and 56.0% (SD 12.6) for SC, matching the published 69.3% (11.1) and 55.9% (12.6). `01_prepare_data.R` recomputes this in `results/tables/published_check.csv`.

Setting `raw_file = NULL` in `config.R` runs the whole pipeline on simulated CGM data, to check the code without the trial data.

## Attribution

The source of the data is the PEDAP Study Group, but the analyses, content and conclusions presented herein are solely the responsibility of the author and have not been reviewed or approved by the PEDAP Study Group.
