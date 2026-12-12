# config.R -----------------------------------------------------------------
# Analysis configuration.
# All parameters that affect the results are set in
# this file. Running run_all.R with these values reproduces the results
# reported in the paper. To test alternative settings, edit the values
# here; the analysis scripts do not need to be changed. One exception:
# window_scheme is fixed inside the scripts (see its note below).
#
# Question: how many days of CGM are needed for reliable glucose biomarkers
# in young children with type 1 diabetes, and does automated insulin
# delivery (AID) change the answer? Data: PEDAP randomized trial.

config <- list(
  # Random seed used for every random step (resampling, splits, bootstrap).
  seed = 2026,

  # Raw data files inside data/raw/. The CGM file is .parquet or .csv; the
  # participant file gives each child's arm. Set raw_file to NULL to run the
  # whole pipeline on simulated CGM data, which only checks the code.
  raw_file          = "pedap_cgm_rct.parquet",
  participants_file = "pedap_participants.csv",

  # Column names in the raw files.
  id_col     = "PtID",
  time_col   = "DeviceDtTm",  # local device time
  value_col  = "GlucoseMgDl", # sensor HIGH = 401, LOW = 39 (trial SAP)
  arm_col    = "TrtGroup",
  arm_levels = c("SC", "CLC"),  # standard care (reference), closed loop (AID)
  # The data file holds only the follow-up window (from day 4 after
  # randomization to the 13-week visit), so there is no baseline CGM. The
  # treatment-effect model in 05_treatment_effect.R is therefore TIR ~ arm,
  # without adjustment for baseline TIR.

  # Sensor and day definition.
  readings_per_day = 288,     # Dexcom G6: one reading every 5 minutes
  min_wear         = 0.70,    # valid day: at least 70% of readings
  min_valid_days   = 56,      # child kept if follow-up has this many valid days
  glucose_bins     = 39:401,  # Dexcom G6 range plus LOW (39) and HIGH (401)

  # Biomarker thresholds (mg/dL).
  range_low   = 70,           # time in range 70-180
  range_high  = 180,
  hyper_high  = 250,          # hyperglycemia burden: time above 250
  hypo_low    = 70,           # time below range
  quantile_p  = seq(0.05, 0.95, by = 0.05),  # grid for the quantile function

  # Reliability analysis.
  k_grid        = c(1, 2, 3, 5, 7, 10, 14, 21, 28, 35, 42),  # days per window
  n_draws       = 200,        # random windows per k
  window_scheme = "block",    # main analysis: k consecutive valid days
  # Scripts 04, 06 and 07 set scheme = "block" directly, so changing this
  # value has no effect. 04_reliability.R also runs k randomly scattered
  # valid days ("scattered") as a sensitivity analysis.

  # Definitions of "enough days" (main thresholds).
  icc_target      = 0.80,
  spearman_target = 0.90,

  # Treatment effect with fewer days.
  effect_k_grid = c(3, 7, 14, 28, 42),
  effect_margin = 2,          # percentage points of TIR

  # Uncertainty: bootstrap over children.
  n_bootstrap       = 500,
  n_draws_bootstrap = 10,     # windows per k inside each bootstrap resample
  ci_level          = 0.95,

  # Folders (relative to the project root).
  dir_raw       = file.path("data", "raw"),
  dir_processed = file.path("data", "processed"),
  dir_figures   = file.path("results", "figures"),
  dir_tables    = file.path("results", "tables")
)
