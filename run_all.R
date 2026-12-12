# run_all.R ----------------------------------------------------------------
# Reproduce every result in the report with one command, from the project root:
#
#   Rscript run_all.R
#
# Steps run in order; each reads the previous step's output from disk.

source("config.R")
source(file.path("R", "functions.R"))

for (d in c(config$dir_processed, config$dir_figures, config$dir_tables)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

steps <- sort(list.files("analysis", pattern = "^[0-9]+_.*\\.R$", full.names = TRUE))
for (step in steps) {
  message("\n== Running ", step, " ==")
  set.seed(config$seed)
  source(step, local = new.env())
}

# Record the exact R and package versions used for this run.
writeLines(utils::capture.output(utils::sessionInfo()),
           file.path("results", "session_info.txt"))
message("\nDone. Outputs are in results/. Session info: results/session_info.txt")
