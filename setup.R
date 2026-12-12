# setup.R ------------------------------------------------------------------
# Install the exact package versions this project uses. Run once, from the
# project root, before run_all.R:
#
#   Rscript setup.R
#
# If renv.lock exists, renv installs the versions recorded in it.
# If it does not exist yet (first time only), renv creates it from the
# packages the code uses; commit the new renv.lock afterwards.

if (!requireNamespace("renv", quietly = TRUE)) {
  install.packages("renv", repos = "https://cloud.r-project.org")
}

if (file.exists("renv.lock")) {
  renv::restore(prompt = FALSE)
} else {
  renv::init(bare = TRUE, restart = FALSE)
  base <- rownames(utils::installed.packages(priority = "base"))
  pkgs <- setdiff(unique(renv::dependencies(quiet = TRUE)$Package), base)
  renv::install(pkgs, prompt = FALSE)
  renv::snapshot(prompt = FALSE)
  message("Created renv.lock. Commit it so others get the same versions.")
}
