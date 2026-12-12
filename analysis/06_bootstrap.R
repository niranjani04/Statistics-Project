# 06_bootstrap.R -----------------------------------------------------------
# Uncertainty from which children happened to be in the trial: resample
# children within arm (n_bootstrap times), redo the test-retest ICC curves,
# and get percentile intervals for the ICC at each k and for k*.
# This is the slowest step; lower n_bootstrap in config.R for a quick run.
# Input:  data/processed/analysis_set.rds, results/tables/reliability_block.csv
# Output: results/tables/bootstrap_icc.csv, bootstrap_k_star.csv

set  <- readRDS(file.path(config$dir_processed, "analysis_set.rds"))
main <- utils::read.csv(file.path(config$dir_tables, "reliability_block.csv"))

boot <- do.call(rbind, lapply(seq_len(config$n_bootstrap), function(b) {
  ch <- resample_children(set$children)
  r  <- reliability_curves(set, config, scheme = "block",
                           n_draws = config$n_draws_bootstrap,
                           children = ch, agreement = FALSE)
  cbind(replicate = b, r[, c("k", "biomarker", "value")])
}))

ci <- do.call(rbind, lapply(split(boot, list(boot$biomarker, boot$k), drop = TRUE),
  function(d) {
    est <- main$value[main$measure == "icc" & main$biomarker == d$biomarker[1] &
                      main$k == d$k[1]]
    ci <- percentile_ci(d$value, config)
    data.frame(biomarker = d$biomarker[1], k = d$k[1], icc = est,
               lower = ci[1], upper = ci[2])
  }))
ci <- ci[order(ci$biomarker, ci$k), ]
save_table(ci, "bootstrap_icc", config)

ks <- do.call(rbind, lapply(split(boot, list(boot$biomarker, boot$replicate), drop = TRUE),
  function(d) data.frame(biomarker = d$biomarker[1],
                         k_star = k_star(d$k, d$value, config$icc_target))))
ks_ci <- do.call(rbind, lapply(split(ks, ks$biomarker), function(d) {
  ci <- percentile_ci(d$k_star, config)
  data.frame(biomarker = d$biomarker[1], lower = ci[1], upper = ci[2],
             share_never_reached = mean(is.na(d$k_star)))
}))
save_table(ks_ci, "bootstrap_k_star", config)
print(ks_ci)
