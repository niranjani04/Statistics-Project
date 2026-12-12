# 03_variance_components.R -------------------------------------------------
# Textbook model (the baseline): split daily biomarker values into
# between-child and day-to-day variance with a mixed model, get the one-day
# ICC, and project the ICC of a k-day average with Spearman-Brown.
# Fitted overall (adjusting for arm) and within each arm.
# Input:  data/processed/analysis_set.rds
# Output: results/tables/variance_components.csv,
#         results/tables/spearman_brown.csv

set   <- readRDS(file.path(config$dir_processed, "analysis_set.rds"))
daily <- daily_biomarkers(set, config)
biomarkers <- c("mean_glucose", "cv", "tir", "tar250", "tbr70")

vc <- do.call(rbind, lapply(biomarkers, function(b)
  cbind(group = "All (arm-adjusted)", variance_components(daily, b))))
for (a in levels(daily$arm)) {
  vc <- rbind(vc, do.call(rbind, lapply(biomarkers, function(b)
    cbind(group = a, variance_components(daily[daily$arm == a, ], b, by_arm = TRUE)))))
}
vc$k_star_sb <- ceiling(config$icc_target * (1 - vc$icc_1day) /
                        ((1 - config$icc_target) * vc$icc_1day))
save_table(vc, "variance_components", config)
print(vc, digits = 3)

sb <- do.call(rbind, lapply(seq_len(nrow(vc)), function(i)
  data.frame(group = vc$group[i], biomarker = vc$biomarker[i], k = config$k_grid,
             icc_sb = spearman_brown(vc$icc_1day[i], config$k_grid))))
save_table(sb, "spearman_brown", config)
