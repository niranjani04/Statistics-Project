# 05_treatment_effect.R ----------------------------------------------------
# Would the trial reach the same conclusion with fewer CGM days per child?
# Reference: linear regression of follow-up TIR (all valid days) on arm
# (TIR ~ arm; no baseline CGM is available, so no baseline adjustment).
# Then follow-up TIR from one window of k days, n_draws times per k, and from
# the first and the last k days. The mixed model predicts how much the CI
# widens; the prediction is compared with what the resampling shows.
# Input:  data/processed/analysis_set.rds, results/tables/variance_components.csv
# Input also: results/tables/published_check.csv (from 01_prepare_data.R)
# Output: results/tables/effect_full.csv, effect_by_k.csv, effect_draws.csv;
#         results/figures/effect_by_k.png

set  <- readRDS(file.path(config$dir_processed, "analysis_set.rds"))

# Check against the published result (Wadwa et al. 2023): follow-up TIR on all
# readings of all randomized children was 69.3% (SD 11.1) with closed loop
# and 55.9% (SD 12.6) with standard care. The analysis set keeps only valid
# days of children with enough of them, so small differences are expected.
check <- utils::read.csv(file.path(config$dir_tables, "published_check.csv"))
print(check)

full <- ancova_effect(full_biomarkers(set, config)$scalar[, "tir"], set$children, config)
save_table(full, "effect_full", config)
print(full)

draws <- do.call(rbind, lapply(config$effect_k_grid, function(k) {
  rbind(do.call(rbind, lapply(seq_len(config$n_draws), function(r)
          effect_with_k_days(set, k, "block", config))),
        effect_with_k_days(set, k, "first", config),
        effect_with_k_days(set, k, "last", config))
}))
save_table(draws, "effect_draws", config)

# Predicted SE: residual variance grows by the day-to-day variance of TIR
# times (1/k - 1/n_i), assuming days are independent.
vc <- utils::read.csv(file.path(config$dir_tables, "variance_components.csv"))
sw <- vc$sigma2_within[vc$group == "All (arm-adjusted)" & vc$biomarker == "tir"]
inv_n <- mean(1 / set$children$n_days)

blk <- draws[draws$scheme == "block", ]
summ <- do.call(rbind, lapply(split(blk, blk$k), function(d) {
  k <- d$k[1]
  data.frame(k = k,
             mean_estimate = mean(d$estimate),
             sd_estimate = stats::sd(d$estimate),
             mean_ci_width = mean(d$upper - d$lower),
             share_significant = mean(d$p < 0.05),
             share_within_margin = mean(abs(d$estimate - full$estimate) <= config$effect_margin),
             mean_se = mean(d$se),
             predicted_se = full$se * sqrt((full$sigma2_resid + sw * (1 / k - inv_n)) /
                                           full$sigma2_resid))
}))
pos <- draws[draws$scheme != "block", c("k", "scheme", "estimate", "lower", "upper")]
save_table(summ, "effect_by_k", config)
save_table(pos, "effect_first_last", config)
print(summ, digits = 3)
print(pos, digits = 3)

save_figure(function() {
  graphics::boxplot(estimate ~ k, data = blk, outline = FALSE,
                    xlab = "Days of follow-up CGM per child (k)",
                    ylab = "Effect on TIR, AID - standard care (pp)",
                    main = "Treatment effect estimated from k days",
                    ylim = range(c(blk$estimate, full$lower, full$upper)))
  graphics::abline(h = full$estimate, col = "firebrick")
  graphics::abline(h = c(full$lower, full$upper), col = "firebrick", lty = 2)
}, "effect_by_k", config)
