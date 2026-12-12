# 04_reliability.R ---------------------------------------------------------
# Direct reliability of k-day biomarkers, from the data rather than a model.
#  - Test-retest ICC between two separate windows of k days per child.
#  - Agreement of a k-day window with the held-out remaining days, and with
#    all days including the window (the usual overlapping reference).
# Main scheme: k consecutive valid days. Sensitivity: k scattered days.
# Also by arm. Then the smallest k meeting each target (k*).
# Input:  data/processed/analysis_set.rds, results/tables/spearman_brown.csv
# Output: results/tables/reliability_<scheme>.csv, reliability_by_arm.csv,
#         k_star.csv; results/figures/icc_curves.png, overlap_vs_heldout.png

set <- readRDS(file.path(config$dir_processed, "analysis_set.rds"))

main <- reliability_curves(set, config, scheme = "block")
save_table(main, "reliability_block", config)
scat <- reliability_curves(set, config, scheme = "scattered",
                           n_draws = max(20, config$n_draws %/% 4))
save_table(scat, "reliability_scattered", config)

by_arm <- do.call(rbind, lapply(levels(set$children$arm), function(a) {
  r <- reliability_curves(set, config, scheme = "block",
                          children = set$children[set$children$arm == a, ],
                          agreement = TRUE)
  if (is.null(r)) NULL else cbind(arm = a, r)
}))
save_table(by_arm, "reliability_by_arm", config)

# k*: smallest k reaching each target.
precision_target <- c(mean_glucose = 5, cv = 10, tir = 5, tar250 = 3, tbr70 = 1,
                      distribution = 10)
ks <- function(res, label) {
  do.call(rbind, lapply(names(precision_target), function(b) {
    r <- function(m) res[res$measure == m & res$biomarker == b, ]
    icc <- r("icc"); sp <- r("spearman_heldout"); er <- r("abs_error_heldout")
    data.frame(analysis = label, biomarker = b,
               k_icc = k_star(icc$k, icc$value, config$icc_target),
               k_spearman = if (nrow(sp)) k_star(sp$k, sp$value, config$spearman_target) else NA,
               k_precision = k_star(er$k, er$value, precision_target[[b]], FALSE))
  }))
}
kstar <- rbind(ks(main, "block"), ks(scat, "scattered"),
               do.call(rbind, lapply(unique(by_arm$arm), function(a)
                 ks(by_arm[by_arm$arm == a, ], paste("block,", a)))))
save_table(kstar, "k_star", config)
print(kstar)

sb <- utils::read.csv(file.path(config$dir_tables, "spearman_brown.csv"))
labels <- c(mean_glucose = "Mean glucose", cv = "CV", tir = "Time in range",
            tar250 = "Time > 250", tbr70 = "Time < 70", distribution = "Distribution")

save_figure(function() {
  graphics::par(mfrow = c(2, 3), mar = c(4, 4, 2.5, 1))
  for (b in names(labels)) {
    m <- main[main$measure == "icc" & main$biomarker == b, ]
    s <- scat[scat$measure == "icc" & scat$biomarker == b, ]
    graphics::plot(m$k, m$value, type = "b", pch = 19, ylim = c(0, 1),
                   xlab = "Days (k)", ylab = "ICC of k-day value", main = labels[[b]])
    graphics::lines(s$k, s$value, type = "b", pch = 1, lty = 2)
    p <- sb[sb$group == "All (arm-adjusted)" & sb$biomarker == b, ]
    if (nrow(p)) graphics::lines(p$k, p$icc_sb, col = "firebrick")
    graphics::abline(h = config$icc_target, lty = 3, col = "grey50")
  }
  graphics::legend("bottomright", c("Consecutive days", "Scattered days", "Spearman-Brown"),
                   pch = c(19, 1, NA), lty = c(1, 2, 1),
                   col = c("black", "black", "firebrick"), bty = "n", cex = 0.8)
}, "icc_curves", config, width = 10, height = 6.5)

save_figure(function() {
  graphics::par(mfrow = c(1, 2))
  for (b in c("tir", "cv")) {
    h <- main[main$measure == "spearman_heldout" & main$biomarker == b, ]
    o <- main[main$measure == "spearman_overlap" & main$biomarker == b, ]
    graphics::plot(o$k, o$value, type = "b", pch = 19, ylim = c(0, 1),
                   xlab = "Days (k)", ylab = "Spearman correlation with reference",
                   main = labels[[b]], col = "grey50")
    graphics::lines(h$k, h$value, type = "b", pch = 19)
    graphics::legend("bottomright", c("Reference includes window", "Held-out reference"),
                     col = c("grey50", "black"), pch = 19, bty = "n", cex = 0.8)
  }
}, "overlap_vs_heldout", config, width = 9, height = 4.5)
