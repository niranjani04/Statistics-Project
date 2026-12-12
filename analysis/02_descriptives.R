# 02_descriptives.R --------------------------------------------------------
# Describe the cohort by arm, and how glucose moves over follow-up (drift
# matters because "more days" can also mean "different days").
# Input:  data/processed/analysis_set.rds
# Output: results/tables/cohort_by_arm.csv, results/tables/drift_by_week.csv,
#         results/figures/tir_by_week.png, results/figures/valid_days.png

set  <- readRDS(file.path(config$dir_processed, "analysis_set.rds"))
full <- full_biomarkers(set, config)$scalar
ch   <- set$children

describe <- function(x) sprintf("%.1f (%.1f)", mean(x, na.rm = TRUE), stats::sd(x, na.rm = TRUE))
vars <- c("n_days", if (any(!is.na(ch$baseline_tir))) "baseline_tir", colnames(full))
tab <- data.frame(variable = c("Children", vars))
for (a in levels(ch$arm)) {
  i <- ch$arm == a
  vals <- cbind(ch[i, c("n_days", "baseline_tir")], full[i, , drop = FALSE])
  tab[[a]] <- c(sum(i), vapply(vars, function(v) describe(vals[[v]]), ""))
}
save_table(tab, "cohort_by_arm", config)
print(tab)

# Weekly TIR by arm (pooled readings per child-week, then averaged).
days <- set$days
days$week <- (days$day_index - 1) %/% 7 + 1
wk <- rowsum(days[, c("n", "n_in")], paste(days$id, days$week))
wk_id <- do.call(rbind, strsplit(rownames(wk), " "))
weekly <- data.frame(id = wk_id[, 1], week = as.integer(wk_id[, 2]),
                     tir = 100 * wk[, "n_in"] / wk[, "n"])
weekly$arm <- ch$arm[match(weekly$id, ch$id)]
drift <- stats::aggregate(tir ~ arm + week, data = weekly, FUN = mean)
save_table(drift, "drift_by_week", config)

save_figure(function() {
  cols <- c("grey40", "steelblue")
  graphics::plot(NA, xlim = range(drift$week), ylim = range(drift$tir) + c(-5, 5),
                 xlab = "Week of follow-up", ylab = "Mean time in range 70-180 (%)",
                 main = "Time in range over follow-up, by arm")
  for (j in seq_along(levels(ch$arm))) {
    s <- drift[drift$arm == levels(ch$arm)[j], ]
    graphics::lines(s$week, s$tir, type = "b", pch = 19, col = cols[j])
  }
  graphics::legend("bottomright", levels(ch$arm), col = cols, pch = 19, bty = "n")
}, "tir_by_week", config)

save_figure(function() {
  graphics::hist(ch$n_days, breaks = 20, main = "Valid follow-up days per child",
                 xlab = "Valid days")
  graphics::abline(v = 2 * max(config$k_grid), lty = 2)
}, "valid_days", config)
