# 07_sensitivity.R ---------------------------------------------------------
# How do the answers change if key assumptions change?
#  1. Valid-day rule: 50% or 80% wear instead of 70%.
#  2. Reliability target: ICC 0.70 or 0.90 instead of 0.80.
#  3. Scale: ICC of logit(TIR) and log(mean glucose) instead of raw values.
# Uses consecutive-day windows and fewer draws than the main analysis.
# Input:  data/processed/day_data.rds, results/tables/reliability_block.csv
# Output: results/tables/sensitivity_k_star.csv

day_data <- readRDS(file.path(config$dir_processed, "day_data.rds"))
main     <- utils::read.csv(file.path(config$dir_tables, "reliability_block.csv"))
n_draws  <- max(20, config$n_draws %/% 4)
biomarkers <- c("mean_glucose", "cv", "tir", "tar250", "tbr70", "distribution")

k_for <- function(res, target) vapply(biomarkers, function(b) {
  r <- res[res$measure == "icc" & res$biomarker == b, ]
  k_star(r$k, r$value, target)
}, numeric(1))

rows <- list()
add <- function(change, res, target, n_children) {
  rows[[length(rows) + 1]] <<- data.frame(change = change, n_children = n_children,
                                         biomarker = biomarkers,
                                         k_star = k_for(res, target), row.names = NULL)
}

# Main analysis, for comparison.
add("Main: 70% wear, ICC 0.80", main, config$icc_target,
    max(main$n_children[main$measure == "icc"]))

# 1. Valid-day rule.
for (w in c(0.5, 0.8)) {
  cfg <- config
  cfg$min_wear <- w
  dd <- day_data
  dd$days$valid <- dd$days$n >= w * cfg$readings_per_day
  s  <- build_analysis_set(dd, cfg)
  r  <- reliability_curves(s, cfg, scheme = "block", n_draws = n_draws, agreement = FALSE)
  add(sprintf("%.0f%% wear, ICC 0.80", 100 * w), r, config$icc_target, nrow(s$children))
}

# 2. Reliability target (same curves as the main analysis).
for (t in c(0.70, 0.90)) {
  add(sprintf("70%% wear, ICC %.2f", t), main, t,
      max(main$n_children[main$measure == "icc"]))
}

# 3. Transformed scale: ICC of logit(TIR) and log(mean glucose).
set <- readRDS(file.path(config$dir_processed, "analysis_set.rds"))
logit <- function(p) { p <- pmin(pmax(p / 100, 0.005), 0.995); log(p / (1 - p)) }
trans <- do.call(rbind, lapply(config$k_grid, function(k) {
  vals <- replicate(n_draws, {
    win <- draw_two_windows(set$children, k, "block")
    ok  <- !vapply(win, is.null, logical(1))
    A <- window_biomarkers(set, lapply(win[ok], `[[`, "a"), config)$scalar
    B <- window_biomarkers(set, lapply(win[ok], `[[`, "b"), config)$scalar
    arm <- as.character(set$children$arm[ok])
    c(tir = icc_two(logit(A[, "tir"]), logit(B[, "tir"]), arm),
      mean_glucose = icc_two(log(A[, "mean_glucose"]), log(B[, "mean_glucose"]), arm))
  })
  data.frame(k = k, measure = "icc", biomarker = rownames(vals), value = rowMeans(vals))
}))
kt <- vapply(c("tir", "mean_glucose"), function(b) {
  r <- trans[trans$biomarker == b, ]
  k_star(r$k, r$value, config$icc_target)
}, numeric(1))
rows[[length(rows) + 1]] <- data.frame(
  change = "Log or logit scale, ICC 0.80",
  n_children = max(main$n_children[main$measure == "icc"]),
  biomarker = names(kt), k_star = unname(kt))

out <- do.call(rbind, rows)
save_table(out, "sensitivity_k_star", config)
print(stats::reshape(out[, c("change", "biomarker", "k_star")], idvar = "change",
                     timevar = "biomarker", direction = "wide"))
