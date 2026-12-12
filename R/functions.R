# R/functions.R ------------------------------------------------------------
# The scripts in analysis/ and the notebook only call these,
# so each step is defined in one place.
#
# Core idea: each valid day of CGM is stored as a few sums (number of
# readings, sum, sum of squares, counts in glucose ranges) and a histogram of
# its readings on 1 mg/dL bins. Any biomarker for any set of days is then
# computed exactly from the summed rows, pooling all readings of those days.
# This makes thousands of resampled windows fast.

# Data -----------------------------------------------------------------------

# Read the raw CGM readings and add each child's arm from the participant
# file. Without a raw file set in config, simulate a dataset instead.
load_raw_data <- function(config) {
  if (is.null(config$raw_file)) {
    message("config$raw_file is NULL: using simulated CGM data to check the code.")
    return(make_synthetic_data(config))
  }
  # Locate the raw CGM file; stop if it is missing.
  path <- file.path(config$dir_raw, config$raw_file)
  if (!file.exists(path)) {
    stop("Raw data not found at ", path, ". See data/README.md for how to get it.")
  }
  # Read the CGM readings (parquet or CSV).
  cgm <- if (grepl("\\.parquet$", path, ignore.case = TRUE)) {
    as.data.frame(nanoparquet::read_parquet(path))
  } else {
    utils::read.csv(path, stringsAsFactors = FALSE)
  }
  # Convert the time column to date-time (UTC keeps device clock time as is).
  if (!inherits(cgm[[config$time_col]], "POSIXct")) {
    cgm[[config$time_col]] <- as.POSIXct(cgm[[config$time_col]], tz = "UTC")
  }
  # Read the participant file (one row per child, with arm).
  pt <- utils::read.csv(file.path(config$dir_raw, config$participants_file),
                        stringsAsFactors = FALSE)
  # Add each child's arm to every reading, matched by child ID.
  cgm[[config$arm_col]] <- pt[[config$arm_col]][match(cgm[[config$id_col]],
                                                      pt[[config$id_col]])]
  # Label all readings as follow-up (the file has no baseline CGM).
  cgm$period <- "followup"

  cgm
}

# Simulated two-arm CGM trial (5-minute readings) for testing the pipeline.
# Children differ in their level (between-child variance), days differ within
# a child with day-to-day dependence (AR(1) across days), and readings vary
# within the day. AID lowers glucose and makes days steadier. Some days have
# sensor gaps. Numbers are rough, chosen only to look like pediatric T1D.
make_synthetic_data <- function(config, n_aid = 40, n_sc = 20,
                                n_baseline = 14, n_followup = 91) {
  set.seed(config$seed)
  per_day <- config$readings_per_day
  n_days  <- n_baseline + n_followup
  arms    <- rep(config$arm_levels, c(n_sc, n_aid))
  start   <- as.POSIXct("2021-06-01", tz = "UTC")

  rows <- lapply(seq_along(arms), function(i) {
    aid    <- arms[i] == config$arm_levels[2]
    period <- rep(c("baseline", "followup"), c(n_baseline, n_followup))
    on_aid <- aid & period == "followup"
    level  <- stats::rnorm(1, 170, 25)
    day_sd <- ifelse(on_aid, 12, 20)
    day_effect <- as.numeric(stats::filter(stats::rnorm(n_days), 0.4,
                                           method = "recursive")) * day_sd
    day_mean <- level + day_effect - ifelse(on_aid, 25, 0)

    t     <- seq_len(n_days * per_day) - 1
    day   <- t %/% per_day + 1
    circ  <- 20 * sin(2 * pi * (t %% per_day) / per_day)
    noise <- as.numeric(stats::filter(stats::rnorm(length(t)), 0.97,
                                      method = "recursive")) *
             ifelse(on_aid[day], 9, 12)
    value <- round(pmin(400, pmax(40, day_mean[day] + circ + noise)))

    keep <- rep(TRUE, length(t))
    gap_days <- sample(n_days, round(0.06 * n_days))   # sensor changes, losses
    for (d in gap_days) {
      len <- sample(60:288, 1)
      s   <- (d - 1) * per_day + sample(per_day, 1)
      keep[s:min(length(t), s + len)] <- FALSE
    }
    out <- data.frame(id = sprintf("C%03d", i),
                      time = start + t * 300,
                      value = value,
                      arm = arms[i],
                      period = period[day])[keep, ]
    names(out) <- c(config$id_col, config$time_col, config$value_col,
                    config$arm_col, "period")
    out
  })
  do.call(rbind, rows)
}

# Keep the needed columns, drop missing values, sort by child and time.
clean_data <- function(raw, config) {
  cols <- c(config$id_col, config$time_col, config$value_col,
            config$arm_col, "period")
  missing <- setdiff(cols, names(raw))
  if (length(missing) > 0) stop("Missing columns: ", paste(missing, collapse = ", "))
  out <- raw[stats::complete.cases(raw[cols]), cols]
  names(out) <- c("id", "time", "glucose", "arm", "period")
  out$id      <- as.character(out$id)
  out$glucose <- pmin(max(config$glucose_bins), pmax(min(config$glucose_bins),
                                                     round(out$glucose)))
  out$arm <- factor(out$arm, levels = config$arm_levels)
  out <- out[!duplicated(out[c("id", "time")]), ]
  out[order(out$id, out$time), , drop = FALSE]
}

# One row per child-day with the sums needed for every biomarker, plus a
# matching matrix of 1 mg/dL histogram counts. A day is valid if it has at
# least min_wear of the expected readings.
summarise_days <- function(clean, config) {
  clean$date <- as.Date(format(clean$time, "%Y-%m-%d", tz = "UTC"))
  key  <- paste(clean$id, clean$period, clean$date, sep = "|")
  g    <- clean$glucose
  sums <- rowsum(cbind(n       = 1,
                       sum     = g,
                       sumsq   = g^2,
                       n_in    = g >= config$range_low & g <= config$range_high,
                       n_hyper = g > config$hyper_high,
                       n_hypo  = g < config$hypo_low),
                 key, reorder = FALSE)
  bins <- factor(g, levels = config$glucose_bins)
  hist <- unclass(table(factor(key, levels = rownames(sums)), bins))
  dimnames(hist) <- list(NULL, config$glucose_bins)

  first <- clean[!duplicated(key), c("id", "arm", "period", "date")]
  days  <- data.frame(first, sums, row.names = NULL)
  days$valid <- days$n >= config$min_wear * config$readings_per_day
  # Day number within each child's period (1 = first calendar day).
  days$day_index <- stats::ave(as.numeric(days$date), days$id, days$period,
                               FUN = function(d) d - min(d) + 1)
  list(days = days, hist = hist)
}

# Keep valid follow-up days of children with enough of them. If the data
# include a baseline period, also attach each child's baseline TIR (from all
# valid baseline days) as a covariate for the treatment model. The PEDAP
# data file has no baseline CGM, so baseline_tir is NA for every child.
build_analysis_set <- function(day_data, config) {
  d <- day_data$days
  h <- day_data$hist
  fu <- d$period == "followup" & d$valid
  n_valid <- table(d$id[fu])
  keep_ids <- names(n_valid)[n_valid >= config$min_valid_days]
  rows <- which(fu & d$id %in% keep_ids)
  rows <- rows[order(d$id[rows], d$date[rows])]

  base <- d$period == "baseline" & d$valid & d$id %in% keep_ids
  base_tir <- if (any(base)) {
    s <- rowsum(d[base, c("n", "n_in")], d$id[base])
    stats::setNames(100 * s[, "n_in"] / s[, "n"], rownames(s))
  } else NULL

  days <- d[rows, ]
  children <- data.frame(id = keep_ids,
                         arm = d$arm[match(keep_ids, d$id)],
                         n_days = as.integer(n_valid[keep_ids]),
                         stringsAsFactors = FALSE)
  children$baseline_tir <- if (is.null(base_tir)) NA_real_ else
    unname(base_tir[children$id])
  # Position of each day inside its child's block of rows.
  children$first_row <- match(children$id, days$id)
  list(days = days, hist = h[rows, , drop = FALSE], children = children)
}

# Biomarkers -----------------------------------------------------------------

sum_cols <- c("n", "sum", "sumsq", "n_in", "n_hyper", "n_hypo")

# Biomarkers from summed day rows (one row per window). Returns a matrix
# with mean glucose, CV, TIR, time above 250, time below 70 (all pooled over
# the window's readings), and the glucose quantile function at config$quantile_p.
# S: summed counts/sums per window (n, sum, sumsq, n_in, n_hyper, n_hypo)
# H: summed 1 mg/dL glucose histogram per window
biomarkers_from_sums <- function(S, H, config) {
  n    <- S[, "n"]
  mean <- S[, "sum"] / n
  sd   <- sqrt(pmax(0, (S[, "sumsq"] - n * mean^2) / (n - 1)))
  scalar <- cbind(mean_glucose = mean,
                  cv           = 100 * sd / mean,
                  tir          = 100 * S[, "n_in"] / n,
                  tar250       = 100 * S[, "n_hyper"] / n,
                  tbr70        = 100 * S[, "n_hypo"] / n)
  bins <- config$glucose_bins
  cum  <- H                                  # row-wise cumulative counts
  for (j in seq_len(ncol(H))[-1]) cum[, j] <- cum[, j - 1] + H[, j]
  cum  <- cum / n
  Q <- vapply(config$quantile_p, function(p) bins[rowSums(cum < p - 1e-12) + 1],
              numeric(nrow(H)))
  if (!is.matrix(Q)) Q <- matrix(Q, nrow = 1)
  list(scalar = scalar, Q = Q)
}

# Biomarkers for one window per child. idx is a list (one entry per child)
# of row numbers in the analysis set.
window_biomarkers <- function(set, idx, config) {
  rows  <- unlist(idx)
  group <- rep(seq_along(idx), lengths(idx))
  S <- rowsum(as.matrix(set$days[rows, sum_cols]), group, reorder = TRUE)
  H <- rowsum(set$hist[rows, , drop = FALSE], group, reorder = TRUE)
  biomarkers_from_sums(S, H, config)
}

# Biomarkers over all valid follow-up days of each child (the reference)
full_biomarkers <- function(set, config) {
  idx <- split(seq_len(nrow(set$days)), factor(set$days$id, levels = set$children$id))
  window_biomarkers(set, idx, config)
}

# 2-Wasserstein distance between quantile functions (rows of Q1 and Q2),
# approximated on the quantile grid. In mg/dL.
wasserstein2 <- function(Q1, Q2) sqrt(rowMeans((Q1 - Q2)^2))

# Choosing days --------------------------------------------------------------

# Two non-overlapping windows of k valid days for each child, in random
# order. scheme = "block": k consecutive valid days each (as one sensor wear
# would give); "scattered": 2k distinct days drawn at random. Children with
# fewer than 2k valid days get NULL.
draw_two_windows <- function(children, k, scheme) {
  lapply(seq_len(nrow(children)), function(i) {
    n <- children$n_days[i]
    if (n < 2 * k) return(NULL)
    off <- children$first_row[i] - 1
    if (scheme == "block") {
      cuts <- sort(sample.int(n - 2 * k + 1, 2, replace = TRUE)) - 1
      a <- cuts[1] + seq_len(k)
      b <- cuts[2] + k + seq_len(k)
    } else {
      s <- sample.int(n, 2 * k)
      a <- s[seq_len(k)]
      b <- s[k + seq_len(k)]
    }
    if (stats::runif(1) < 0.5) list(a = off + a, b = off + b) else
      list(a = off + b, b = off + a)
  })
}

# One window of k valid days for each child: random block, random scattered
# days, or the first or last k days of follow-up.
draw_one_window <- function(children, k, scheme) {
  lapply(seq_len(nrow(children)), function(i) {
    n <- children$n_days[i]
    off <- children$first_row[i] - 1
    k_i <- min(k, n)
    off + switch(scheme,
      block     = sample.int(n - k_i + 1, 1) - 1 + seq_len(k_i),
      scattered = sort(sample.int(n, k_i)),
      first     = seq_len(k_i),
      last      = n - k_i + seq_len(k_i))
  })
}

# Reliability ----------------------------------------------------------------

# One-way ICC(1,1) from two measurements per child (columns x and y):
# (MSB - MSW) / (MSB + MSW). Arm means are removed first when arm is given,
# so the treatment effect does not count as a difference between children.
icc_two <- function(x, y, arm = NULL) {
  if (!is.null(arm)) {
    m <- stats::ave(c(x, y), c(arm, arm))
    x <- x - m[seq_along(x)]
    y <- y - m[length(x) + seq_along(y)]
  }
  n   <- length(x)
  mi  <- (x + y) / 2
  msb <- 2 * sum((mi - mean(mi))^2) / (n - 1)
  msw <- sum((x - mi)^2 + (y - mi)^2) / n
  (msb - msw) / (msb + msw)
}

# ICC for the glucose distribution: the same one-way ICC applied to the
# quantile functions, with variance summed over the quantile grid. It is
# 1 - (within-child W2^2) / (total W2^2 around the mean quantile function),
# i.e. a variance-weighted average of the ICCs of the single quantiles.
icc_distribution <- function(QA, QB, arm = NULL) {
  if (!is.null(arm)) {
    for (j in seq_len(ncol(QA))) {
      m <- stats::ave(c(QA[, j], QB[, j]), c(arm, arm))
      QA[, j] <- QA[, j] - m[seq_len(nrow(QA))]
      QB[, j] <- QB[, j] - m[nrow(QA) + seq_len(nrow(QB))]
    }
  }
  n   <- nrow(QA)
  M   <- (QA + QB) / 2
  msb <- 2 * sum(sweep(M, 2, colMeans(M))^2) / (n - 1)
  msw <- sum((QA - M)^2 + (QB - M)^2) / n
  (msb - msw) / (msb + msw)
}

# Linear-weighted kappa for agreement on tertiles of two measurements.
# Tertiles come from ranks (ties share a rank), so many zeros still work.
tertile_kappa <- function(x, y) {
  tert <- function(v) pmin(3, floor(3 * (rank(v) - 0.5) / length(v)) + 1)
  tx <- tert(x)
  ty <- tert(y)
  O <- table(factor(tx, 1:3), factor(ty, 1:3)) / length(x)
  E <- outer(rowSums(O), colSums(O))
  W <- 1 - abs(outer(1:3, 1:3, "-")) / 2
  (sum(W * O) - sum(W * E)) / (1 - sum(W * E))
}

# Precision error of a window value against a reference value: relative (%)
# for mean glucose and CV, absolute (percentage points) for time in ranges.
precision_error <- function(window, reference) {
  err <- abs(window - reference)
  rel <- c("mean_glucose", "cv")
  err[, rel] <- 100 * err[, rel] / reference[, rel]
  err
}

# Everything for one k and one random draw: test-retest ICC between two
# separate windows, and agreement of a window with (a) the held-out days and
# (b) all days including the window (the usual, overlapping reference).
reliability_one_draw <- function(set, k, scheme, config, children = set$children,
                                 agreement = TRUE) {
  win <- draw_two_windows(children, k, scheme)
  ok  <- !vapply(win, is.null, logical(1))
  if (sum(ok) < 10) return(NULL)
  ch  <- children[ok, ]
  A   <- window_biomarkers(set, lapply(win[ok], `[[`, "a"), config)
  B   <- window_biomarkers(set, lapply(win[ok], `[[`, "b"), config)
  arm <- as.character(ch$arm)

  icc <- stats::setNames(rep(NA_real_, ncol(A$scalar) + 1),
                         c(colnames(A$scalar), "distribution"))
  for (v in colnames(A$scalar)) icc[v] <- icc_two(A$scalar[, v], B$scalar[, v], arm)
  icc["distribution"] <- icc_distribution(A$Q, B$Q, arm)
  out <- data.frame(k = k, n_children = nrow(ch), measure = "icc",
                    biomarker = names(icc), value = unname(icc))
  if (!agreement) return(out)

  # Agreement with the full follow-up, with and without the window's own days.
  # Row numbers of all valid days of each child.
  idx_all <- lapply(seq_len(nrow(ch)), function(i)
    ch$first_row[i] - 1 + seq_len(ch$n_days[i]))
  # All-days sums and histogram per child.
  S_all <- rowsum(as.matrix(set$days[unlist(idx_all), sum_cols]),
                  rep(seq_along(idx_all), lengths(idx_all)))
  H_all <- rowsum(set$hist[unlist(idx_all), , drop = FALSE],
                  rep(seq_along(idx_all), lengths(idx_all)))
  # Window A's sums and histogram per child.
  rows_a <- unlist(lapply(win[ok], `[[`, "a"))
  grp_a  <- rep(seq_len(nrow(ch)), lengths(lapply(win[ok], `[[`, "a")))
  S_a <- rowsum(as.matrix(set$days[rows_a, sum_cols]), grp_a)
  H_a <- rowsum(set$hist[rows_a, , drop = FALSE], grp_a)
  # Held-out reference: all days minus window A (the child's other days).
  ref_heldout <- biomarkers_from_sums(S_all - S_a, H_all - H_a, config)
  # Overlapping reference: all days, window included (as in earlier studies).
  ref_overlap <- biomarkers_from_sums(S_all, H_all, config)

  # Compare window A with one reference, for each biomarker.
  agree <- function(ref, label) {
    # Error per child: % for mean glucose and CV, percentage points otherwise.
    err <- precision_error(A$scalar, ref$scalar)
    rows <- list()
    for (v in colnames(A$scalar)) {
      rows[[length(rows) + 1]] <- data.frame(
        measure = paste0(c("spearman_", "abs_error_", "kappa_"), label),
        biomarker = v,
        value = c(
          # Spearman: same ranking of children?
          stats::cor(A$scalar[, v], ref$scalar[, v], method = "spearman"),
          # Median absolute error: how far off a typical child's value is.
          stats::median(err[, v]),
          # Kappa: same low/middle/high third?
          tertile_kappa(A$scalar[, v], ref$scalar[, v])))
    }
    # Distribution: median W2 distance (mg/dL) between window and reference.
    rows[[length(rows) + 1]] <- data.frame(
      measure = paste0("abs_error_", label), biomarker = "distribution",
      value = stats::median(wasserstein2(A$Q, ref$Q)))
    do.call(rbind, rows)
  }
  # Run both comparisons and add them to the ICC rows.
  ag <- rbind(agree(ref_heldout, "heldout"), agree(ref_overlap, "overlap"))
  rbind(out, data.frame(k = k, n_children = nrow(ch), ag))
}

# Run reliability_one_draw over the k grid, n_draws times each, and average.
reliability_curves <- function(set, config, scheme = config$window_scheme,
                               n_draws = config$n_draws,
                               children = set$children, agreement = TRUE) {
  res <- do.call(rbind, lapply(config$k_grid, function(k) {
    draws <- lapply(seq_len(n_draws), function(r)
      reliability_one_draw(set, k, scheme, config, children, agreement))
    do.call(rbind, draws)
  }))
  if (is.null(res)) return(NULL)
  stats::aggregate(cbind(value, n_children) ~ k + measure + biomarker,
                   data = res, FUN = mean)
}

# Smallest k on the grid at which a curve reaches a target (NA if never).
# higher_is_better = FALSE for error measures.
k_star <- function(k, value, target, higher_is_better = TRUE) {
  hit <- if (higher_is_better) value >= target else value <= target
  hit[is.na(hit)] <- FALSE
  if (!any(hit)) return(NA_real_)
  min(k[hit])
}

# Variance components (textbook model) --------------------------------------

# Daily biomarkers of each valid follow-up day (one row per child-day).
daily_biomarkers <- function(set, config) {
  b <- biomarkers_from_sums(as.matrix(set$days[, sum_cols]), set$hist, config)
  data.frame(id = set$days$id, arm = set$days$arm, b$scalar)
}

# Fit y_ij = arm + b_i + u_ij by REML (lme4) and return the variance
# components, the one-day ICC, and the Spearman-Brown projection for k days.
variance_components <- function(daily, biomarker, by_arm = FALSE) {
  f <- if (by_arm) stats::as.formula(paste(biomarker, "~ 1 + (1 | id)")) else
    stats::as.formula(paste(biomarker, "~ arm + (1 | id)"))
  fit <- lme4::lmer(f, data = daily, REML = TRUE)
  vc  <- as.data.frame(lme4::VarCorr(fit))
  sb  <- vc$vcov[vc$grp == "id"]
  sw  <- vc$vcov[vc$grp == "Residual"]
  data.frame(biomarker = biomarker, sigma2_between = sb, sigma2_within = sw,
             icc_1day = sb / (sb + sw))
}

# Spearman-Brown: reliability of the average of k independent, alike days.
spearman_brown <- function(icc1, k) k * icc1 / (1 + (k - 1) * icc1)

# Treatment effect -----------------------------------------------------------

# Linear regression of follow-up TIR on arm. Baseline TIR is added as a
# covariate (ANCOVA) only when available; with the PEDAP data file it is
# not, so the model is TIR ~ arm.
# Returns the AID minus standard care difference with its 95% CI.
ancova_effect <- function(tir, children, config) {
  df <- data.frame(tir = tir, arm = children$arm, baseline = children$baseline_tir)
  f  <- if (all(is.na(df$baseline))) tir ~ arm else tir ~ arm + baseline
  fit <- stats::lm(f, data = df)
  term <- paste0("arm", config$arm_levels[2])
  est <- stats::coef(summary(fit))[term, ]
  ci  <- stats::confint(fit, term, level = config$ci_level)
  data.frame(estimate = est[["Estimate"]], se = est[["Std. Error"]],
             lower = ci[1], upper = ci[2], p = est[["Pr(>|t|)"]],
             sigma2_resid = summary(fit)$sigma^2, row.names = NULL)
}

# Treatment effect when follow-up TIR comes from one window of k days.
effect_with_k_days <- function(set, k, scheme, config) {
  idx <- draw_one_window(set$children, k, scheme)
  tir <- window_biomarkers(set, idx, config)$scalar[, "tir"]
  cbind(k = k, scheme = scheme, ancova_effect(tir, set$children, config))
}

# Bootstrap ------------------------------------------------------------------

# Resample children with replacement within each arm. Duplicated children
# keep their own rows but get new ids, so they count as separate children.
resample_children <- function(children) {
  pick <- unlist(lapply(split(seq_len(nrow(children)), children$arm), function(r)
    r[sample.int(length(r), length(r), replace = TRUE)]))
  out <- children[pick, ]
  out$id <- paste0(out$id, "_b", seq_along(pick))
  out
}

# Percentile interval of a vector.
percentile_ci <- function(x, config) {
  a <- (1 - config$ci_level) / 2
  # type = 1 keeps k* on the grid of days actually tried.
  stats::quantile(x, c(a, 1 - a), na.rm = TRUE, names = FALSE, type = 1)
}

# Output -------------------------------------------------------------------

save_table <- function(df, name, config) {
  path <- file.path(config$dir_tables, paste0(name, ".csv"))
  utils::write.csv(df, path, row.names = FALSE)
  message("Saved table: ", path)
  invisible(path)
}

save_figure <- function(plot_fun, name, config, width = 7, height = 5) {
  path <- file.path(config$dir_figures, paste0(name, ".png"))
  grDevices::png(path, width = width, height = height, units = "in", res = 300)
  on.exit(grDevices::dev.off())
  plot_fun()
  message("Saved figure: ", path)
  invisible(path)
}
