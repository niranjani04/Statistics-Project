# 01_prepare_data.R --------------------------------------------------------
# Read the raw CGM data, clean it, summarise each child-day, and keep the
# valid follow-up days of children with enough of them.
# Input:  data/raw/<config$raw_file>
# Output: data/processed/analysis_set.rds, data/processed/day_data.rds, results/tables/cohort_flow.csv,
#         results/tables/published_check.csv

raw   <- load_raw_data(config)
clean <- clean_data(raw, config)
day_data <- summarise_days(clean, config)
set <- build_analysis_set(day_data, config)

d  <- day_data$days
fu <- d$period == "followup"
flow <- data.frame(
  step = c("Children in data",
           "Children with any follow-up CGM",
           sprintf("Children with >= %d valid follow-up days", config$min_valid_days),
           "Follow-up days (any readings)",
           sprintf("Valid follow-up days (>= %.0f%% of %d readings)",
                   100 * config$min_wear, config$readings_per_day),
           "Valid follow-up days in analysis"),
  n = c(length(unique(d$id)),
        length(unique(d$id[fu])),
        nrow(set$children),
        sum(fu),
        sum(fu & d$valid),
        nrow(set$days)))
save_table(flow, "cohort_flow", config)
print(flow)

# Follow-up TIR by arm on every reading of every child, to compare with the
# published trial result (see 05_treatment_effect.R).
tir_child <- tapply(clean$glucose >= config$range_low & clean$glucose <= config$range_high,
                    clean$id, mean) * 100
arm_child <- clean$arm[match(names(tir_child), clean$id)]
check <- data.frame(arm = levels(clean$arm),
                    n_children = as.vector(table(arm_child)),
                    tir_mean = as.vector(tapply(tir_child, arm_child, mean)),
                    tir_sd = as.vector(tapply(tir_child, arm_child, stats::sd)),
                    published_mean = if (identical(config$arm_levels, c("SC", "CLC")))
                      c(55.9, 69.3) else NA)
save_table(check, "published_check", config)

saveRDS(set, file.path(config$dir_processed, "analysis_set.rds"))
saveRDS(day_data, file.path(config$dir_processed, "day_data.rds"))  # for 07_sensitivity.R
