## Generate or load DBS/PBMC results, summarize clinical & simulation data for bangkok, and save processed datasets for downstream analysis.
library(dplyr)
source("HPTN067/analysis.hptn067.R")

# Run if you didn't run run_analysis from analysis.hptn067.R ###
# Read run_analysis file ####
results_dir <- "HPTN067/Results_bangkok"
if (!file.exists(file.path(results_dir, "bangkok_dbs.rds")) ||
    !file.exists(file.path(results_dir, "bangkok_pbmc.rds"))) {
  
  # Run analysis if RDS files not found (lowercase type to match the dbs/pbmc file names
  # and param.hptn067.<type>.R on case-sensitive filesystems)
  bangkok_dbs  <- run_analysis(loc = 'bangkok', type = 'dbs')
  bangkok_pbmc <- run_analysis(loc = 'bangkok', type = 'pbmc')
  
  # Adjust DBS scaling based on Anderson's calibration. This step was needed because the model was not calibrated initially. 
  org_unit_dbs <- 1.1185 * 1e4
  new_c_dbs    <- 7902.64
  cols         <- c("q50", "q25", "q75")
  sf_dbs       <- new_c_dbs / org_unit_dbs
  setDT(bangkok_dbs$all.outcomes)
  bangkok_dbs$simul.outcomes[, (cols) := lapply(.SD, `*`, sf_dbs), .SDcols = cols]
  bangkok_dbs$all.outcomes[,  (cols) := lapply(.SD, `*`, sf_dbs), .SDcols = cols]
  
  # Adjust PBMC scaling based on STRAND calibration
  org_unit_pbmc <- 49.54
  new_c_pbmc    <- 42
  sf_pbmc       <- new_c_pbmc / org_unit_pbmc
  cols2 <- c(cols, "closest_value")
  bangkok_pbmc$simul.outcomes[drug == "TFVDP", (cols) := lapply(.SD, `*`, sf_pbmc), .SDcols = cols]
  bangkok_pbmc$all.outcomes <- bangkok_pbmc$all.outcomes %>%
    mutate(across(all_of(cols2), ~ if_else(drug == "TFVDP", .x * sf_pbmc, .x)))
  
  # Ensure results directory exists
  dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)
  saveRDS(bangkok_dbs,  file.path(results_dir, "bangkok_dbs.rds"))
  saveRDS(bangkok_pbmc, file.path(results_dir, "bangkok_pbmc.rds"))
} else {
  # Load precomputed results
  bangkok_dbs  <- readRDS(file.path(results_dir, "bangkok_dbs.rds"))
  bangkok_pbmc <- readRDS(file.path(results_dir, "bangkok_pbmc.rds"))
}

# Summarize data by DBS snapshot ####
#=== 1. Summarize clinical data ===#
combined_data <- bangkok_pbmc$ct.data %>%
  mutate(event_relative_days = round(event_relative_days,2)) %>%
  group_by(pub_id, event_relative_days, RANarm, spcode, drug) %>%
  summarize(
    pill_activity = max(TYPE == 'pill', na.rm = TRUE),
    data_collection = max(TYPE == 'data collection', na.rm = TRUE),
    sexV = max(TYPE == 'sexV', na.rm = TRUE),
    sexA = max(TYPE == 'sexA', na.rm = TRUE),
    conc = first(conc),
    .groups = 'drop'
  ) %>%
  pivot_wider(names_from = c(spcode, drug), values_from = conc, names_glue = "{spcode}_{drug}_clinic", values_fn = max) %>%
  select(RANarm, pub_id, event_relative_days, pill_activity, sexV, sexA, data_collection, ends_with("_clinic"), -contains("NA_"))

#=== 2. Summarize DBS & PBMC simulation data ===#
simul_dbs <- bangkok_dbs$all.outcomes %>%
  mutate(event_relative_days = round(time_days, 2)) %>%
  group_by(pub_id, event_relative_days, state, drug) %>% # Added state and drug to grouping
  summarize(
    simul = first(round(coalesce(q50), 2)),
    # simul = first(round(coalesce(closest_value), 2)),
    RANarm = first(RANarm),
    .groups = 'drop'
  ) %>%
  pivot_wider(
    names_from = c(state, drug),
    values_from = c(simul),
    names_glue = "{state}_{drug}_{.value}"
  ) %>%
  mutate(data_collection_dbs = 1)

simul_pbmc <- bangkok_pbmc$all.outcomes %>%
  mutate(event_relative_days = round(time_days, 2)) %>%
  group_by(pub_id, event_relative_days, state, drug) %>%
  summarize(
    clinic_adj = first(conc),
    # simul = first(round((closest_value), 2)),
    simul = first(round(coalesce(q50), 2)),
    log_diff = first(round(log_difference, 3)),
    .groups = 'drop'
  ) %>%
  pivot_wider(
    names_from = c(state, drug),
    values_from = c(clinic_adj, simul, log_diff),
    names_glue = "{state}_{drug}_{.value}"
  ) %>%
  rename_with(~ gsub("X2", "Plasma", .), starts_with("X2_")) %>%
  rename_with(~ gsub("X4", "PBMC", .), starts_with("X4_"))

#=== 3. Combine data and flag credible id===#
final_data_bangkok <- combined_data %>%
  left_join(simul_pbmc, by = c("pub_id", "event_relative_days"))
final_data_bangkok <- full_join(final_data_bangkok, simul_dbs, by = c("pub_id", "event_relative_days","RANarm"))
final_data_bangkok <- reorder.cols(final_data_bangkok)
final_data_bangkok <- final_data_bangkok %>%
  mutate(
    data_collection_dbs = replace_na(data_collection_dbs, 0),
    sexV = replace_na(sexV, 0),
    sexA = replace_na(sexA, 0),
    data_collection = replace_na(data_collection, 0),
    pill_activity = replace_na(pill_activity, 0)
  )

# Filter unreliable individuals whose log_difference > log(2)
match_pub_ids <- bangkok_pbmc$agg.outcomes %>%
  filter(drug == 'TFVDP') %>%
  filter(mean_log_differences < log(2)) %>%
  select(pub_id) %>%
  distinct()

select_data <- final_data_bangkok %>%
  mutate(credible = if_else(pub_id %in% match_pub_ids$pub_id, 1, 0))

# Get summary statistics on sex and pill activity
static_cols <- c("RANarm", "pub_id", "event_relative_days", "pill_activity", "sexV", "sexA", "data_collection", "data_collection_dbs", "credible")
cols_of_interest <- select_data %>%
  select(contains("clinic"), contains("simul"), contains("diff")) %>%
  colnames()

#=== 4. Compute derived statistics for each DBS snapshot ===#
# Define a function to calculate the cumulative sum with a dynamic window size based on days
dynamic_cumsum_days <- function(days, values, window_size = c(0, 7)) {
  sapply(seq_along(days), function(i) {
    current_day <- days[i]
    window_days <- days[(days - current_day >= window_size[1]) & (days - current_day <= window_size[2])]
    sum(values[days %in% window_days], na.rm = TRUE)
  })
}

select_data <- select_data %>%
  group_by(pub_id) %>%
  arrange(pub_id, event_relative_days) %>%
  mutate(
    cumul_30_days_sex = dynamic_cumsum_days(floor(event_relative_days), as.integer(sexA == 1 | sexV == 1), c(-29, 0)),
    cumul_7_days_pill = dynamic_cumsum_days(floor(event_relative_days), pill_activity, c(-6, 0)),
    cumul_30_days_pill = dynamic_cumsum_days(floor(event_relative_days), pill_activity, c(-29,0)),
    cumul_7_days_pill_around = dynamic_cumsum_days(floor(event_relative_days), pill_activity, c(-4,2)),
  ) %>%
  ungroup() %>%
  select(all_of(static_cols), cumul_7_days_pill_around, cumul_7_days_pill, cumul_30_days_pill, cumul_30_days_sex, everything())


#=== 5. Further get summary for each DBS snapshot ===#
# summary_results_by_data <- get.summary.pill.activity(select_data, by='data_collection')
# saveRDS(summary_results_by_data, file.path(results_dir, "summary_by_data_floor_nosummary.rds"))

#=== 6. Save processed outputs ===#
saveRDS(select_data, file.path(results_dir, "all_data_floor.rds"))

summary_results_by_data <- get.summary.pill.activity(select_data, by='data_collection_dbs')
summary_results_by_data <- get.dbs.summary(summary_results_by_data)
summary_results_by_data <- get.dbs.summary.nondaily(summary_results_by_data)

summary_results_by_data  <- summary_results_by_data %>%
  mutate(
    interval_start_label = case_when(
      interval_end <= 50  ~ "Week 10", # Choose closest
      interval_end <= 100 ~ "Week 18",
      TRUE                          ~ "Week 30"
    ) %>% factor(levels = c("Week 10", "Week 18", "Week 30"))
  )

saveRDS(summary_results_by_data, file.path(results_dir, "summary_by_data_floor.rds"))

# Summarize data by sexual activity ####
#=== 1. Get simulation results around sexual activity dates ===#
# Choose which date to sample from simul.outcomes. Get related simulation outcomes
sex.dates <- bangkok_pbmc$ct.data %>%
  select(pub_id, TYPE, event_relative_hours) %>%
  filter(TYPE %in% c('sexA','sexV')) %>%
  distinct(pub_id, event_relative_hours, .keep_all = TRUE)

time_points <- seq(0, 72, by = 3)

# Order sex data
sex.dates <- sex.dates %>%
  mutate(sex_event = row_number()) %>%
  tidyr::crossing(time_points = time_points) %>%
  mutate(event_relative_hours = event_relative_hours + time_points)

pbmc_select_outcomes <- get.select.simul.outcomes(bangkok_pbmc$ct.data, sex.dates, bangkok_pbmc$simul.outcomes)
dbs_select_outcomes <- get.select.simul.outcomes(bangkok_pbmc$ct.data, sex.dates, bangkok_dbs$simul.outcomes)

# get simulation outcomes around sex activity time points
simul_pbmc_sex <- pbmc_select_outcomes %>%
  mutate(event_relative_days = round(time_days, 2)) %>%
  group_by(pub_id, event_relative_days, state, drug, sex_event, time_points) %>% # Added state and drug to grouping
  summarize(
    simul = first(round(coalesce(q50), 2)),
    # simul = first(round(coalesce(closest_value), 2)),
    .groups = 'drop'
  ) %>%
  pivot_wider(
    names_from = c(state, drug),
    values_from = c(simul),
    names_glue = "{state}_{drug}_{.value}"
  ) %>%
  rename_with(~ gsub("X2", "Plasma", .), starts_with("X2_")) %>%
  rename_with(~ gsub("X4", "PBMC", .), starts_with("X4_"))

simul_dbs_sex <- dbs_select_outcomes %>%
  mutate(event_relative_days = round(time_days, 2)) %>%
  group_by(pub_id, event_relative_days, state, drug, sex_event, time_points) %>% # Added state and drug to grouping
  summarize(
    # simul = first(round(coalesce(closest_value), 2)),
    simul = first(round(coalesce(q50), 2)),
    .groups = 'drop'
  ) %>%
  pivot_wider(
    names_from = c(state, drug),
    values_from = c(simul),
    names_glue = "{state}_{drug}_{.value}"
  )

# Combine pbmc and dbs results
all_simul_sex <- simul_dbs_sex %>%
  left_join(simul_pbmc_sex, by = c("pub_id", "event_relative_days", "sex_event","time_points"))

#=== 2. Summarize simulation results around each sexual activity ===#
# Filter, rename columns for specific time points, and calculate average in one process
select_simul_sex <- all_simul_sex %>%
  group_by(pub_id, sex_event) %>%
  mutate(pbmc_avg_over_72hrs = round(mean(PBMC_TFVDP_simul, na.rm = TRUE), 2)) %>%
  ungroup() %>%
  filter(time_points %in% c(0, 48, 72)) %>%
  mutate(
    pbmc_time = case_when(
      time_points == 0 ~ "pbmc_time_0",
      time_points == 48 ~ "pbmc_time_48",
      time_points == 72 ~ "pbmc_time_72"
    ),
    event_relative_days = if_else(time_points == 0, event_relative_days, NA_real_)
  ) %>%
  select(pub_id, event_relative_days, sex_event, pbmc_avg_over_72hrs, pbmc_time, PBMC_TFVDP_simul) %>%
  pivot_wider(names_from = pbmc_time, values_from = PBMC_TFVDP_simul) %>%
  group_by(pub_id, sex_event) %>%
  summarize(across(everything(), ~ first(na.omit(.))), .groups = 'drop')

#=== 3. Add other info around each sexual activity ===#
# Now, given simulated data, gather other data (cumul_pill by merging from select_data, also track pbmc levels 0, 48, 72, 0-72 average)
sex_data <- select_data %>%
  filter(sexV + sexA + data_collection_dbs + data_collection >= 1) %>%
  left_join(select_simul_sex, by = c("pub_id", "event_relative_days")) %>%
  group_by(pub_id) %>%
  arrange(event_relative_days) %>%
  mutate(
    helper_col = if_else(!is.na(DBS_TFVDP_simul), DBS_TFVDP_simul, NA_real_),
    event_dbs_source = if_else(!is.na(DBS_TFVDP_simul), event_relative_days, NA_real_)
  ) %>%
  fill(helper_col, event_dbs_source, .direction = "up") %>%
  mutate(
    DBS_TFVDP_simul = if_else(sexA + sexV > 0, helper_col, DBS_TFVDP_simul),
    event_relative_days_dbs = if_else(sexA + sexV > 0, event_dbs_source, NA_real_)
  ) %>%
  ungroup() %>%
  filter(sexA +sexV > 0) %>%
  mutate(
    interval_start_label = case_when(
      event_relative_days_dbs <= 26  ~ "Week 10",
      event_relative_days_dbs <= 82 ~ "Week 18",
      TRUE                          ~ "Week 30"
    ) %>% factor(levels = c("Week 10", "Week 18", "Week 30"))
  )

# Get DBS related outcomes
sex_data<- get.dbs.summary(sex_data)

#=== 4. Summarize sexual activity (and related info) by each DBS snapshots ===#
summary_results_by_sex <- sex_data %>%
  group_by(DBS_TFVDP_simul) %>%
  summarise(
    interval_start_label = first(interval_start_label),
    event_relative_days = first(event_relative_days_dbs),
    RANarm = first(RANarm),
    pub_id = first(pub_id),
    DBS_category_pill_org = first(DBS_category_pill_org),
    total_sex_acts = sum(sexA == 1 | sexV == 1),  
    min_pill_count = min(cumul_7_days_pill_around[(sexA == 1 | sexV == 1)], na.rm = TRUE),
    percent_less_than_2 = round((sum(cumul_7_days_pill_around < 2 & (sexA == 1 | sexV == 1), na.rm = TRUE) / total_sex_acts) * 100, 2),
    percent_between_2_and_3 = round((sum(cumul_7_days_pill_around >= 2 & cumul_7_days_pill_around <= 3 & (sexA == 1 | sexV == 1), na.rm = TRUE) / total_sex_acts) * 100, 2),
    percent_between_4_and_6 = round((sum(cumul_7_days_pill_around >= 4 & cumul_7_days_pill_around <= 6 & (sexA == 1 | sexV == 1), na.rm = TRUE) / total_sex_acts) * 100, 2),
    percent_greater_or_equal_7 = round((sum(cumul_7_days_pill_around >= 7 & (sexA == 1 | sexV == 1), na.rm = TRUE) / total_sex_acts) * 100, 2)
  ) %>%
  ungroup() %>%
  mutate(Regimen = ifelse(RANarm == 'daily usage', 'Daily usage', 'Non-daily usage'))

sex_data <- sex_data %>%
  filter(sexA + sexV > 0)

#=== 5. Save outcomes ===#
saveRDS(sex_data, file = "HPTN067/Results_bangkok/sex_data_floor.rds")
saveRDS(summary_results_by_sex, file = "HPTN067/Results_bangkok/summary_by_sex_floor.rds")


