## File: util.R
## Description: Contains utility functions used across the project.
## NOTE: Includes helpers for data manipulation, input validation, and miscellaneous tasks.

library(tidyr)

# Calculates select probs (default: quantiles) and mean for transformed values by group.
calculate.target.outcomes <- function(data, state_, 
                                      probs = c(0.25, 0.5, 0.75), 
                                      include_mean = FALSE,
                                      by_regimen = FALSE) {
  # Check and label quantiles
  prob_labels <- paste0("q", probs * 100)
  
  # Internal aggregation function
  summary_fun <- function(dt) {
    result <- as.list(quantile(dt$transformed_value, probs = probs))
    names(result) <- prob_labels
    if (include_mean) {
      result <- c(mean_value = mean(dt$transformed_value), result)
    }
    return(result)
  }
  
  # Apply grouping
  group_vars <- if (by_regimen) c("time", "drug", "state", "Regimen") else c("time", "drug", "state")
  
  # Summarize
  summarized <- data[state %in% state_, .(summary = list(summary_fun(.SD))), by = group_vars]
  summarized <- cbind(summarized[, ..group_vars], rbindlist(summarized$summary))
  
  return(summarized)
}

# extract dosing schedule from clinical trials data
get.dosing.schedules.from.ct <- function(dir, measures){
  # Read dosing schedule
  ct.data = read.csv(dir)
  # Keep pub_id as character everywhere: numeric UIDs are read as <int> by read.csv, but
  # simulation outcomes carry pub_id from list names (<chr>), so joins fail on type mismatch.
  ct.data$pub_id <- as.character(ct.data$pub_id)

  # Add event_relative_days for each pub_id
  ct.data <- ct.data %>%
    arrange(RANarm, pub_id, event_seconds) %>%
    group_by(pub_id) %>%
    mutate(event_relative_hours = round((event_seconds - first(event_seconds)) / (60 * 60), 0)) %>%
    mutate(event_relative_days = event_relative_hours/24) %>%
    ungroup()
  
  ct.data <- as.data.table(ct.data)
  
  dosing.schedules <- ct.data %>%
    group_by(pub_id) %>%
    summarise(
      RANarm = first(RANarm),
      pill_times = list(event_relative_hours[TYPE == 'pill'])
    ) %>%
    ungroup()
  
  # Add measure_times and measure_values columns
  for (measure in measures) {
    this.drug <- measure$drug
    this.spcode <- measure$spcode
    time_col_name <- paste0("measure_times_", this.drug, "_", this.spcode)
    value_col_name <- paste0("measure_values_", this.drug, "_", this.spcode)
    
    dosing.schedules <- dosing.schedules %>%
      left_join(
        ct.data %>%
          filter(drug == this.drug & spcode == this.spcode & TYPE == 'data collection') %>%
          group_by(pub_id) %>%
          summarise(
            !!time_col_name := list(event_relative_hours),
            !!value_col_name := list(conc)
          ),
        by = "pub_id"
      )
  }
  return(list(ct.data = ct.data, dosing.schedules = dosing.schedules))
}

# Creates a dosing schedule data table based on input parameters.
dosing.schedule.dynamic <- function(
    dose.times,
    drug.params, 
    delta_T = 1, #time step in hours
    tmax = 240 #max time in hours
){
  # Create dosing schedule data table
  dose.amounts = sapply(drug.params, function(x) x$info["standard.mass"])
  names(dose.amounts) <- sapply(drug.params, function(x) x$name)
  
  data.table(
    drug = rep(names(dose.amounts), each = length(dose.times)),
    dose.amount = rep(dose.amounts, each = length(dose.times)),
    dose.time = rep(dose.times, length(dose.amounts))
  )
}

# Summarizes recent pill activity and adherence categories over intervals.
get.summary.pill.activity <- function(select_data, cumul_days = 7, interval_days = 28, by="data_collection"){
  library(zoo)
  library(tidyr)
  
  max_day <- max(select_data$event_relative_days, na.rm = TRUE)
  
  # Set cols_of_interest dynamically to get clinical date
  cols_of_interest <- select_data %>%
    select(contains("clinic"), contains("simul"), contains("log")) %>%
    colnames()
  
  filtered_data <- select_data %>%
    rowwise() %>%
    filter(any(c_across(all_of(cols_of_interest)) != 0)) %>%
    ungroup()

  # Filter by study arm or activity type (Snapshot points)
  if (by=="data_collection"){
    filtered_data <- filtered_data %>%
      filter(data_collection == 1)
  }
  
  else if (by=="data_collection_dbs"){
    filtered_data <- filtered_data %>%
      filter(data_collection_dbs == 1)
  }
  
  else if (by=="sexual_activity"){
    filtered_data <- filtered_data %>%
      filter(sexV + sexA >= 1)
  }

  # Calculate pill counts for each cumulative intervals for each pub_id 
  calc.pill.activity <- function(df, cumul_days) {
    days <- seq(0, max_day, by = 1)
    cumul_pill_counts <- integer(length(days))
    day_pill_counts <- integer(length(days))
    
    for (day in seq_along(days)) {
      recent_days <- days[day] - (cumul_days-1)
      cumul_pill_count <- sum(df$event_relative_days >= recent_days & df$event_relative_days <= days[day] 
                        & df$pill_activity == 1, na.rm = TRUE)
      cumul_pill_counts[day] <- cumul_pill_count
      
      day_pill_counts[day] <- sum(round(df$event_relative_days) == days[day] & df$pill_activity == 1, na.rm = TRUE)
    }
    return(data.frame(day = days, cumul_pill_counts = cumul_pill_counts, day_pill_counts=day_pill_counts))
  }

  # Generate recent pill activity summary for each pub_id
  recent.pill.activity <- select_data %>%
    mutate(event_relative_days = round(event_relative_days)) %>%
    group_by(pub_id) %>%
    do({
      activity <- calc.pill.activity(., cumul_days)
      data.frame(pub_id = unique(.$pub_id), activity)
    }) %>%
    ungroup()

  # Create a sequence of intervals
  dynamic_intervals <- filtered_data %>%
    group_by(pub_id) %>%
    arrange(pub_id, event_relative_days) %>%
    mutate(
      interval_start = lag(event_relative_days, default = 0),
      interval_end = event_relative_days,
      interval_days = interval_end - interval_start
    ) %>%
    ungroup()
  
  # Join interval info with pill activity and summarize adherence
  recent.pill.activity <- dynamic_intervals %>%
    left_join(recent.pill.activity, by="pub_id", relationship = "many-to-many") %>%
    filter(day >= interval_start & day < interval_end) %>%
    group_by(pub_id, interval_start, interval_end) %>%
    summarize(
      interval_days = n(),
      interval_pill_counts = sum(day_pill_counts),
      avg_pill_per_week = round(interval_pill_counts/interval_days*7,2),
      min_pill_count = min(cumul_pill_counts, na.rm = TRUE),
      percent_less_than_2 = round((sum(cumul_pill_counts < 2, na.rm = TRUE) / interval_days) * 100, 2),
      percent_between_2_and_3 = round((sum(cumul_pill_counts >= 2 & cumul_pill_counts <= 3, na.rm = TRUE) / interval_days) * 100, 2),
      percent_between_4_and_6 = round((sum(cumul_pill_counts >= 4 & cumul_pill_counts <= 6, na.rm = TRUE) / interval_days) * 100, 2),
      percent_greater_or_equal_7 = round((sum(cumul_pill_counts >= 7, na.rm = TRUE) / interval_days) * 100, 2),
      across(everything(), first)
    ) %>%
    ungroup() %>%
    select(
      pub_id, RANarm, credible, interval_start, interval_end, interval_days, interval_pill_counts, avg_pill_per_week, cumul_30_days_sex, cumul_30_days_pill, cumul_7_days_pill, min_pill_count, 
      percent_less_than_2, percent_between_2_and_3, percent_between_4_and_6, percent_greater_or_equal_7, 
      all_of(cols_of_interest))
  
  recent.pill.activity <- reorder.cols(recent.pill.activity)
  return(recent.pill.activity)
}

# Check dbs range
get.dbs.summary <- function(data, dbs_col = "DBS_TFVDP_simul") {
  if (dbs_col %in% colnames(data)) {
    
    data <- data %>%
      mutate(
        DBS_category_pill_org = case_when(
          .data[[dbs_col]] >= 0    & .data[[dbs_col]] < 350  ~ "0-349",
          .data[[dbs_col]] >= 350  & .data[[dbs_col]] < 700  ~ "350-699",
          .data[[dbs_col]] >= 700  & .data[[dbs_col]] < 1250 ~ "700-1249",
          .data[[dbs_col]] >= 1250                           ~ "≥1250",
          TRUE ~ "Other"
        )
      )
    
    if ("cumul_30_days_pill" %in% colnames(data)) {
      data <- data %>%
        mutate(
          dbs_range_check_pill = case_when(
            # Match
            cumul_30_days_pill >= 0  & cumul_30_days_pill <= 6   &
              .data[[dbs_col]] >= 0    & .data[[dbs_col]] < 350  ~ 0,
            cumul_30_days_pill >= 7  & cumul_30_days_pill <= 15  &
              .data[[dbs_col]] >= 350  & .data[[dbs_col]] < 700  ~ 0,
            cumul_30_days_pill >= 16 & cumul_30_days_pill <= 27 &
              .data[[dbs_col]] >= 700  & .data[[dbs_col]] < 1250 ~ 0,
            cumul_30_days_pill >= 28 &
              .data[[dbs_col]] >= 1250                           ~ 0,
            
            # Underestimate (DBS < expected)
            cumul_30_days_pill >= 7  & .data[[dbs_col]] < 350   ~ 1,
            cumul_30_days_pill >= 16 & .data[[dbs_col]] < 700   ~ 1,
            cumul_30_days_pill >= 28 & .data[[dbs_col]] < 1250  ~ 1,
            
            # Overestimate (DBS > expected)
            cumul_30_days_pill <= 6  & .data[[dbs_col]] >= 350  ~ -1,
            cumul_30_days_pill <= 15 & .data[[dbs_col]] >= 700  ~ -1,
            cumul_30_days_pill <= 27 & .data[[dbs_col]] >= 1250 ~ -1,
            
            TRUE ~ NA_real_
          )
        )
    }
    
    data <- data %>%
      filter(DBS_category_pill_org != "Other")
    
    data$DBS_category_pill_org <- factor(
      data$DBS_category_pill_org,
      levels = c("0-349", "350-699", "700-1249", "≥1250")
    )
  }
  return (data)
}

get.dbs.summary.nondaily <- function(data,
                                     dbs_col = "DBS_TFVDP_simul",
                                     sex_col = "cumul_30_days_sex") {
  
  if (!dbs_col %in% colnames(data)) return(data)
  
  data <- data %>%
    mutate(
      # 1. 70:30 rate value applied (original: 250, 450, 700, 950 for 50:50 from LDMT_Guidance)
      DBS_category_sex_org = case_when(
        .data[[dbs_col]] >= 0   & .data[[dbs_col]] < 220 ~ "0-219",
        .data[[dbs_col]] >= 220 & .data[[dbs_col]] < 400 ~ "220-399",
        .data[[dbs_col]] >= 400 & .data[[dbs_col]] < 600 ~ "400-599",
        .data[[dbs_col]] >= 600 & .data[[dbs_col]] < 830 ~ "600-829",
        .data[[dbs_col]] >= 830                          ~ "≥830",
        TRUE ~ "Other"
      )
    )
  
  # 2. Range Check)
  if (sex_col %in% colnames(data)) {
    data <- data %>%
      mutate(
        dbs_range_check_sex = case_when(
          
          # [match (0)] :
          .data[[sex_col]] == 0 & .data[[dbs_col]] < 220 ~ 0,
          .data[[sex_col]] == 1 & .data[[dbs_col]] >= 220 & .data[[dbs_col]] < 400 ~ 0,
          .data[[sex_col]] == 2 & .data[[dbs_col]] >= 400 & .data[[dbs_col]] < 600 ~ 0,
          .data[[sex_col]] == 3 & .data[[dbs_col]] >= 600 & .data[[dbs_col]] < 830 ~ 0,
          .data[[sex_col]] >= 4 & .data[[dbs_col]] >= 830                          ~ 0,
          
          # [Under-reporting / Non-adherence (1)] :
          .data[[sex_col]] >= 1 & .data[[dbs_col]] < 220 ~ 1,
          .data[[sex_col]] >= 2 & .data[[dbs_col]] < 400 ~ 1,
          .data[[sex_col]] >= 3 & .data[[dbs_col]] < 600 ~ 1,
          .data[[sex_col]] >= 4 & .data[[dbs_col]] < 830 ~ 1,
          
          # [Over-reporting / White-coat (-1)] : 
          .data[[sex_col]] == 0 & .data[[dbs_col]] >= 220 ~ -1,
          .data[[sex_col]] <= 1 & .data[[dbs_col]] >= 400 ~ -1,
          .data[[sex_col]] <= 2 & .data[[dbs_col]] >= 600 ~ -1,
          .data[[sex_col]] <= 3 & .data[[dbs_col]] >= 830 ~ -1,
          
          TRUE ~ NA_real_
        )
      )
  }
  
  # 기타 값 제외 및 팩터 순서 지정
  data <- data %>%
    filter(DBS_category_sex_org != "Other")
  
  data$DBS_category_sex_org <- factor(
    data$DBS_category_sex_org,
    levels = c("0-219", "220-399", "400-599", "600-829", "≥830")
  )
  
  data
}
# Subfunction to transform data to long format and arrange categories correctly
pill.count.flatten <- function(recent.pill.activity) {
  recent.pill.activity_long <- recent.pill.activity %>%
    pivot_longer(cols = starts_with("percent"), names_to = "category", values_to = "percentage") %>%
    mutate(category = factor(category, levels = c("percent_less_than_2", "percent_between_2_and_3", "percent_between_4_and_6", "percent_greater_or_equal_7"))) %>%
    arrange(pub_id, interval, category) %>%
    group_by(pub_id, interval) %>%
    mutate(ymin = cumsum(lag(percentage, default = 0)),
           ymax = cumsum(percentage)) %>%
    ungroup()
  
  return(recent.pill.activity_long)
}

# Read multiple files to single file
read.multi.pill.outcomes <- function(path, pattern) {
  file_list <- list.files(path, pattern, full.names = TRUE)
  combined_outcomes <- list()
  # Loop through each file and read the RDS data
  for (file_name in file_list) {
    outcomes <- readRDS(file_name)
    combined_outcomes <- c(combined_outcomes, outcomes)
  }
  return(combined_outcomes)
}

# Function to find unit or LLOQ given one or two key types
find.measure <- function(measures, outcome_type, key1, key_type1, key2 = NA, key_type2 = NA) {
  single_measure <- function(measures, outcome_type, key1, key_type1, key2, key_type2) {
    for (measure in measures) {
      if (measure[[key_type1]] == key1 && (is.na(key2) || measure[[key_type2]] == key2)) {
        return(measure[[outcome_type]])
      }
    }
    return(NA)  # Return NA if no match is found
  }
  # Vectorized version using mapply
  return(mapply(function(k1, k2) single_measure(measures, outcome_type, k1, key_type1, k2, key_type2), key1, key2))
}

# Subfunction to organize results
tidy.ind.multi.pill.outcomes <- function(ind.multi.pill.outcomes, ct.data, measures){
  
  # Combine the list of data frames into a single data frame
  simul_df <- rbindlist(lapply(seq_along(ind.multi.pill.outcomes), function(i) {
    df <- ind.multi.pill.outcomes[[i]]
    df$pub_id <- names(ind.multi.pill.outcomes)[i]
    return(df)
  }), fill = TRUE)   # fill=TRUE: 0-dose individuals yield an empty/degenerate outcome
                     # (no simulation), which would otherwise break rbindlist on column count.
  
  simul_df <- simul_df %>%
    mutate(time_days = time / 24,
           drug = find.measure(measures, 'drug', state,'state')) %>%
    select(pub_id, drug, state, time, time_days, q50, q25, q75)
  
  # Need to remove some duplicated simulations
  simul_df <- simul_df %>%
    arrange(pub_id, drug, state, time) %>%
    distinct(pub_id, drug, state, time, .keep_all = TRUE)
  
  # Modify clnical data
  clinical_data <- ct.data %>%
    filter(!is.na(conc)) %>%
    mutate(time = event_relative_hours,
           time_days = event_relative_hours / 24,
           state = find.measure(measures, 'state', drug, 'drug', spcode, 'spcode')) %>%
    filter(!is.na(state)) %>% # remove untrackable drug compartments
    select(pub_id, drug, state, time, time_days, conc)
  
  return (list(simul_df=simul_df,clinical_data=clinical_data))
}

# Get desired simulation outcomes on select dates
get.select.simul.outcomes <- function(ct.data, collect.dates, simul.outcomes) {
  # Merge clinical.outcomes with simul.outcomes
  pub_id.info <- ct.data %>%
    arrange(pub_id) %>%
    distinct(pub_id, .keep_all = TRUE) %>%
    select(pub_id, RANarm)
  
  merged.outcomes <- simul.outcomes %>%
    left_join(pub_id.info, by = "pub_id") %>%
    inner_join(collect.dates, by = c("pub_id", "time" = "event_relative_hours"), relationship = "many-to-many") %>%
    mutate(time_days = time/24)
  
  return(merged.outcomes)
}

# Calculate the simulation-clinical difference for each drug (or compartment)
get.diffs.by.drugs <- function(ct.data, clinical.outcomes, simul.outcomes, measures, drug, days=NULL){
  # Function to find the closest value and the difference
  find_closest <- function(conc, q50, q25, q75) {
    values <- c(q50, q25, q75)
    names(values) <- c("rep", "lower", "upper")
    closest_value <- values[which.min(abs(values - conc))]
    which_used <- names(closest_value)
    if (conc >= q25 & conc <= q75) {
      abs_difference <- 0
      rel_difference <- 0
      log_difference <- 0
    } else {
      abs_difference <- abs(closest_value - conc)
      rel_difference <- abs(closest_value - conc) / (conc)
      log_difference <- abs(log(closest_value / conc))
    }
    return(data.frame(abs_difference = abs_difference, rel_difference = rel_difference, log_difference = log_difference, which_used = which_used, closest_value = closest_value))
  }
  
  # Get dates first
  collect.dates <- ct.data %>%
    select(pub_id, TYPE, event_relative_hours) %>%
    filter(TYPE %in% c('data collection')) %>%
    distinct()
  
  # If clinical.outcomes has zero rows, tidy simul.outcomes and return
  if (nrow(clinical.outcomes) == 0) {
      # Get dates first
      target_collect <- c(26*24, 82*24, 167*24)
      
      collect.dates <- ct.data %>%
        group_by(pub_id) %>%
        summarize(event_relative_hours = list(target_collect)) %>%
        unnest(cols = c(event_relative_hours))
    
    print(collect.dates)
    
    # Get outcomes with cleaned version
    merged.outcomes <- get.select.simul.outcomes(ct.data, collect.dates, simul.outcomes)
    
    # Group by pub_id and aggregate differences and which_used as vectors
    agg.outcomes <- merged.outcomes %>%
      group_by(pub_id, drug, state) %>%
      summarize(
        RANarm = first(RANarm),
        mean_simul = mean(q50, na.rm = TRUE),
        vals = list(q50),
      ) %>%
      ungroup()
    
    agg.outcomes <- agg.outcomes %>%
      mutate(across(where(is.list), ~ sapply(., toString)))
  }
  else {
    # Get outcomes with cleaned version
    merged.outcomes <- get.select.simul.outcomes(ct.data, collect.dates, simul.outcomes)
    
    # Merge clinical.outcomes with simul.outcomes with LLOQ accounted
    merged.outcomes <- merged.outcomes %>%
      left_join(clinical.outcomes, by = c("pub_id", "drug", "state", "time_days")) %>%
      select(drug, state, RANarm, pub_id, time_days, conc, q50, q25, q75, TYPE) %>%
      group_by(drug, state) %>%
      mutate(
        LLOQ = find.measure(measures, 'LLOQ', drug, 'drug', state, 'state'),
        conc = ifelse(conc <= LLOQ, LLOQ, conc),
        q50 = coalesce(q50, LLOQ),
        q25 = coalesce(q25, LLOQ),
        q75 = coalesce(q75, LLOQ)
      ) %>%
      ungroup()
    
    # Compare with clinical values
    merged.outcomes <- merged.outcomes %>%
      left_join(merged.outcomes %>%
                  filter(!is.na(conc)) %>%
                  rowwise() %>%
                  mutate(result = list(find_closest(conc, q50, q25, q75))) %>%
                  unnest_wider(result), by = names(merged.outcomes))
    
    # Group by pub_id and aggregate differences and which_used as vectors
    agg.outcomes <- merged.outcomes %>%
      filter(!is.na(conc)) %>%
      group_by(pub_id, drug, state) %>%
      summarize(
        RANarm = first(RANarm),
        mean_clinic = mean(conc, na.rm = TRUE),
        mean_simul = mean(q50, na.rm = TRUE),
        mean_closest = mean(closest_value, na.rm = TRUE),
        mean_log_differences = mean(log_difference, na.rm = TRUE),
        mean_abs_differences = mean(abs_difference, na.rm = TRUE),
        mean_rel_differences = mean(rel_difference, na.rm = TRUE),
        concs = list(conc),
        vals = list(q50),
        abs_differences = list(abs_difference),
        rel_differences = list(rel_difference),
        log_differences = list(log_difference),
        which_used = list(which_used)
      ) %>%
      ungroup()
    
    agg.outcomes <- agg.outcomes %>%
      mutate(across(where(is.list), ~ sapply(., toString)))
  }
  return (list(agg.outcomes=agg.outcomes,merged.outcomes=merged.outcomes))
}

# Get difference between clinical and simulation outcomes
get.diffs <- function(ct.data, clinical.outcomes, simul.outcomes, measures, save = FALSE) {
  
  # Get unique drugs from both clinical and simulation outcomes
  unique.drugs <- unique(c(unique(clinical.outcomes$drug), unique(simul.outcomes$drug)))
  
  # Initialize lists to store aggregated and merged outcomes
  agg.outcomes.list <- list()
  merged.outcomes.list <- list()
  
  # Loop over each unique drug
  for (drug_ in unique.drugs) {
    results <- get.diffs.by.drugs(ct.data, clinical.outcomes %>% filter(drug == drug_),
                                  simul.outcomes %>% filter(drug == drug_), measures, drug_)
    agg.outcomes.list[[drug_]] <- results$agg.outcomes
    merged.outcomes.list[[drug_]] <- results$merged.outcomes
  }
  # Combine the outcomes for all drugs
  agg.outcomes <- bind_rows(agg.outcomes.list)
  merged.outcomes <- bind_rows(merged.outcomes.list)
  
  if (save) {
    write.csv(agg.outcomes, file = paste0(path, "/", loc, "_", type, "_agg.csv"), row.names = FALSE)
    write.csv(merged.outcomes, file = paste0(path, "/", loc, "_", type, "_all.csv"), row.names = FALSE)
  }
  
  return(list(agg.outcomes = agg.outcomes, merged.outcomes = merged.outcomes))
}

# Reorder data
reorder.cols <- function(combined_data) {
  suffixes <- c("_clinic", "_clinic_adj", "_simul", "_log_diff")
  existing_cols <- colnames(combined_data)
  dynamic_cols <- unique(gsub("(_clinic$|_clinic_adj$|_simul$|_log_diff$)", "", 
                              colnames(combined_data)[grepl("(_clinic$|_clinic_adj$|_simul$|_log_diff$)", colnames(combined_data))]))
  dynamic_ordered_cols <- unlist(lapply(dynamic_cols, function(prefix) {
    existing_cols[grepl(paste0(prefix, "_(clinic|clinic_adj|simul|log_diff)$"), existing_cols)]
  }))
  # Get dynamic columns with suffixes and place them at the end
  ordered_cols <- c(setdiff(existing_cols, dynamic_ordered_cols), dynamic_ordered_cols)
  
  # Select columns in the ordered sequence
  return (combined_data %>% select(all_of(ordered_cols)))
}
