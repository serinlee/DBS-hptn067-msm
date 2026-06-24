## Tidy simulation results and compare with clinical outcomes. Also plot outcomes (but this one is old so may not work well)

source("R/util.R")
source("R/plot.R")

# Analyze and tidy outcomes
run_analysis <- function(loc, type) {
  # Store attributes
  library(zoo)
  library(purrr)
  path <- paste0("HPTN067/Results_", loc)
  pattern <- paste0(loc, "_", type, "_multi_pill_output_.*\\.rds$")
  
  # Load Data
  source(paste0("HPTN067/param.hptn067.", type, ".R"))
  ind_multi_pill_outcomes <- readRDS(paste0(path, "/", loc, "_", type, "_multi_pill_output.rds"))
  
  # Tidy Results
  dosing_dir <- paste0("HPTN067/Data/HPTN067_cleaned_", loc, ".csv")
  ct.data <- get.dosing.schedules.from.ct(dosing_dir, measures)$ct.data
  final.outcomes <- tidy.ind.multi.pill.outcomes(ind_multi_pill_outcomes, ct.data, measures)
  simul.outcomes <- final.outcomes$simul_df
  clinical.outcomes <- final.outcomes$clinical_data
  
  # Calculate differences between simulation and clinical outcomes
  diff.outcomes <- get.diffs(ct.data, clinical.outcomes, simul.outcomes, measures, save = FALSE)
  agg.outcomes <- diff.outcomes$agg.outcomes
  all.outcomes <- diff.outcomes$merged.outcomes
  
  # Return results as a list
  list(
    loc = loc,
    type = type,
    ct.data = ct.data,
    simul.outcomes = simul.outcomes,
    clinical.outcomes = clinical.outcomes,
    agg.outcomes = agg.outcomes,
    all.outcomes = all.outcomes
  )
}

## Plot function (may not work with recent version)
plot_data <- function(analysis_results, plot_drug = 'TFVDP', plot_option = "all", select_pubid_order = NULL, plot_type = NULL) {
  # Specify plot types and path
  path <- paste0("HPTN067/Results_", analysis_results$loc)
  if (is.null(plot_type)){
    plot_type <- analysis_results$type
  }
  
  # Specify pubid order 
  if (is.null(select_pubid_order)) {
    select_pubid_order <- analysis_results$agg.outcomes$pub_id %>% 
                          unique() %>%
                          sort()
  }

  select_pubid_order_all <- unique(c(select_pubid_order, setdiff(unique(analysis_results$recent.pill.activity$pub_id), select_pubid_order)))
  
  # Choose outcomes to plot 
  select.ct.outcomes <- analysis_results$all.outcomes %>% filter(drug == plot_drug)
  select.simul.outcomes <- analysis_results$simul.outcomes %>% filter(drug == plot_drug)
  
  if (plot_option %in% c("all", "ind.outcomes")) {
    # Individual Outcomes Plot
    plot.ind.multi.pill.outcomes(select.simul.outcomes, select.ct.outcomes, ylab = paste0(plot_type, ' conc'),
                                 filepath= paste0(path, "/", analysis_results$loc, "_", plot_type, '.png'),
                                 pub_id_order=select_pubid_order, is_log_scaled = FALSE)
    plot.ind.multi.pill.outcomes(select.simul.outcomes, select.ct.outcomes, ylab = paste0(plot_type, ' conc'),
                                 filepath= paste0(path, "/", analysis_results$loc, "_", plot_type, '_log.png'),
                                 pub_id_order=select_pubid_order, is_log_scaled = TRUE)
  }
  
  if (plot_option %in% c("all", "recent.pill")) {
    # Recent Pill Activity Plot
    plot.recent.pill.activity(analysis_results$recent.pill.activity, analysis_results$ct.data, plot_drug, paste0(path, "/", analysis_results$loc, "_min_pill.png"), pub_id_order=select_pubid_order_all, 
                              title_="Minimum 7-day pill counts per 4 weeks", ylab_='Pill counts', plot_option = "min")
    recent.pill.activity_long <- pill.count.flatten(analysis_results$recent.pill.activity)
    plot.recent.pill.activity(recent.pill.activity_long, analysis_results$ct.data, plot_drug, paste0(path, "/", analysis_results$loc, "_cat_pill.png"), pub_id_order=select_pubid_order_all, 
                              title_="Percentage of 7-day pill counts per 4 weeks", ylab_='Percentage', plot_option = "category")
  }
  
  if (plot_option %in% c("all", "density")) {
    # Density Plot
    select.agg.outcomes <- analysis_results$agg.outcomes %>% filter(drug == plot_drug)
    ggplot(select.agg.outcomes, aes(x = (mean_log_differences))) +
      geom_density(fill = "lightblue", alpha = 0.5) +
      labs(title = "Average Log Differences",
           x = "Mean Log Differences",
           y = "Density") +
      theme_minimal() +
      #ylim(0, 1) +
      xlim(0, 5)
    ggsave(paste0(path, "/", analysis_results$loc, "_",plot_drug,"_density.png"))
  }
}
