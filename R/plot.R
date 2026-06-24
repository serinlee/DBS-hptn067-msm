## File: plot.R
## Description: Contains plotting functions for clinical and simulation outputs.
## NOTE: These are not used very often. May be refactored in future versions.

reorder.pub.id <- function(data, pub_id_order) {
  if (!is.null(pub_id_order) && length(pub_id_order) >= 1) {
    data <- data %>%
      mutate(pub_id = factor(pub_id, levels = pub_id_order)) %>%
      arrange(pub_id)
  }
  return(data)
}

plot.outcomes <- function(target_outcomes, xlim = NULL, ylim = NULL, is_log_scaled = FALSE, CI = TRUE, unit = '', by_regimen = FALSE, by_drug= FALSE, time_unit = 'h') {
  # Convert time to the appropriate unit
  if (time_unit == 'd') {
    target_outcomes$time <- target_outcomes$time / 24
    x_label <- "Time (days)"
  } else {
    x_label <- "Time (hours)"
  }
  
  # Base plot
  base_plot <- ggplot(target_outcomes, aes(x = time, y = rep_value)) +
    geom_line(size = 0.5) +
    labs(y = paste0("Concentration (", unit, ")"), x = x_label) +
    theme_minimal() + 
    theme(panel.background = element_rect(fill = "transparent", colour = NA),
          plot.background = element_rect(fill = "transparent", colour = NA),
          panel.border = element_blank(),
          legend.background = element_rect(fill = "transparent", colour = NA),
          legend.key = element_rect(fill = "transparent", colour = NA))
  
  # Add aesthetics based on regimen or drug
  if (by_regimen) {
    base_plot <- base_plot + aes(color = Regimen)
    if (CI) base_plot <- base_plot + geom_ribbon(aes(ymin = lower_bound, ymax = upper_bound, fill = Regimen), alpha = 0.2, size = 0.1)
  } else if (by_drug) {
    base_plot <- base_plot + aes(color = drug)
    if (CI) base_plot <- base_plot + geom_ribbon(aes(ymin = lower_bound, ymax = upper_bound, fill = drug), alpha = 0.2, size = 0.1)
  } else{
    if (CI) base_plot <- base_plot + geom_ribbon(aes(ymin = lower_bound, ymax = upper_bound), alpha = 0.2, size = 0.1)
  }
  
  # Add coordinate limits if specified
  if (!is.null(xlim) || !is.null(ylim)) base_plot <- base_plot + coord_cartesian(xlim = xlim, ylim = ylim)
  
  # Apply log scale if specified
  if (is_log_scaled) base_plot <- base_plot + scale_y_log10() + annotation_logticks(sides = "l")
  
  base_plot
}

plot.ind.multi.pill.outcomes <- function(simul.outcomes, ct.outcomes=NA, ylab='', filepath='plot', pub_id_order=NA, CI=TRUE, is_log_scaled=FALSE){
  
  # reorder if needed
  simul.outcomes <- reorder.pub.id(simul.outcomes, pub_id_order) %>%
    filter(!is.na(pub_id))
  
  # Create the plot
  num_plots <- length(unique(simul.outcomes$pub_id))
  ncol <- ceiling(sqrt(num_plots))
  nrow <- ceiling(num_plots / ncol)
  
  base_plot <- ggplot(simul.outcomes, aes(x = time_days, y = rep_value, color = pub_id)) +
    geom_line(size=0.5) +
    labs(title = "Simulated vs. Clinical data",
         x = "Days",
         y = ylab) +
    theme_minimal() +
    theme(panel.background = element_rect(fill = "white", color = NA),
          legend.position="none") +
    facet_wrap(~ pub_id, ncol = ncol, scales = "fixed", drop = FALSE)
  
  if (CI) {
    base_plot <- base_plot + geom_ribbon(aes(ymin = lower_bound, ymax = upper_bound, fill=pub_id), alpha = 0.2, size = 0.1)
  }  
  if (is_log_scaled) {
    library(scales)
    base_plot <- base_plot +  scale_y_continuous(trans = log_trans())
    # custom_breaks <- exp(seq(log(2.5), log(500), length.out = 5))
    # custom_labels <- round(log(custom_breaks), 0) # Label as the natural log values
    #breaks = custom_breaks, labels = custom_labels)
  }
  if (!is.null(ct.outcomes) && length(ct.outcomes) > 1) {
    ct.outcomes <- reorder.pub.id(ct.outcomes, pub_id_order)
    sex.outcomes <- ct.outcomes %>% 
      filter(TYPE == 'sexA' | TYPE == 'sexV') 
    #base_plot <- base_plot + geom_vline(data = sex.outcomes, aes(xintercept = time_days), color = "blue", size = 0.1)
    base_plot <- base_plot + geom_point(data = ct.outcomes, aes(x = time_days, y = conc), shape = 4, size = 1.5, color = "black",  stroke = 1.5)
    
  }
  
  # If you want to save the plot to a file, use ggsave
  ggsave(paste0(filepath), base_plot, width = ncol*2.5, height = nrow*1.5)
  #return(base_plot)
}

plot.recent.pill.activity <- function(recent.pill.activity, ct.data, plot_drug, filepath, title_, ylab_, pub_id_order=NA, plot_option=c("min", "category")){
  num_plots <- length(unique(recent.pill.activity$pub_id))
  ncol <- ceiling(sqrt(num_plots))
  nrow <- ceiling(num_plots / ncol)
  
  data.collection.points <- ct.data %>%
    filter(TYPE == "data collection" & drug == plot_drug) %>%
    select(pub_id, event_relative_days, conc) %>%
    mutate(interval_start= event_relative_days, interval_end = event_relative_days,
           conc = conc/max(conc)*(if(plot_option == "category") 100 else 7)) # make secondary axis myself
  
  # Reorder if needed
  recent.pill.activity <- reorder.pub.id(recent.pill.activity, pub_id_order)
  data.collection.points <- reorder.pub.id(data.collection.points, pub_id_order)
  
  # Create the bar chart based on the chosen option
  if (plot_option == "category") {
    barplot <- ggplot(recent.pill.activity, aes(xmin = interval_start, xmax = interval_end + 1, ymin = ymin, ymax = ymax, fill = category)) +
    scale_fill_manual(values = c("percent_less_than_2" = "red", "percent_between_2_and_3" = "orange", "percent_between_4_and_6" = "yellow", "percent_greater_or_equal_7" = "green"))
  } else {
    barplot <- ggplot(recent.pill.activity, aes(xmin = interval_start, xmax = interval_end + 1, ymin = 0, ymax = min_pill_count)) +
      geom_hline(yintercept = c(2, 4, 7), color = "darkblue", linetype = 'dashed') +
      scale_y_continuous(breaks = c(2, 4, 7), labels = c("2", "4", "7"))
  }
  barplot <- barplot +
    geom_rect(alpha = 0.5) +
    geom_point(data = data.collection.points, aes(x = interval_start, y = conc), color = 'black', size = 2, shape = 4, inherit.aes = FALSE, stroke = 1.5) +
    facet_wrap(~ pub_id) + 
    labs(title = title_,
         x = "Day",
         y = ylab_) +
    ggplot2::theme_minimal() +
    theme(legend.position = "top",
          panel.background = element_rect(fill = "white", color = NA)) +
    scale_x_continuous(breaks = seq(0, max(recent.pill.activity$interval_end), by = 28), minor_breaks = NULL)
  # Save the plot
  ggsave(paste0(filepath), plot = barplot, width = ncol*2.5, height = nrow*1.5)
}


custom_sort <- function(data, sort_by = "pill") {
  if (sort_by == "pill") {
    data %>%
      group_by(DBS_category_pill_org) %>%
      arrange(
        DBS_category_pill_org,
        case_when(
          DBS_category_pill_org == "0-349" ~ 1,
          DBS_category_pill_org == "350-699" ~ desc(percent_between_2_and_3),
          DBS_category_pill_org == "700-1249" ~ desc(percent_between_4_and_6),
          DBS_category_pill_org == "1250+" ~ desc(percent_greater_or_equal_7),
          TRUE ~ NA_real_
        ),
        desc(percent_less_than_2),
        desc(percent_between_2_and_3),
        desc(percent_between_4_and_6),
        desc(percent_greater_or_equal_7)
      ) %>%
      ungroup()
  }
}
