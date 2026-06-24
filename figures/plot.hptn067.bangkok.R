dir.create("figures/output", recursive = TRUE, showWarnings = FALSE)  # generated figures land here
## Plot figures based on results from analysis.hptn067.bangkok.R

# Init setting ####
library(dplyr)
library(ggplot2)
library(patchwork)
library(grid)

source("R/util.R")
source("R/plot.R")

#=== 2. Load processed data ===#
results_dir <- "HPTN067/Results_bangkok"
summary_by_data  <- readRDS(file.path(results_dir, "summary_by_data_floor.rds"))
summary_by_sex   <- readRDS(file.path(results_dir, "summary_by_sex_floor.rds"))
sex_data        <- readRDS(file.path(results_dir, "sex_data_floor.rds"))

## Init setting by day #####
plot_results <- custom_sort(summary_by_data) %>%
  filter(interval_start >0) %>%
  arrange(DBS_category_pill_org, desc(percent_less_than_2), desc(percent_between_2_and_3), desc(percent_between_4_and_6)) %>%
  mutate(avg_pill_per_30days = avg_pill_per_week*30/7,
         Regimen = ifelse(RANarm =='daily usage','Daily','Non-daily'), 
         interval_start_label = case_when(
           interval_start == 0  ~ 'Week 10',
           interval_start == 26 ~ 'Week 18',
           interval_start == 82 ~ 'Week 30',
           TRUE                 ~ as.character(interval_start)
         ) %>%
           factor(levels = c('Week 10','Week 18','Week 30'))
  )

# Convert to long format for stacked bar plots
summary_long <- plot_results %>%
  group_by(DBS_category_pill_org) %>%
  mutate(row_number = row_number()) %>%
  group_by(Regimen, DBS_category_pill_org, interval_start_label) %>%
  mutate(local_row_number = row_number()) %>%
  ungroup() %>%
  pivot_longer(
    cols = starts_with('percent_'),
    names_to = 'category',
    values_to = 'percentage'
  )

# Add placeholder to ensure all factor levels appear in Week 30 Non-daily
placeholder <- expand.grid(
  Regimen              = "Non-daily",
  interval_start_label = "Week 30",
  DBS_category_pill_org = "≥1250",
  category             = c("percent_less_than_2", "percent_between_2_and_3", "percent_between_4_and_6", "percent_greater_or_equal_7"),
  percentage           = 0,
  stringsAsFactors     = FALSE
)
placeholder$local_row_number <- 1
summary_long <- bind_rows(summary_long, placeholder) %>%
  mutate(
    DBS_category_pill_org = factor(
      DBS_category_pill_org,
      levels = c("0-349", "350-699", "700-1249", "≥1250")
    )
  )
summary_long$category <- factor(summary_long$category,
                                        levels = c("percent_greater_or_equal_7",
                                                   "percent_between_4_and_6",
                                                   "percent_between_2_and_3",
                                                   "percent_less_than_2"))

#=== 4. Define color bins for plots ===#
background_colors <- tibble(
  DBS_category_pill_org = factor(
    c('0-349','350-699','700-1249','≥1250'),
    levels = c('0-349','350-699','700-1249','≥1250')
  ),
  xmin = c(-0.5, 7, 16, 27),
  xmax = c(6.9, 15.9, 26.9, Inf),
  fill = c('#D73027','#FFD700','#1FBBAF','#4575B4'),
  label = c('0-6','7-15','16-27','28+')
)

background_7d <- tibble(
  DBS_category_pill_org = background_colors$DBS_category_pill_org,
  xmin = c(-0.5,1.5,3.5,6.5),
  xmax = c(1.9,3.9,6.9,Inf),
  fill = background_colors$fill
)

# Add cumulative bin for 30-day counts
plot_results2 <- plot_results %>%
  mutate(
    cumul_bin = cut(
      cumul_30_days_pill,
      breaks = c(-Inf, 6, 15, 27, Inf),
      labels = background_colors$label,
      right  = TRUE
    ),
    cumul_bin = factor(cumul_bin, levels = background_colors$label)
  )

## Init setting by sex acts #####
plot_results_sex <- (sex_data) %>%
  filter(event_relative_days > 26) %>% # Remove Week 10 snapshot results
  arrange(DBS_category_pill_org, DBS_TFVDP_simul) %>%
  mutate(Regimen = ifelse(RANarm =='daily usage','Daily','Non-daily'))

# Plot snapshots
summary_long_sex <- custom_sort(summary_by_sex) %>%
  filter(event_relative_days > 26, total_sex_acts > 0) %>%
  arrange(DBS_category_pill_org,
          desc(percent_less_than_2),
          desc(percent_between_2_and_3),
          desc(percent_between_4_and_6)) %>%
  mutate(Regimen = if_else(RANarm=='daily usage','Daily','Non-daily')) %>%
  group_by(DBS_category_pill_org) %>%
  mutate(row_number = row_number()) %>%
  group_by(Regimen, DBS_category_pill_org, interval_start_label) %>%
  mutate(local_row_number = row_number()) %>%
  ungroup() %>%
  pivot_longer(
    cols = starts_with('percent_'),
    names_to = 'category',
    values_to = 'percentage'
  ) %>%
  bind_rows(placeholder) %>%
  mutate(category = factor(category, levels = levels(summary_long$category)),
         DBS_category_pill_org = factor(DBS_category_pill_org, levels = c("0-349", "350-699", "700-1249", "≥1250"))
  )

# Main Figures #####
# 30 day plot ####
library(ggh4x)
cumul_30_days <- ggplot(plot_results2, aes(x = cumul_30_days_pill)) +
  
  # background bands (no legend)
  geom_rect(
    data = background_colors, inherit.aes = FALSE,
    aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf, fill = label),
    alpha = 0.3,
    show.legend = FALSE
  ) +
  
  # histogram, filling by our new factor
  geom_histogram(
    aes(fill = cumul_bin), 
    binwidth = 1, color = "black", alpha = 0.7
  ) +
  
  # facet
  facet_wrap(~DBS_category_pill_org, scales = "free_y", nrow = 1) +
  # manual scale keyed off the same labels
  scale_fill_manual(
    name   = "30-day dosing",
    values = setNames(background_colors$fill, background_colors$label),
    drop   = FALSE       # show all four bins even if one happens to be empty
  ) +
  
  labs(
    title = "DBS Category",
    x     = "Cumulative 30-Day Dosing",
    y     = "Count"
  ) +
  theme_minimal() +
  theme(
    legend.position  = "bottom",
    plot.title      = element_text(size = 18, hjust = 0.5),
    strip.text      = element_text(size = 16),
    axis.title      = element_text(size = 16),
    axis.text       = element_text(size = 14),
    legend.title    = element_text(size = 16),
    legend.text     = element_text(size = 14),
    panel.background = element_rect(fill = "#F5F5F5", color = NA)
  )

print(cumul_30_days)

# Min 7 day plot ####
min_7_count <- ggplot(plot_results, aes(x = min_pill_count)) +
  # Add background colors based on DBS_category_pill_org
  geom_rect(data = background_7d, aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf, fill = fill),
            alpha = 0.3, inherit.aes = FALSE) +
  
  # Add histogram with matching colors
  geom_histogram(binwidth = 1, aes(fill = ifelse(min_pill_count <= 1.5, background_7d$fill[[1]],
                                                 ifelse(min_pill_count <= 3.5, background_7d$fill[[2]],
                                                        ifelse(min_pill_count <= 6.5, background_7d$fill[[3]],background_7d$fill[[4]])))),
                 color = "black", alpha = 0.7) +
  
  # Facet wrap by DBS_category_pill_org
  facet_wrap(~DBS_category_pill_org, scales = "free_y", nrow = 1) +
  
  # Set x-axis breaks from 0 to 7
  scale_x_continuous(breaks = 0:7) +
  # Labels and title
  labs(title = "",
       x = "Minimum 7-day dosing",
       y = "Count",
       fill = "Estimated pill frequency") +
  scale_fill_identity() +
  theme_minimal() +
  theme(
    plot.title      = element_text(size = 18, hjust = 0.5),
    strip.text      = element_text(size = 16),
    axis.title      = element_text(size = 16),
    axis.text       = element_text(size = 14),
    legend.title    = element_text(size = 16),
    legend.text     = element_text(size = 14),
    panel.background = element_rect(fill = "#F5F5F5", color = NA),
    legend.position  = "bottom",         # move legend below
    legend.direction = "horizontal",     # horizontal layout
  )

print(min_7_count)

# Weekly distribution plot ####
daily_dist <- ggplot(summary_long, aes(x = row_number, y = percentage, fill = category)) +
  geom_bar(stat = "identity", position = "fill", alpha = 0.9) +  # Increase alpha slightly
  scale_y_continuous(labels = scales::percent) +
  facet_wrap(~DBS_category_pill_org, scales = "free_x", nrow = 1) +
  labs(title = 'DBS Category',
    x = "DBS Snapshot Index",
    y = "Percentage",
       fill = "7-day dosing") +
  scale_fill_manual(values = c("percent_less_than_2" = background_7d$fill[[1]],
                               "percent_between_2_and_3" = background_7d$fill[[2]],
                               "percent_between_4_and_6" = background_7d$fill[[3]],
                               "percent_greater_or_equal_7" = background_7d$fill[[4]]),
                    breaks = c("percent_less_than_2", "percent_between_2_and_3", "percent_between_4_and_6", "percent_greater_or_equal_7"),
                    labels = c("0-1", "2-3", "4-6", "7"),
                    guide = guide_legend(
                      nrow = 1,         # one row
                      ncol = 4,         # four columns
                      byrow = TRUE      # fill by row
                    )) +
  theme_minimal() +
  theme(
    plot.title      = element_text(size = 18, hjust = 0.5),
    strip.text      = element_text(size = 16),
    axis.title      = element_text(size = 16),
    axis.text       = element_text(size = 14),
    legend.title    = element_text(size = 16),
    legend.text     = element_text(size = 14),
    legend.position  = "bottom",         # move legend below
    legend.direction = "horizontal",     # horizontal layout
    plot.background = element_blank(),
    panel.background = element_rect(fill = NA, color = NA))
print(daily_dist)

# Weekly distribution around sex act Plot ####
dist_sex <- ggplot(summary_long_sex, aes(x = row_number, y = percentage, fill = category)) +
  geom_bar(stat = "identity", position = "fill", alpha = 0.9) +  # Increase alpha slightly
  scale_y_continuous(labels = scales::percent) +
  facet_wrap(~ DBS_category_pill_org, scales = "free_x", nrow = 1) +
  labs(
    x = "DBS Snapshot Index",
       y = "Percentage", title = "DBS Category",
       fill = "7-day dosing") +
  scale_fill_manual(values = c("percent_less_than_2" = background_7d$fill[[1]],
                               "percent_between_2_and_3" = background_7d$fill[[2]],
                               "percent_between_4_and_6" = background_7d$fill[[3]],
                               "percent_greater_or_equal_7" = background_7d$fill[[4]]),
                    breaks = c("percent_less_than_2", "percent_between_2_and_3", "percent_between_4_and_6", "percent_greater_or_equal_7"),
                    labels = c("0-1", "2-3", "4-6", "7")) +
  theme_minimal() +
  theme(
    plot.title      = element_text(size = 18, hjust = 0.5),
    strip.text      = element_text(size = 16),
    axis.title      = element_text(size = 16),
    axis.text       = element_text(size = 14),
    legend.title    = element_text(size = 16),
    legend.text     = element_text(size = 14),
    legend.position  = "bottom",         # move legend below
    legend.direction = "horizontal",     # horizontal layout
    plot.background = element_blank(),
    panel.background = element_rect(fill = NA, color = NA))
print(dist_sex)

# PBMC Plot ####
pbmc_threshold <- 16
dbs_threshold <- 700

dose_boxes <- data.frame(
  regimen = c("2 dose/week", "4 doses/week", "7 doses/week"),
  xmin = c(6, 25, 31),
  xmax = c(13, 39, 47),
  y = c(0.25, 0.3, 0.35),
  alpha = c(0.1, 0.15, 0.2),
  fill_col = c("#FFD700", "#66C2A5", "#8DA0CB")
)

manual_colors <- c("0-349"    = "#D73027","350-699"  = "#FFD700","700-1249" = "#1FBBAF", "≥1250"    = "#4575B4")
manual_alpha <- c("Daily"     = 0.5, "Non-daily" = 0.2)

density_plot2 <- ggplot(plot_results_sex, aes(x = pbmc_avg_over_72hrs, fill = DBS_category_pill_org, 
                                              color = DBS_category_pill_org, linetype = Regimen,alpha = Regimen)) +
  geom_density(size=0.7, position = position_identity()) +
  ggh4x::facet_wrap2(~DBS_category_pill_org, nrow = 2, scales = 'free_y', strip.position = "top", axes = "all") +
  scale_fill_manual(values = manual_colors) +
  scale_color_manual(values = manual_colors) +
  scale_alpha_manual(values = manual_alpha) +
  scale_x_continuous(
    breaks = seq(0, 48, by = 8),
    labels = as.character(seq(0, 48, by = 8))
  ) +
  geom_vline(xintercept = pbmc_threshold, linetype = "solid", color = "black") +
  labs(x = expression("PBMC levels (fmol/10"^6*" cells)"), 
       y = "Density (Frequency)",
       fill = "DBS Category",
       color = "DBS Category",
       title = "DBS Category") +
  theme_minimal() +
  theme(
    plot.title      = element_text(size = 18, hjust = 0.5),
    strip.text      = element_text(size = 16),
    axis.title      = element_text(size = 16),
    legend.title    = element_text(size = 16),
    legend.text     = element_text(size = 14),
    strip.placement = "outside",   # Put facet labels outside for clarity
    axis.text.x = element_text(size = 12),
    axis.ticks.x = element_line(),
    panel.spacing = unit(1.5, "lines")  # Increase spacing between rows
    )

print(density_plot2)

# Finally, save plot ####

# Figure 2
ggsave('figures/output/adherence_30days.png', plot = cumul_30_days, dpi = 300,
       width = 10, height = 3)


# Figure 3
p1 <- min_7_count + theme(plot.margin = margin(t = 0, r = 0, b = 0, l = 0),
                          plot.tag = element_text(face = "bold", size = 14),
                          plot.tag.position = c(0.02, 0.85)) + labs(tag = "B")
p2 <- daily_dist  + theme(plot.margin = margin(t = 0, r = 0, b = 0, l = 0),
                          plot.tag = element_text(face = "bold", size = 14),
                          plot.tag.position = c(0.02, 0.9)) + labs(tag = "A")
combined_plot <- p2/p1 +
  plot_layout(ncol = 1,guides = "collect", heights = c(1, 1)) &
  theme(plot.margin = margin(0, 0, 0, 0), legend.position = "bottom")

print(combined_plot)
ggsave('figures/output/adherence_7days_new.png', plot = combined_plot, dpi = 300,
       width = 10, height = 6)


# Figure 4
ggsave('figures/output/effectiveness_pill_new.png', plot = dist_sex, dpi = 300,
       width = 10, height = 3)

# Figure 5
ggsave('figures/output/effectiveness_pbmc_arm_16.png', plot = density_plot2, dpi = 300)


# Supplementary Figures #####
# Suppl - Plot individual results ####
# Convert time units if needed
bangkok_dbs<- readRDS("HPTN067/Results_bangkok/bangkok_dbs.rds")
bangkok_pbmc <- readRDS("HPTN067/Results_bangkok/bangkok_pbmc.rds")
select_data <- readRDS("HPTN067/Results_bangkok/all_data_floor.rds")

bangkok_dbs$simul.outcomes <- bangkok_dbs$simul.outcomes %>%
  mutate(pub_id = as.character(pub_id))  # ensure consistent type

bangkok_pbmc$simul.outcomes <- bangkok_pbmc$simul.outcomes %>%
  mutate(pub_id = as.character(pub_id))  # ensure consistent type

select_data <- select_data %>%
  mutate(pub_id = as.character(pub_id))  # ensure consistent type

plot_dbs_pbmc <- function(pub_id, bangkok_dbs, bangkok_pbmc, select_data,
                          dbs_max = 1000, pbmc_max = 80) {
  simul_sub      <- bangkok_dbs$simul.outcomes %>% filter(pub_id == !!pub_id)
  simul_sub_pbmc <- bangkok_pbmc$simul.outcomes %>% filter(pub_id == !!pub_id & drug == 'TFVDP')
  clinic_pbmc    <- bangkok_pbmc$clinical.outcomes %>% filter(pub_id == !!pub_id & drug == 'TFVDP')
  select_sub     <- select_data %>% filter(pub_id == !!pub_id)
  
  # --- legend  ---
  legend_ymax   <- dbs_max
  legend_ymin   <- dbs_max * 0.75
  legend_height <- legend_ymax - legend_ymin
  y_pill <- legend_ymin + 0.8 * legend_height  # top
  y_sex  <- legend_ymin + 0.6 * legend_height
  y_sim  <- legend_ymin + 0.4 * legend_height
  y_dbs  <- legend_ymin + 0.2 * legend_height  # bottom
  x_sym <- 27
  x_lab <- 27.5
  # PBMC-panel legend y-positions (mirror the DBS panel, scaled to pbmc_max)
  yp_pill <- pbmc_max * 0.95
  yp_sex  <- pbmc_max * 0.90
  yp_sim  <- pbmc_max * 0.85
  yp_msr  <- pbmc_max * 0.80

  # DBS plot
  dbs_plot <- ggplot() +
    geom_line(data = simul_sub, aes(x = time / 24 / 7 + 6, y = q50),
              color = "grey", alpha = 0.6, size = 2) +
    geom_point(data = filter(select_sub, data_collection_dbs == 1),
               aes(x = event_relative_days / 7 + 6, y = DBS_TFVDP_simul),
               shape = 4, size = 6, color = "black", stroke = 1.2) +
    geom_point(data = filter(select_sub, pill_activity == 1),
               aes(x = event_relative_days / 7 + 6, y = 0),
               fill = "#FFD700", size = 2, color = "black", shape = 21) +
    geom_point(data = filter(select_sub, sexA == 1),
               aes(x = event_relative_days / 7 + 6, y = -dbs_max/20),
               color = "#1FBBAF", size = 3, shape = 17) +
    geom_vline(xintercept = c(26/7 + 6, 82/7 + 6, 167/7 + 6), linetype = "dashed") +
    # --- manual legend (white box, drawn on top of the data) ---
    annotate("rect", xmin = x_sym - 1.2, xmax = x_lab + 6,
             ymin = y_dbs - 0.18 * legend_height, ymax = y_pill + 0.18 * legend_height,
             fill = "white", color = "black", linewidth = 0.4) +
    annotate("point", x = x_sym, y = y_pill, shape = 21, fill = "#FFD700",
             color = "black", size = 2) +
    annotate("text",  x = x_lab, y = y_pill, label = "Pill activity",
             hjust = 0, size = 4) +
    annotate("point", x = x_sym, y = y_sex, shape = 17, color = "#1FBBAF", size = 3) +
    annotate("text",  x = x_lab, y = y_sex, label = "Sex", hjust = 0, size = 4) +
    annotate("segment", x = x_sym - 0.4, xend = x_sym + 0.4, y = y_sim, yend = y_sim,
             color = "grey", size = 2, alpha = 0.6) +
    annotate("text",  x = x_lab, y = y_sim, label = "Simulation", hjust = 0, size = 4) +
    annotate("point", x = x_sym, y = y_dbs, shape = 4, color = "black",
             size = 4, stroke = 1.2) +
    annotate("text",  x = x_lab, y = y_dbs, label = "DBS measurement",
             hjust = 0, size = 4) +
    coord_cartesian(ylim = c(-dbs_max/20, dbs_max), xlim = c(6, 32), clip = "off") +
    labs(x = "Week", y = "DBS concentrations\n(fmol/punch)") +
    scale_y_continuous(breaks = seq(0, dbs_max, by = dbs_max/4)) +
    scale_x_continuous(breaks = c(6, 26/7 + 6, 82/7 + 6, 167/7 + 6),
                       labels = c("6", "10", "18", "30")) +
    theme_minimal(base_size = 18) +
    theme(axis.title = element_text(size = 20),
          axis.text  = element_text(size = 16))
  
  # PBMC plot
  pbmc_plot <- ggplot() +
    geom_line(data = simul_sub_pbmc, aes(x = time / 24 / 7 + 6, y = q50),
              color = "#D73027", alpha = 0.3, size = 1) +
    geom_point(data = clinic_pbmc,
               aes(x = time / 24 / 7 + 6, y = conc),
               shape = 4, size = 6, color = "#D73027", stroke = 1.2) +
    geom_point(data = filter(select_sub, pill_activity == 1),
               aes(x = event_relative_days / 7 + 6, y = 0),
               fill = "#FFD700", size = 2, color = "black", shape = 21) +
    geom_point(data = filter(select_sub, sexA == 1),
               aes(x = event_relative_days / 7 + 6, y = -pbmc_max/20),
               color = "#1FBBAF", size = 3, shape = 17) +
    geom_vline(xintercept = c(26/7 + 6, 82/7 + 6, 167/7 + 6), linetype = "dashed") +
    # --- manual legend (white box, drawn on top of the data) ---
    annotate("rect", xmin = x_sym - 1.2, xmax = x_lab + 6,
             ymin = yp_msr - 0.03 * pbmc_max, ymax = yp_pill + 0.03 * pbmc_max,
             fill = "white", color = "black", linewidth = 0.4) +
    annotate("point", x = x_sym, y = yp_pill, shape = 21, fill = "#FFD700",
             color = "black", size = 2) +
    annotate("text",  x = x_lab, y = yp_pill, label = "Pill activity", hjust = 0, size = 4) +
    annotate("point", x = x_sym, y = yp_sex, shape = 17, color = "#1FBBAF", size = 3) +
    annotate("text",  x = x_lab, y = yp_sex, label = "Sex", hjust = 0, size = 4) +
    annotate("segment", x = x_sym - 0.4, xend = x_sym + 0.4, y = yp_sim, yend = yp_sim,
             color = "#D73027", size = 1, alpha = 0.3) +
    annotate("text",  x = x_lab, y = yp_sim, label = "Simulated PBMC", hjust = 0, size = 4) +
    annotate("point", x = x_sym, y = yp_msr, shape = 4, color = "#D73027",
             size = 4, stroke = 1.2) +
    annotate("text",  x = x_lab, y = yp_msr, label = "PBMC measurement", hjust = 0, size = 4) +
    coord_cartesian(ylim = c(-pbmc_max/20, pbmc_max), xlim = c(6, 32), clip = "off") +
    labs(x = "Week",
         y = expression(atop("PBMC levels", "(fmol/10"^6 * " cells)"))) +
    scale_y_continuous(breaks = seq(0, pbmc_max, by = pbmc_max/4)) +
    scale_x_continuous(breaks = c(6, 26/7 + 6, 82/7 + 6, 167/7 + 6),
                       labels = c("6", "10", "18", "30")) +
    theme_minimal(base_size = 18) +
    theme(axis.title = element_text(size = 20),
          axis.text  = element_text(size = 16))
  
  return(list(dbs_plot = dbs_plot, pbmc_plot = pbmc_plot))
}

# Example usage:
#Daily
daily_plots <- plot_dbs_pbmc("2820", bangkok_dbs, bangkok_pbmc, select_data, dbs_max = 2000)
combined_daily <- daily_plots$dbs_plot / daily_plots$pbmc_plot
print(combined_daily)
ggsave("figures/output/Daily-example.png",
       combined_daily,
       width = 8.56,
       height = 7.43,
       dpi = 300)

# Non-daily
nondaily_plots <- plot_dbs_pbmc("186", bangkok_dbs, bangkok_pbmc, select_data, dbs_max = 1500)
combined_nondaily <- nondaily_plots$dbs_plot / nondaily_plots$pbmc_plot
print(combined_nondaily)
ggsave("figures/output/NonDaily-example.png",
       combined_nondaily,
       width = 8.56,
       height = 7.43,
       dpi = 300)

# Suppl - Stratified by regimen and week) ####
bin_levels_30days <- c("0-6", "7-15", "16-27", "28+")
bin_levels_7days  <- c("0-1", "2-3", "4-6", "7+")

plot_results2 <- plot_results2 %>%
  mutate(
    `30-day pill count` = cut(
      cumul_30_days_pill,
      breaks = c(-Inf, 6, 15, 27, Inf),
      labels = bin_levels_30days,
      right = TRUE
    ),
    `7-day pill count` = cut(
      min_pill_count,
      breaks = c(-Inf, 1, 3, 6, Inf),
      labels = bin_levels_7days,
      right = TRUE
    ),
    `30-day pill count` = factor(`30-day pill count`, levels = bin_levels_30days),
    `7-day pill count`  = factor(`7-day pill count`,  levels = bin_levels_7days)
  )

build_final_plot <- function(
    data,
    plot_x,
    fill_var,
    fill_colors,
    background_df = NULL,
    background_fill = NULL,
    facet_var = NULL,
    binwidth = 1,
    x_label = "",
    y_label = "Count",
    title_prefix = "",
    plot_type = "hist"
) {
  # Internal single panel builder
  build_single_plot_hist <- function(sub_data, title_text, show_legend = FALSE) {
    ggplot(sub_data, aes(x = .data[[plot_x]])) +
      {if (!is.null(background_df)) geom_rect(
        data = background_df, inherit.aes = FALSE,
        aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf),
        fill = background_fill, alpha = 0.3)} +
      geom_histogram(
        aes(fill = .data[[fill_var]]),
        binwidth = binwidth,
        color = "black", alpha = 0.7
      ) +
      {if (!is.null(facet_var)) facet_grid(cols = vars(.data[[facet_var]]), scales = "fixed")} +
      scale_fill_manual(
        name   = fill_var,
        values = fill_colors,
        drop   = FALSE,
        guide = if (show_legend) guide_legend(order = 1) else "none"
      ) +
      labs(
        title = title_text,
        x = x_label,
        y = y_label
      ) +
      theme_minimal() +
      theme(
        plot.title       = element_text(size = 14, face = "bold", hjust = 0),
        panel.spacing.y  = unit(2, "lines"),
        strip.text.x     = element_text(size = 12, color = "black"),
        axis.title       = element_text(size = 12),
        axis.text        = element_text(size = 10),
        legend.position  = if (show_legend) "bottom" else "none",
        panel.background = element_rect(fill = "#F5F5F5", color = NA)
      )
  }
  
  # Bar plot builder
  build_single_plot_bar <- function(sub_data, title_text, show_legend = FALSE) {
    ggplot(sub_data, aes(x = local_row_number, y = percentage, fill = .data[[fill_var]])) +
      geom_bar(stat = "identity", position = "fill", alpha = 0.9) +
      scale_y_continuous(labels = scales::percent) +
      {if (!is.null(facet_var)) facet_grid(cols = vars(.data[[facet_var]]), scales = "fixed")} +
      scale_fill_manual(name = '7-day dosing', 
                        values = c("percent_less_than_2" = background_7d$fill[[1]],
                                   "percent_between_2_and_3" = background_7d$fill[[2]],
                                   "percent_between_4_and_6" = background_7d$fill[[3]],
                                   "percent_greater_or_equal_7" = background_7d$fill[[4]]),
                        breaks = c("percent_less_than_2", "percent_between_2_and_3", "percent_between_4_and_6", "percent_greater_or_equal_7"),
                        labels = c("0-1", "2-3", "4-6", "7"),
                        guide = if (show_legend) guide_legend(nrow = 1, byrow = TRUE) else "none"
      ) +
      labs(title = title_text, x = x_label, y = y_label) +
      theme_minimal() +
      theme(
        plot.title      = element_text(size = 14, face = "bold", hjust = 0),
        strip.text.x    = element_text(size = 12),
        axis.title      = element_text(size = 12),
        axis.text       = element_text(size = 10),
        legend.title    = element_text(size = 12),
        legend.text     = element_text(size = 10),
        legend.position = if (show_legend) "bottom" else "none",
        panel.background = element_rect(fill = NA, color = NA)
      )
  }
  
  # Choose the appropriate plotting function
  build_single_plot <- if (plot_type == "bar") build_single_plot_bar else build_single_plot_hist
  
  # Subset data for each combination
  df_daily_w18    <- subset(data, Regimen == "Daily"     & interval_start_label == "Week 18")
  df_daily_w30    <- subset(data, Regimen == "Daily"     & interval_start_label == "Week 30")
  df_nondaily_w18 <- subset(data, Regimen == "Non-daily" & interval_start_label == "Week 18")
  df_nondaily_w30 <- subset(data, Regimen == "Non-daily" & interval_start_label == "Week 30")
  
  # Build individual panels
  p1 <- build_single_plot(df_daily_w18,    paste(title_prefix, "Daily Regimen – Week 18 DBS"), show_legend = TRUE) + labs(x = NULL)
  p2 <- build_single_plot(df_daily_w30,    paste(title_prefix, "Daily Regimen – Week 30 DBS")) + labs(x = NULL)
  p3 <- build_single_plot(df_nondaily_w18, paste(title_prefix, "Non-daily Regimen – Week 18 DBS")) + labs(x = NULL)
  p4 <- build_single_plot(df_nondaily_w30, paste(title_prefix, "Non-daily Regimen – Week 30 DBS"))
  
  # Stack into final plot
  final_plot <- (p1 / p2 / p3) +
    plot_layout(guides = "collect", heights = c(1, 1, 1, 1), ncol = 1) &
    theme(legend.position = "bottom")
  
  final_plot <- final_plot + p4
  return(final_plot)
}

fig2_plot <- build_final_plot(
  data           = plot_results2,
  plot_x         = "cumul_30_days_pill",
  fill_var       = "30-day pill count",
  fill_colors    = setNames(background_colors$fill, background_colors$label),
  background_df  = background_colors,
  background_fill = background_colors$fill,
  facet_var      = "DBS_category_pill_org",
  binwidth       = 1,
  x_label        = "Cumulative 30-Day dosing",
  y_label        = "Count",
  title_prefix   = ""
)
print(fig2_plot)
ggsave("figures/output/Suppl_Fig2.png", fig2_plot, dpi = 300, width = 10, height = 12)

fig3_plot_min <- build_final_plot(
  data           = plot_results2,
  plot_x         = "min_pill_count",
  fill_var       = "7-day pill count",
  fill_colors    = setNames(background_7d$fill, background_7d$label),
  background_df  = background_7d,
  background_fill = background_7d$fill,
  facet_var      = "DBS_category_pill_org",
  binwidth       = 1,
  x_label        = "Minimum 7-day dosing",
  y_label        = "Count",
  title_prefix   = ""
)
print(fig3_plot_min)
ggsave("figures/output/Suppl_Fig3_min.png", fig3_plot_min, dpi = 300, width = 10, height = 12)

# Weekly distribution plot
summary_long$DBS_category_pill_org <- factor(
  summary_long$DBS_category_pill_org,
  levels = c("0-349", "350-699", "700-1249", "≥1250")
)

fig3_plot_dist <- build_final_plot(
  data           = summary_long,
  plot_x         = "local_row_number",  # placeholder
  fill_var       = "category",
  fill_colors    = setNames(background_7d$fill, background_7d$label),
  facet_var      = "DBS_category_pill_org",
  x_label        = "DBS Snapshot Index",
  y_label        = "Percentage",
  plot_type      = "bar"
)
ggsave("figures/output/Suppl_Fig3_dist.png", fig3_plot_dist, dpi = 300, width = 10, height = 12)

summary_long_sex$DBS_category_pill_org <- factor(
  summary_long_sex$DBS_category_pill_org,
  levels = c("0-349", "350-699", "700-1249", "≥1250")
)

fig4_plot <-build_final_plot(
  data           = summary_long_sex,
  plot_x         = "local_row_number",  # placeholder
  fill_var       = "category",
  fill_colors    = setNames(background_7d$fill, background_7d$label),
  facet_var      = "DBS_category_pill_org",
  x_label        = "DBS Snapshot Index",
  y_label        = "Percentage",
  plot_type      = "bar"
)
ggsave("figures/output/Suppl_Fig4_dist_sex.png", fig4_plot, dpi = 300, , width = 10, height = 12)

# Suppl - PBMC ####
plot_results_sex <- plot_results_sex %>%
  mutate(
    pill_count_grouped = case_when(
      is.na(cumul_7_days_pill_around) ~ NA_character_,
      as.numeric(as.character(cumul_7_days_pill_around)) >= 7 ~ "7+",
      TRUE ~ as.character(cumul_7_days_pill_around)
    ),
    pill_count_grouped = factor(
      pill_count_grouped,
      levels = c("0", "1", "2", "3", "4", "5", "6", "7+")
    )
  )

density_plot3 <- ggplot(plot_results_sex, aes(x = pbmc_avg_over_72hrs, fill = pill_count_grouped, color = pill_count_grouped)) +
  geom_density(alpha = 0.5) +
  geom_vline(xintercept = pbmc_threshold, linetype = "dashed", color = "black") +
  annotate("text", x = pbmc_threshold+2, y = 0.35,
           label = paste0("PBMC threshold =", pbmc_threshold), color = "black", hjust = 0, size = 4.5, fontface = 'bold') +
  labs(x = expression("PBMC levels (fmol/10"^6*" cells)"), 
       y = "Density (Frequency)",
       fill = "Pills around sex act",
       color = "Pills around sex act",
       title = "") +
  theme_minimal() +
  theme(
    plot.title      = element_text(size = 18, hjust = 0.5),
    strip.text      = element_text(size = 16),
    axis.title      = element_text(size = 16),
    axis.text       = element_text(size = 14),
    legend.title    = element_text(size = 16),
    legend.text     = element_text(size = 14)
  )

ggsave("figures/output/Suppl_PBMC_by_pills.png", density_plot3, dpi = 300, width = 10, height = 4)

#  Bangkok - compare with real data ####
library(readr)  # for parse_number (robust numeric)
results_dir <- "HPTN067/Results_bangkok"
summary_by_data_clinic  <- readRDS(file.path(results_dir, "summary_by_data_floor_summary.rds"))
plot_results_clinic <- (summary_by_data_clinic) %>%
  filter(interval_start >0)
  
df_pairs <- bind_rows(
  plot_results_clinic %>%
    transmute(
      pub_id,
      matrix = "PBMC",
      clinic = PBMC_TFVDP_clinic,
      simul  = PBMC_TFVDP_simul
    ),
  plot_results_clinic %>%
    transmute(
      pub_id,
      matrix = "Plasma",
      clinic = Plasma_TFV_clinic,
      simul  = Plasma_TFV_simul
    )
) %>%
  mutate(
    clinic = parse_number(as.character(clinic)),
    simul  = parse_number(as.character(simul))
  ) %>%
  filter(!is.na(clinic) & !is.na(simul)) %>%
  filter(clinic > 0, simul > 0)

r2_df <- df_pairs %>%
  group_by(matrix) %>%
  summarise(
    r2 = summary(lm((simul) ~ (clinic)))$r.squared,
    .groups = "drop"
  )

df_pos <- df_pairs %>% filter(clinic > 0, simul > 0)

# per-matrix limits (same range for x and y within each facet)
lims_df <- df_pos %>%
  group_by(matrix) %>%
  summarise(
    lim_min = min(c(clinic, simul), na.rm = TRUE),
    lim_max = max(c(clinic, simul), na.rm = TRUE),
    .groups = "drop"
  )

ggplot(df_pos, aes(x = clinic, y = simul)) +
  geom_point(alpha = 0.6) +
  # force per-facet x/y ranges to be the same using invisible points
  geom_blank(
    data = lims_df,
    aes(x = lim_min, y = lim_min)
  ) +
  geom_blank(
    data = lims_df,
    aes(x = lim_max, y = lim_max)
  ) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
  facet_wrap(~ matrix, scales = "free") +
  # add R^2 (make sure r2_df has matrix + r2)
  geom_text(
    data = r2_df,
    aes(x = -Inf, y = Inf, label = paste0("R^2 = ", round(r2, 3))),
    inherit.aes = FALSE,
    hjust = -0.05, vjust = 1.1
  ) +
  labs(x = "Clinic ", y = "Simulation",
       title = "Clinic vs Simulation") +
  theme_bw()
