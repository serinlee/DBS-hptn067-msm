dir.create("figures/output", recursive = TRUE, showWarnings = FALSE)  # generated figures land here
## Plot figures based on results from analysis.hptn067.harlem.R

# Init setting ####
library(dplyr)
library(ggplot2)
library(patchwork)
library(grid)

source("R/util.R")
source("R/plot.R")

#=== 2. Load processed data ===#
results_dir <- "HPTN067/Results_harlem"
summary_by_data  <- readRDS(file.path(results_dir, "summary_by_data_floor.rds"))
summary_by_sex   <- readRDS(file.path(results_dir, "summary_by_sex_floor.rds"))
sex_data        <- readRDS(file.path(results_dir, "sex_data_floor.rds"))

## Init setting by day #####
plot_results <- custom_sort(summary_by_data) %>%
  filter(interval_start_label != 'Week 10') %>%
  filter(DBS_TFVDP_clinic>0, !is.na(DBS_TFVDP_clinic)) %>%
  arrange(DBS_category_pill_org, desc(percent_less_than_2), desc(percent_between_2_and_3), desc(percent_between_4_and_6)) %>%
  mutate(avg_pill_per_30days = avg_pill_per_week*30/7,
         Regimen = ifelse(RANarm =='daily usage','Daily','Non-daily')
  ) %>%
  mutate(
    lower = case_when(
      DBS_category_pill_org == "0-349"    ~ 0,
      DBS_category_pill_org == "350-699"  ~ 350,
      DBS_category_pill_org == "700-1249" ~ 700,
      DBS_category_pill_org == "≥1250"    ~ 1250
    ),
    upper = case_when(
      DBS_category_pill_org == "0-349"    ~ 349.999,
      DBS_category_pill_org == "350-699"  ~ 699.999,
      DBS_category_pill_org == "700-1249" ~ 1249.999,
      DBS_category_pill_org == "≥1250"    ~ Inf
    ),
    
    match_status = case_when(
      DBS_TFVDP_simul < lower ~ "sim < clinic",
      DBS_TFVDP_simul > upper ~ "sim > clinic",
      TRUE                   ~ "match"
    )
  ) 

# show results
cred_tab <- plot_results %>%
  count(DBS_category_pill_org, match_status) %>%
  pivot_wider(
    names_from  = match_status,
    values_from = n,
    values_fill = 0
  ) %>%
  rename(DBS_clinic_category = DBS_category_pill_org) %>%
  mutate(
    total_n   = match + `sim < clinic` + `sim > clinic`,
    match_pct = round(100 * match / total_n,2)
  )
overall_row <- plot_results %>%
  summarise(
    DBS_clinic_category = "Overall",
    `sim < clinic` = sum(match_status == "sim < clinic"),
    match          = sum(match_status == "match"),
    `sim > clinic` = sum(match_status == "sim > clinic"),
    total_n        = n(),
    match_pct      = round(100 * mean(match_status == "match"),2)
  )

cred_tab_final <- bind_rows(cred_tab, overall_row)
cred_tab_final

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

# Add cumulative bin for 30-day counts
plot_results <- plot_results %>% 
  filter (match_status == 'match')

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

# Convert to long format for stacked bar plots
summary_long <- plot_results2 %>%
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

# (background_colors already defined above) — 7-day bins:
background_7d <- tibble(
  DBS_category_pill_org = background_colors$DBS_category_pill_org,
  xmin = c(-0.5,1.5,3.5,6.5),
  xmax = c(1.9,3.9,6.9,Inf),
  fill = background_colors$fill
)

## Init setting by sex acts #####
plot_results_sex <- (sex_data) %>%
  filter(interval_start_label != 'Week 10') %>% # Remove Week 10 snapshot results
  arrange(DBS_category_pill_org, DBS_TFVDP_simul) %>%
  mutate(cumul_30_days_sex_cat = ifelse(cumul_30_days_sex>4, 4, cumul_30_days_sex),
         Regimen = ifelse(RANarm =='daily usage','Daily','Non-daily'))

# Version using only matching (simul = clinic) sex acts
plot_results_sex <- sex_data %>%
  inner_join(
    plot_results2 %>% select(pub_id, interval_start_label, match_status),
    by = c("pub_id", "interval_start_label")
  ) %>%
  filter(interval_start_label != 'Week 10') %>%
  arrange(DBS_category_pill_org, DBS_TFVDP_simul) %>%
  mutate(
    cumul_30_days_sex_cat = ifelse(cumul_30_days_sex > 4, 4, cumul_30_days_sex),
    Regimen = ifelse(RANarm == "daily usage", "Daily", "Non-daily")
  )


# Plot snapshots
summary_long_sex <- custom_sort(summary_by_sex) %>%
  filter(interval_start_label != 'Week 10', total_sex_acts > 0) %>%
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
ggsave('figures/output/Suppl_Harlem_adherence_30days_all_clinic.png', plot = cumul_30_days, dpi = 300,
       width = 10, height = 3)


# Weekly distribution plot ####
daily_dist <- ggplot(summary_long, aes(x = row_number, y = percentage, fill = category)) +
  geom_bar(stat = "identity", position = "fill", alpha = 0.9) +  # Increase alpha slightly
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

# Min 7 day plot ####
min_7_count <- ggplot(plot_results2, aes(x = min_pill_count)) +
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

# Weekly distribution around sex act Plot ####
dist_sex <- ggplot(summary_long_sex, aes(x = row_number, y = percentage, fill = category)) +
  geom_bar(stat = "identity", position = "fill", alpha = 0.9) +  # Increase alpha slightly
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
  labs(x = expression("PBMC levels post-sex 0–72 hours (fmol/10"^6*" cells)"), 
       y = "Density",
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
ggsave('figures/output/Suppl_Harlem_adherence_30days.png', plot = cumul_30_days, dpi = 300,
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
ggsave('figures/output/Suppl_Harlem_adherence_7days_new.png', plot = combined_plot, dpi = 300,
       width = 10, height = 6)


# Figure 4
ggsave('figures/output/Suppl_Harlem_effectiveness_pill_new.png', plot = dist_sex, dpi = 300,
       width = 10, height = 3)

# Figure 5
ggsave('figures/output/Suppl_Harlem_effectiveness_pbmc_arm_16.png', plot = density_plot2, dpi = 300)


# Supplementary Figures #####
##  Harlem - compare with real data ####
library(readr)  # for parse_number (robust numeric)
results_dir <- "HPTN067/Results_harlem"
summary_by_data  <- readRDS(file.path(results_dir, "summary_by_data_floor.rds"))
plot_results_harlem <- (summary_by_data) %>%
  filter(interval_start_label != 'Week 10')

df_dbs <- plot_results_harlem %>%
  transmute(
    pub_id,
    clinic = parse_number(as.character(DBS_TFVDP_clinic)),
    simul  = parse_number(as.character(DBS_TFVDP_simul))
  ) %>%
  filter(!is.na(clinic), !is.na(simul), clinic > 0, simul > 0)

global_max <- max(c(df_dbs$clinic, df_dbs$simul, 1250))

cuts <- c(0, 350, 700, 1250, global_max)

rect_df <- tibble(
  xmin = cuts[-length(cuts)],
  xmax = cuts[-1],
  ymin = cuts[-length(cuts)],
  ymax = cuts[-1],
  band = factor(seq_len(length(cuts) - 1))   # 4 rectangles
)

my_cols <- c('#D73027','#FFD700','#1FBBAF','#4575B4')

# Read standard DBS schedule
simul_dt <- read.csv("calibration/Anderson_DBS/standardDBS.csv")
sim_w18 <- simul_dt |>
  filter(Week == 18) |>
  select(regimen, y, y_min, y_max) |>
  mutate(
    regimen = recode(regimen,
                     "33.int" = "2.3dose",
                     "67.int" = "4.7dose"),
    regimen = factor(
      regimen,
      levels = c("2dose", "2.3dose",
                 "4dose", "4.7dose",
                 "7dose")
    )
  )

dose_cols <- c(
  "2.3dose"   = "#F4C430",  # warm orange-yellow
  "2dose" = "#FFD700",  # brighter yellow (slightly stronger)
  "4.7dose"   = "#17A589",  # teal
  "4dose" = "#1FBBAF",  # brighter teal
  "7dose"   = "#4575B4"   # blue
)


harlem_valid <- ggplot(df_dbs, aes(clinic, simul)) +
  # colored rectangles
  geom_rect(
    data = rect_df,
    aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = band),
    inherit.aes = FALSE,
    alpha = 0.18,
    color = "grey",
    linewidth = 0.6
  ) +
  scale_fill_manual(values = my_cols, guide = "none") +
  
  # clinic vs simulation points
  geom_point(alpha = 0.6) +
  
  # diagonal reference
  geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
  
  # regimen overlay (interval + point), legend comes from color = regimen
  geom_linerange(
    data = sim_w18,
    aes(x = y, ymin = y_min, ymax = y_max, color = regimen),
    inherit.aes = FALSE,
    linewidth = 0.9
  ) +
  geom_point(
    data = sim_w18,
    aes(x = y, y = y, color = regimen),
    inherit.aes = FALSE,
    size = 2.2
  ) +
  scale_color_manual(values = dose_cols) +
  coord_equal(
    xlim = c(0, global_max),
    ylim = c(0, global_max),
    expand = FALSE
  ) +
  labs(
    x = "Clinic (DBS TFV-DP)",
    y = "Simulation (DBS TFV-DP)",
    title = "Harlem DBS: Clinic vs Simulation",
    color = "Standard regimen per week\n(from Anderson et al.)"
  ) +
  theme_bw()

ggsave('figures/output/Suppl_Harlem_valid.png', 
       plot = harlem_valid, dpi = 300,
       width = 6, height = 4)



