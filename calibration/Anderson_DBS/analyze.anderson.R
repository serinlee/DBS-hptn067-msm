dir.create("figures/output", recursive = TRUE, showWarnings = FALSE)  # generated figures land here
## Description: Analyze standard regimen results, find best_c that matches with Anderson results (calibration)
# Source: Anderson, Peter L., et al. "Intracellular tenofovir-diphosphate and emtricitabine-triphosphate in dried blood spots following directly observed therapy." Antimicrobial agents and chemotherapy 62.1 (2018): 10-1128.

library(data.table)
library(ggplot2)

# 1. Load simulation outcomes
anderson.multi.pill.outcomes <- readRDS("calibration/Anderson_DBS/multi.outcomes.rds")
regimens_to_plot <- c("2dose", "4dose", "7dose", "33.int", "67.int")


# 2. Extract median (q50) for DBS state from selected regimens
all_stats_time_series <- rbindlist(
  lapply(regimens_to_plot, function(name) {
    dt <- anderson.multi.pill.outcomes[[name]]
    dt[state == "DBS", .(time, mean_value, q10, q25, q50, q75, q90, regimen = name)]
  }),
  use.names = TRUE
)

# Plot time-series outcomes ######################

# 3. Filter simulated data to specific time points (every 2 weeks)
target_hours <- seq(2, 12, by = 2) * 24 * 7  # Convert weeks to hours
filtered_median <- all_stats_time_series[time %in% target_hours]

# 4. Define observed values as matrix and convert to long format (from Anderson paper)
obs_matrix <- matrix(
  c(
    197, 358, 358, 430, 499, 472,     # 2dose
    218, 386, 406, 482, 548, 520,     # 33.int
    348, 560, 704, 805, 844, 820,     # 4dose
    409, 645, 839, 952, 985, 963,     # 67.int
    653, 1030, 1281, 1464, 1557, 1550 # 7dose
  ),
  nrow = 5,
  byrow = TRUE,
  dimnames = list(
    c("2dose", "33.int", "4dose", "67.int", "7dose"),
    seq(2, 12, by = 2)
  )
)

obs_long <- as.data.table(obs_matrix, keep.rownames = "regimen")
obs_long <- melt(obs_long, id.vars = "regimen", variable.name = "Week", value.name = "q50_obs")
obs_long[, Week := 2*as.numeric(Week)]

# Step 1: Prepare data — join by Week and regimen
sim_aligned <- copy(filtered_median)[, Week := time / (24 * 7)]
comparison_dt <- merge(
  sim_aligned[, .(Week, regimen, q50)],
  obs_long[, .(Week, regimen, q50_obs)],
  by = c("Week", "regimen")
)

# Step 2: Define objective function to minimize absolute difference
objective_fn <- function(c) {
  sum((c * comparison_dt$q50 - comparison_dt$q50_obs)^2)
}

# Step 3: Optimize c over a reasonable range 
opt_result <- optimize(objective_fn, interval = c(5000, 10000))

# Step 4: Best c
best_c <- opt_result$minimum

best_c <- 7902.64 # Best c I use for the main analysis (stable state outcomes from men, find_best_c_by_sex)

# Step 5: Finally, apply
sim_dt <- copy(filtered_median)[, `:=`(
  source = "Simulated",
  Week = time/ (24 * 7),  # convert hours to weeks
  y = best_c * q50,
  y_min = best_c * q10,
  y_max = best_c * q90
)]

obs_dt <- copy(obs_long)[, `:=`(
  source = "Observed",
  y = q50_obs,
  y_min = q50_obs,
  y_max = q50_obs
)]


# 6. Combine and plot
combined <- rbindlist(list(
  sim_dt[, .(Week, y, y_min, y_max, regimen, source)],
  obs_dt[, .(Week, y, y_min, y_max, regimen, source)]
))

regimen_labels <- c(
  "2dose"   = "2 doses/wk",
  "33.int"  = "2.3 doses/wk",
  "4dose"   = "4 doses/wk",
  "67.int"  = "4.7 doses/wk",
  "7dose"   = "7 doses/wk"
)

time_series <- ggplot(combined, aes(x = Week, y = y, color = source, linetype = source, shape = source)) +
  geom_line(data = combined[source == "Simulated"], size = 1) +
  geom_line(data = combined[source == "Observed"], size = 1) +
  geom_point(size = 2) +
  geom_ribbon(
    data = combined[source == "Simulated"],
    aes(x = Week, ymin = y_min, ymax = y_max, fill = source),
    fill = "steelblue",
    inherit.aes = FALSE,
    alpha = 0.2,
    show.legend = FALSE
  ) +
  facet_wrap(~ regimen, ncol = 3, scales = "free_y", labeller = labeller(regimen = regimen_labels)) +
  scale_shape_manual(values = c("Simulated" = 16, "Observed" = 4)) +
  scale_linetype_manual(values = c("Simulated" = "solid", "Observed" = "dashed")) +
  scale_color_manual(values = c("Simulated" = "steelblue", "Observed" = "firebrick")) +
  labs(
    title = "Simulated DBS vs. Observed Median DBS by Regimen and Time",
    x = "Week",
    y = "DBS concentration (fmol/punch)",
  ) +
  theme_minimal(base_size = 13) +
  theme(legend.position = "bottom",
        plot.caption = element_text(hjust = 0.5, face = "italic"))

print(time_series)
ggsave("figures/output/Suppl_dbs_timeseries.png", time_series, dpi = 300, width = 8, height = 5)

# Plot stable state outcomes ######################
# Get last time point for each regimen
all_stats_time_series <- rbindlist(
  lapply(regimens_to_plot, function(name) {
    dt <- anderson.multi.pill.outcomes[[name]]
    dt[state == "DBS", .(time, mean_value, q10, q25, q50, q75, q90, regimen = name)]
  }),
  use.names = TRUE
)

sim_summary_steady <- all_stats_time_series[time==7*24*12,]   # keep RAW (un-scaled) quantiles
## Scale a COPY only for the quick-check boxplot below. Do NOT scale sim_summary_steady in
## place: the per-sex calibration further down (find_best_c_by_sex / best_c$All) derives its
## own scaling from these quantiles, so pre-scaling here would double-apply best_c and blow up
## the units in Suppl_dbs_steady.
sim_summary_steady_scaled <- copy(sim_summary_steady)[
  , c("q10", "q25", "q50", "q75", "q90") := lapply(.SD, function(x) x * best_c),
    .SDcols = c("q10", "q25", "q50", "q75", "q90")]
sim_boxplot <- sim_summary_steady_scaled[
  , .(regimen,
      source = "Simulated",
      ymin = q10,
      lower = q25,
      middle = q50,
      upper = q75,
      ymax = q90)
]

obs_summary_last <- data.table(
  regimen = rep(c("2dose", "33.int", "4dose", "67.int", "7dose"), each = 5),
  stat = rep(c("q10", "q25", "q50", "q75", "q90"), 5),
  value = c(
    295, 347, 416, 498, 586,
    312, NA, 518, NA, 947,
    607, 714, 856, 1026, 1207,
    576, NA, 946, NA, 1551,
    1088, 1280, 1534, 1837, 2162
  )
)
obs_summary_last[, source := "Observed"]

obs_boxplot <- dcast(obs_summary_last,
                     regimen + source ~ stat,
                     value.var = "value")[,
                                          .(regimen,
                                            source = 'Observed',
                                            ymin = q10,
                                            lower = q25,
                                            middle = q50,
                                            upper = q75,
                                            ymax =q90)
                     ]
boxplot_data <- rbind(sim_boxplot, obs_boxplot)

ggplot(boxplot_data, aes(x = regimen, fill = source)) +
  geom_boxplot(
    aes(ymin=ymin, lower = lower, middle = middle,
        upper = upper, ymax=ymax),
    stat = "identity",
    position = position_dodge(width = 0.75),
    width = 0.6,
    alpha = 0.7
  ) +
  scale_fill_manual(values = c("Simulated" = "steelblue", "Observed" = "firebrick")) +
  labs(
    title = "Simulated vs. Observed DBS Concentration Distributions at Steady State",
    x = "Regimen",
    y = "Transformed Value",
    fill = "Source"
  ) +
  theme_minimal(base_size = 13)

# Analyze Women vs. Men difference #####
sim_summary_steady_key <- sim_summary_steady[regimen %in% c("2dose", "4dose", "7dose")]
sim_long <- melt(
  sim_summary_steady_key,
  id.vars = "regimen",
  measure.vars = c("q10", "q25", "q50", "q75", "q90"),
  variable.name = "stat",
  value.name = "sim_value"
)

obs_steady <- data.table(
  regimen = rep(c("2dose", "4dose", "7dose"), times = 3, each = 5),  # 3 regimens × 5 stats × 2 sexes = 30
  sex = rep(c("All", "Women", "Men"), each = 15),                           # 15 per sex
  stat = rep(c("q10", "q25", "q50", "q75", "q90"), times = 9),       # 5 stats × 6 blocks = 30
  value = c(
    # All
    295, 347, 416, 498, 586,
    607, 714, 856, 1026, 1207,
    1088, 1280, 1534, 1837, 2162,
    
    # Women
    329, 384, 455, 538, 627,
    680, 792, 939, 1112, 1295,
    1221, 1423, 1685, 1994, 2326,
    # Men
    272, 316, 375, 444, 517,
    561, 653, 774, 917, 1068,
    1007, 1173, 1389, 1646, 1917
  )
)
obs_wide <- dcast(obs_steady, regimen + sex ~ stat, value.var = "value")
obs_long <- melt(
  obs_wide,
  id.vars = c("regimen", "sex"),
  variable.name = "stat",
  value.name = "obs_value"
)
merged_dt <- merge(sim_long, obs_long, by = c("regimen", "stat"))

# Step 4: Define function to optimize for each sex
find_best_c_by_sex <- function(sex_str) {
  dt <- merged_dt[sex == sex_str]
  # dt <- merged_dt[sex == sex_str & stat == 'q50']
  objective_fn <- function(c) {
    sum((c * dt$sim_value - dt$obs_value)^2)
  }
  optimize(objective_fn, interval = c(5000, 10000))$minimum
}

# Step 5: Run for both sexes
best_c <- list(
  All = round(find_best_c_by_sex("All"), 2),
  Men   = round(find_best_c_by_sex("Men"), 2),
  Women = round(find_best_c_by_sex("Women"), 2)
)

print(best_c)

# Apply best_c to get scaled values for each group
merged_dt_scaled <- rbindlist(list(
  merged_dt[sex=='All', .(regimen, sex, stat, source='All',
                scaled_value = sim_value * best_c$All, 
                obs_value)],
  merged_dt[sex == "Women", .(regimen, sex, stat, source='Women',
                              scaled_value = sim_value * best_c$Women, 
                              obs_value)],
  merged_dt[sex == "Men", .(regimen, sex, stat, source='Men',
                            scaled_value = sim_value * best_c$Men, 
                            obs_value)]
))


# Step 4: Plot
# Step 1: Reshape to long format
plot_dt <- melt(
  merged_dt_scaled,
  id.vars = c("regimen", "sex", "stat"),
  measure.vars = c("scaled_value", "obs_value"),
  variable.name = "source",
  value.name = "value"
)

plot_dt[, source := fifelse(source == "scaled_value", "Simulated", "Observed")]
plot_dt[, stat := factor(stat, levels = c("q10", "q25", "q50", "q75", "q90"))]

# Step 2: Convert to boxplot format using only q25–q75 (and optionally q10/q90 for whiskers)
box_format <- dcast(
  plot_dt[stat %in% c("q10", "q25", "q50", "q75", "q90")],
  regimen + sex + source ~ stat,
  value.var = "value"
)[,
  .(regimen, sex, source,
    ymin = q10,
    lower = q25,
    middle = q50,
    upper = q75,
    ymax = q90)
]

best_c_labels <- data.table(
  regimen = c("2dose"),  # pick one facet to place text in
  label = paste0(
    "Best c values:\n",
    "All: ", best_c$All, "\n",
    "Women: ", best_c$Women, "\n",
    "Men: ", best_c$Men
  )
)

box_format <- box_format %>%
  mutate(
    regimen_label = case_when(
      regimen == "2dose"   ~ "2 doses/wk",
      regimen == "4dose"   ~ "4 doses/wk",
      regimen == "7dose"   ~ "7 doses/wk",
      TRUE                 ~ regimen  # fallback for any other entries
    )
  )

steady_state <- ggplot(box_format, aes(x = regimen, fill = source)) +
  geom_boxplot(
    aes(
      lower = lower, middle = middle, upper = upper,
      ymin = ymin, ymax = ymax
    ),
    stat = "identity",
    width = 0.6,
    alpha = 0.7,
    position = position_dodge(width = 0.7)
  ) +
  facet_wrap(~ sex, scales = "free_y") +
  scale_fill_manual(values = c("Simulated" = "steelblue", "Observed" = "firebrick")) +
  labs(
    title = "Simulated vs. Observed DBS Quantiles by Regimen and Sex at Steady State",
    x = "Regimen",
    y = "DBS concentration (fmol/punch)",
  ) +
  theme_minimal(base_size = 13) +
  theme(
    legend.position = "top",
    axis.text.x = element_text(size = 12)
  )

ggsave("figures/output/Suppl_dbs_steady.png", steady_state, dpi = 300, width = 10, height = 4)




## show results at week 18 (Week 12 in fact)
target_hours <- c((18-6)*24*7)
filtered_median <- all_stats_time_series[time %in% target_hours]
best_c <- 7902.64 # Best c I use for the main analysis (stable state outcomes from men, find_best_c_by_sex)

# Step 5: Finally, apply
sim_dt <- copy(filtered_median)[, `:=`(
  source = "Simulated",
  Week = time/ (24 * 7)+6,  # convert hours to weeks
  y = best_c * q50,
  y_min = best_c * q10,
  y_max = best_c * q90
)]

write.csv(sim_dt,'calibration/Anderson_DBS/standardDBS.csv', row.names= FALSE)
