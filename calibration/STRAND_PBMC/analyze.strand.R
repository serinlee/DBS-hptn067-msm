## Description: Analyze standard regimen results (not calibrated. Calibrated values are written in PBMC comparison.R file in Manuscript folder)
# Source: Anderson, Peter L., et al. "Emtricitabine-tenofovir concentrations and pre-exposure prophylaxis efficacy in men who have sex with men." Science translational medicine 4.151 (2012): 151ra125-151ra125.

library(data.table)
library(ggplot2)

# 1. Load simulation outcomes
strand.multi.pill.outcomes <- readRDS("calibration/STRAND_PBMC/multi.outcomes.rds")
regimens_to_plot <- c("2dose", "4dose", "7dose")


# 2. Extract median (q50) for DBS state from selected regimens
all_stats_time_series <- rbindlist(
  lapply(regimens_to_plot, function(name) {
    dt <- strand.multi.pill.outcomes[[name]]
    dt[state == "X4", .(time, mean_value, q10, q25, q50, q75, q90, regimen = name)]
  }),
  use.names = TRUE
)

# Plot time-series outcomes
ggplot(all_stats_time_series, aes(x = time)) +
  geom_ribbon(aes(ymin = q25, ymax = q75, fill = regimen), alpha = 0.3) +
  geom_line(aes(y = q50, color = regimen), size = 1) +
  labs(
    title = "PK Time Series by Regimen",
    x = "Time (hours)",
    y = "TFV-DP Concentration (e.g., fmol/million cells)",
    fill = "Regimen",
    color = "Regimen"
  ) +
  theme_minimal() +
  facet_wrap(~regimen, scales = "free_y")  # Optional: adjust if you want uniform y-axis

# Plot stable state outcomes ######################
# Get last time point for each regimen
sim_summary_steady <- all_stats_time_series[time==1032,]
sim_boxplot <- sim_summary_steady[
  , .(regimen,
      source = "Simulated",
      ymin = q10,
      lower = q25,
      middle = q50,
      upper = q75,
      ymax = q90)
]

obs_summary_last <- data.table(
  regimen = rep(c("2dose",  "4dose","7dose"), each = 5),
  stat = rep(c("q10", "q25", "q50", "q75", "q90"), 3),
  value = c(
    NA, 6, 11, 13, NA, # 2dose
    NA, 25, 32, 39, NA, # 4dose
    NA, 31, 42, 47, NA # 7dose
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
    title = "Simulated vs. STRAND PBMC at Steady State",
    x = "Regimen",
    y = "Transformed Value",
    fill = "Source"
  ) +
  theme_minimal(base_size = 13)


# In table #########
# Step 1: Reshape and round
comparison_table <- dcast(
  boxplot_data[, .(regimen, source, median = middle, q25 = lower, q75 = upper)],
  regimen + source ~ .,
  value.var = c("q25", "median", "q75")
)

# Step 2: Round and format as vectors
comparison_table[, vector := paste0("[", round(q25, 0), ", ", round(median, 0), ", ", round(q75, 0), "]")]

# Step 3: Reshape to wide: one row per source, columns = regimens, values = vector
final_table <- dcast(
  comparison_table[, .(regimen, source, vector)],
  source ~ regimen,
  value.var = "vector"
)

# Print result
print(final_table)
