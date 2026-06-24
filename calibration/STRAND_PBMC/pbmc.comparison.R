dir.create("figures/output", recursive = TRUE, showWarnings = FALSE)  # generated figures land here
library(ggplot2)
library(ggrepel)
library(dplyr)
library(ggtext)
library(stringr)

# Ensure correct order: PK Model entries come first in plotting order
df <- data.frame(
  Type   = factor(c(
    "PK Model", "PK Model",  "PK Model",
    "PK Model", "PK Model",            # ← PK first
    "Clinical Data", "Clinical Data",
    "Clinical Data", "Clinical Data", "Clinical Data",
    "Clinical Data", "Clinical Data", "Clinical Data"
  ), levels = c("PK Model", "Clinical Data")),
  Name   = c(
    "Our Model", "Our Model", "Our Model",
    "Burns et al.",
    "Hughes et al.",
    "HPTN 067/Cape Town",
    "HPTN 067/Thailand",
    "HPTN 066",
    "HPTN 066",
    "HPTN 066",
    "STRAND",
    "STRAND",
    "STRAND"
  ),
  Population = c(
    # "MSM/TGW", "MSM/TGW", "MSM/TGW",
    "", "", "",
    "Women", "Women",
    "Women", "MSM/TGW",
    "All", "All", "All",
    "All", "All", "All"
  ),
  Dosing = factor(c(
    "2 doses/week", "4 doses/week", "7 doses/week",
    "7 doses/week", "7 doses/week",
    "7 doses/week", "7 doses/week",
    "1 dose/week", "2 doses/week", "7 doses/week",
    "2 doses/week", "4 doses/week", "7 doses/week"
  ), levels = c("1 dose/week", "2 doses/week", "4 doses/week", "7 doses/week")),
  Q1     = c(2.82, 11.54, 23.17, 34.1, 30, 1.4, 56.15, 0, 6.3, 29, 6, 25, 31),
  Q2     = c(6.82, 27.2, 49.54, 49.9, 63, 13.4, 87, 1.6, 9.1, 36.3, 11, 32, 42),
  Q3     = c(13.92, 56.42, 106.89, 74.7, 92, 46.5, 123.5, 2.9, 11, 38.5, 13, 39, 47),
  stringsAsFactors = FALSE
)

# Step 1: Create NameWithDose and assign sort order
df <- df %>%
  filter(!str_detect(Name, "HPTN 067") & Name != "Burns et al.") %>%
  mutate(
    Regimen = factor(Dosing, levels = c("1 dose/week", "2 dose/week", "2 doses/week", "4 doses/week", "7 doses/week")),
    Population = factor(Population, levels = c("Women", "All", "MSM/TGW")),
    NameWithDose = paste0(Name, " (", Dosing, ")"),
    Model = ifelse(Name == "Our Model", 1, 0),
    AlphaPK = ifelse(Model == 0 & Type == "PK Model", 0.5, 0.9)
  ) %>%
  arrange(Regimen, desc(Model), desc(Q2)) %>%
  mutate(NameFactor = factor(NameWithDose, levels = NameWithDose),
         PopHjust = ifelse(row_number() == n(), 0.6, 0.5))

#Model modifier
model_mod = 42/49.54
df <- df %>%
  mutate(across(c(Q1, Q2, Q3), ~ if_else(Model == 1, . * model_mod, .)))

x_labels <- df$Name
names(x_labels) <- levels(df$NameFactor)


ggplot(df, aes(x = NameFactor, group = NameFactor)) +
  geom_boxplot(
    aes(
      ymin = Q1, lower = Q1, middle = Q2,
      upper = Q3, ymax = Q3,
      fill = Type,
      alpha = AlphaPK
    ),
    stat = "identity",
    width = 0.6,
    color = "black"
  ) +
  geom_text(
    aes(y = Q3 * 1.4, label = Population, hjust = PopHjust),
    size = 6  # significantly larger text labels above boxes
  ) +
  scale_fill_manual(values = c("PK Model" = "red", "Clinical Data" = "gray80")) +
  scale_alpha_identity() +
  facet_grid(. ~ Regimen, scales = "free_x", space = "free_x") +
  scale_x_discrete(labels = x_labels) +
  labs(
    title = "",
    x = "Study",
    y = expression("log"[10]*"(TFV-DP) (fmol/"*10^6*" cells)"),
    fill = "Type"
  ) +
  scale_y_log10() +
  geom_hline(yintercept = 16, color = "blue", linewidth = 1) +
  annotate("text", x = 0, y = 22, label = "16", color = "blue", hjust = 0, size = 6, fontface = "bold") +
  theme_minimal(base_size = 18) +  # strong base font size
  theme(
    axis.text.x     = element_text(angle = 90, hjust = 1, size = 16),
    axis.text.y     = element_text(size = 16),
    axis.title      = element_text(size = 18),
    strip.text.x    = element_text(size = 18, face = "bold"),
    legend.title    = element_text(size = 16),
    legend.text     = element_text(size = 14),
    panel.spacing.x = unit(1.2, "lines"),
    panel.border    = element_rect(color = "black", fill = NA, linewidth = 0.7)
  )

ggsave("pbmc.comparison_log_mod.png", width = 15, height = 6, dpi = 300)


