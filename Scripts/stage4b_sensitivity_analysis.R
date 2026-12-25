library(mrgsolve)
library(dplyr)
library(tidyr)
library(ggplot2)

# 1. Baseline 3-year-old SAM child (10 kg, WHZ = -3, HAZ = -3, WHO 15 mg/kg = 150 mg)
sam_ref <- data.frame(
  ID = 1, AGE = 3.0, WT = 10.0, WHZ = -3.0, HAZ = -3.0,
  amt = 150, cmt = 1, evid = 1, time = 0
)

# Corrected helper function: only calls param() when overrides are provided
get_auc24 <- function(param_list = NULL) {
  m <- if (!is.null(param_list) && length(param_list) > 0) {
    param(mod_ped, param_list)
  } else {
    mod_ped
  }
  
  sim <- m %>%
    data_set(sam_ref) %>%
    mrgsim(end = 24, delta = 0.1) %>%
    as.data.frame()
  
  sum(diff(sim$time) * (head(sim$CP_VEN, -1) + tail(sim$CP_VEN, -1)) / 2)
}

# Baseline SAM AUC0-24 (should match Stage 3: ~37.1 mg*h/L)
base_auc <- get_auc24()

# 2. Define the 5 malnutrition coefficients and their baseline values
params_to_test <- tibble(
  Param = c("THETA_GUT", "THETA_ALB", "THETA_CL", "THETA_STNT", "THETA_VLIV"),
  Label = c(
    "Gut Enteropathy (Fa via WHZ)",
    "Hypoalbuminemia (fup via WHZ)",
    "Hepatic Clearance (CLint via WHZ)",
    "Stunting Protein Binding (fup via HAZ)",
    "Liver Volume Reduction (Vliver via WHZ)"
  ),
  Base_Val = c(0.08, 0.12, 0.07, 0.05, 0.08)
)

# 3. Run ±50% perturbation for each parameter
sens_results <- params_to_test %>%
  rowwise() %>%
  mutate(
    AUC_Low  = get_auc24(setNames(list(Base_Val * 0.5), Param)),
    AUC_High = get_auc24(setNames(list(Base_Val * 1.5), Param)),
    Pct_Low  = (AUC_Low  - base_auc) / base_auc * 100,
    Pct_High = (AUC_High - base_auc) / base_auc * 100,
    Total_Spread = abs(Pct_High - Pct_Low)
  ) %>%
  ungroup() %>%
  arrange(Total_Spread)

# Print exact sensitivity table for the manuscript
sens_table <- sens_results %>%
  arrange(desc(Total_Spread)) %>%
  select(Label, Base_Val, AUC_Low, AUC_High, Pct_Low, Pct_High, Total_Spread)
print(sens_table)

# 4. Reshape for publication-ready Tornado Plot
tornado_df <- sens_results %>%
  mutate(Label = factor(Label, levels = Label)) %>%
  select(Label, `-50% Parameter` = Pct_Low, `+50% Parameter` = Pct_High) %>%
  pivot_longer(-Label, names_to = "Perturbation", values_to = "Pct_Change")

p_tornado <- ggplot(tornado_df, aes(x = Label, y = Pct_Change, fill = Perturbation)) +
  geom_col(width = 0.65, position = "identity", alpha = 0.9) +
  geom_hline(yintercept = 0, color = "black", linewidth = 0.6) +
  coord_flip() +
  scale_fill_manual(values = c("-50% Parameter" = "#1B4F72", "+50% Parameter" = "#C0392B")) +
  labs(
    title = "Stage 4B: Local Sensitivity Analysis (±50% Malnutrition Covariates)",
    subtitle = paste0("Reference: 3-year-old SAM child on 15 mg/kg (Baseline AUC0-24 = ",
                      round(base_auc, 1), " mg·h/L)"),
    x = NULL,
    y = "Change in Plasma AUC0-24 (%)",
    fill = "Perturbation"
  ) +
  theme_minimal(base_size = 12) +
  theme(legend.position = "bottom")

print(p_tornado)

# 5. Export Tornado Plot at 300 DPI for manuscript submission
ggsave("Figure3_Tornado_Sensitivity.png", plot = p_tornado, width = 8, height = 4.8, dpi = 300)

