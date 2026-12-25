library(mrgsolve)
library(dplyr)
library(tidyr)
library(ggplot2)

set.seed(2026) # Guarantees 100% reproducible virtual population

# 1. Helper function to generate virtual pediatric cohorts with biological variability
generate_cohort <- function(n, group_name, whz_mean, whz_sd, haz_mean, haz_sd) {
  age <- runif(n, min = 1.0, max = 10.0)
  
  # Approximate healthy pediatric weight-for-age (kg), adjusted for wasting/stunting
  whz <- rnorm(n, mean = whz_mean, sd = whz_sd)
  haz <- rnorm(n, mean = haz_mean, sd = haz_sd)
  wt_healthy <- 8.0 + 2.2 * age
  wt <- wt_healthy * (1 + 0.08 * pmin(whz, 0) + 0.04 * pmin(haz, 0))
  wt <- pmax(wt, 5.0) # Physiological floor
  
  data.frame(
    ID       = 1:n,
    Group    = group_name,
    AGE      = age,
    WT       = wt,
    WHZ      = whz,
    HAZ      = haz,
    # Log-normal inter-individual variability (IIV)
    CL_INT_A = 65.0 * exp(rnorm(n, 0, 0.30)), # ~30% CV
    KA       = 1.2  * exp(rnorm(n, 0, 0.30)), # ~30% CV
    FUP_BASE = 0.15 * exp(rnorm(n, 0, 0.15)), # ~15% CV
    cmt      = 1,
    evid     = 1,
    time     = 0
  )
}

# 2. Generate 500 Healthy and 500 SAM virtual children
n_per_arm <- 500
healthy_pop <- generate_cohort(n_per_arm, "Healthy (15 mg/kg)", 0.0, 0.8, 0.0, 0.8) %>%
  mutate(Dose_mg_kg = 15, amt = WT * 15)

sam_base <- generate_cohort(n_per_arm, "SAM", -3.2, 0.5, -3.0, 0.6)

# Create 3 dosing arms for the same 500 SAM children
sam_15 <- sam_base %>% mutate(Group = "SAM (15 mg/kg - WHO)", Dose_mg_kg = 15, amt = WT * 15, ID = ID + 500)
sam_20 <- sam_base %>% mutate(Group = "SAM (20 mg/kg)",       Dose_mg_kg = 20, amt = WT * 20, ID = ID + 1000)
sam_25 <- sam_base %>% mutate(Group = "SAM (25 mg/kg)",       Dose_mg_kg = 25, amt = WT * 25, ID = ID + 1500)

trial_pop <- bind_rows(healthy_pop, sam_15, sam_20, sam_25)

# 3. Run the 24-hour Monte Carlo simulation across all 2,000 virtual profiles
sim_trial <- mod_ped %>%
  data_set(trial_pop) %>%
  mrgsim(end = 24, delta = 0.25) %>%
  as.data.frame()

# 4. Calculate individual PK metrics (Cmax & AUC0-24)
indiv_pk <- sim_trial %>%
  group_by(ID) %>%
  summarise(
    Plasma_Cmax  = max(CP_VEN),
    Plasma_AUC24 = sum(diff(time) * (head(CP_VEN, -1) + tail(CP_VEN, -1)) / 2),
    Lung_AUC24   = sum(diff(time) * (head(C_LUNG_TISSUE, -1) + tail(C_LUNG_TISSUE, -1)) / 2),
    .groups = "drop"
  ) %>%
  left_join(select(trial_pop, ID, Group, AGE, WT, WHZ, HAZ, Dose_mg_kg), by = "ID")

# 5. Summarize Probability of Target Attainment (PTA) & Median [IQR]
pta_summary <- indiv_pk %>%
  group_by(Group) %>%
  summarise(
    N                 = n(),
    Median_AUC24      = median(Plasma_AUC24),
    IQR_AUC24         = IQR(Plasma_AUC24),
    Median_Cmax       = median(Plasma_Cmax),
    PTA_AUC40_pct     = mean(Plasma_AUC24 >= 40) * 100,
    PTA_Cmax8_pct     = mean(Plasma_Cmax >= 8) * 100,
    Median_Lung_AUC24 = median(Lung_AUC24),
    .groups = "drop"
  )
print(pta_summary)

# 6. Publication-Ready Boxplot of Plasma AUC0-24 across Regimens
indiv_pk$Group <- factor(indiv_pk$Group, levels = c(
  "Healthy (15 mg/kg)", "SAM (15 mg/kg - WHO)", "SAM (20 mg/kg)", "SAM (25 mg/kg)"
))

ggplot(indiv_pk, aes(x = Group, y = Plasma_AUC24, fill = Group)) +
  geom_boxplot(alpha = 0.8, outlier.alpha = 0.3) +
  geom_hline(yintercept = 40, linetype = "dashed", color = "darkred", linewidth = 0.8) +
  scale_fill_manual(values = c("#1B4F72", "#C0392B", "#E67E22", "#27AE60")) +
  labs(
    title = "Stage 4: Virtual Clinical Trial (N = 500/arm) — Rifampicin Dose Optimization",
    subtitle = "Dashed red line = Target Plasma AUC0-24 (40 mg·h/L)",
    x = NULL,
    y = "Plasma AUC0-24 (mg·h/L)"
  ) +
  theme_minimal() +
  theme(legend.position = "none", axis.text.x = element_text(angle = 15, hjust = 1))