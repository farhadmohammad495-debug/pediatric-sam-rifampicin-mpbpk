library(dplyr)
library(tidyr)
library(ggplot2)

# Create clean output folders in your working directory
dir.create("figures", showWarnings = FALSE)
dir.create("results", showWarnings = FALSE)

# 1. Export all verified summary tables as CSVs for GitHub reproducibility
write.csv(pk_cal,      "results/Table1_Adult_Calibration.csv",      row.names = FALSE)
write.csv(ped_summary, "results/Table2_Pediatric_Healthy_vs_SAM.csv", row.names = FALSE)
write.csv(pta_summary, "results/Table3_Virtual_Trial_PTA.csv",      row.names = FALSE)
write.csv(sens_table,  "results/Table4_Sensitivity_Analysis.csv",   row.names = FALSE)

# 2. Figure 1: Calibrated 70 kg Adult mPBPK Profile (Stage 2B)
p_fig1 <- sim_day1 %>%
  select(time, `Venous Plasma` = CP_VEN, `Lung Tissue` = C_LUNG_TISSUE) %>%
  pivot_longer(-time, names_to = "Compartment", values_to = "Concentration") %>%
  ggplot(aes(x = time, y = Concentration, color = Compartment)) +
  geom_line(linewidth = 1.1) +
  geom_hline(yintercept = 8, linetype = "dashed", color = "gray40", linewidth = 0.7) +
  scale_color_manual(values = c("Venous Plasma" = "#1B4F72", "Lung Tissue" = "#B03A2E")) +
  labs(
    title = "Calibrated 9-Compartment Adult mPBPK Model (Rifampicin 600 mg)",
    subtitle = "Dashed line = 8 mg/L clinical target plasma Cmax",
    x = "Time (hours)",
    y = "Concentration (mg/L)",
    color = "Compartment"
  ) +
  theme_minimal(base_size = 12) +
  theme(legend.position = "bottom")

ggsave("figures/Figure1_Adult_Calibration.png", plot = p_fig1,
       width = 7.5, height = 4.8, dpi = 300, bg = "white")

# 3. Figure 2: 3-Year-Old Healthy vs. SAM Profile (Stage 3)
p_fig2 <- sim_ped %>%
  select(time, Group, `Venous Plasma` = CP_VEN, `Lung Tissue` = C_LUNG_TISSUE) %>%
  pivot_longer(c(`Venous Plasma`, `Lung Tissue`),
               names_to = "Site", values_to = "Concentration") %>%
  ggplot(aes(x = time, y = Concentration, color = Group)) +
  geom_line(linewidth = 1.1) +
  geom_hline(yintercept = 8, linetype = "dashed", color = "gray40", linewidth = 0.7) +
  facet_wrap(~Site) +
  scale_color_manual(values = c("Healthy (WHZ=0, HAZ=0)" = "#1B4F72",
                                "SAM (WHZ=-3, HAZ=-3)"   = "#C0392B")) +
  labs(
    title = "Pediatric Rifampicin Exposure: Healthy vs. SAM (WHO 15 mg/kg)",
    subtitle = "3-year-old reference child | Dashed line = 8 mg/L clinical target Cmax",
    x = "Time (hours)",
    y = "Concentration (mg/L)",
    color = "Nutritional Status"
  ) +
  theme_minimal(base_size = 12) +
  theme(legend.position = "bottom")

ggsave("figures/Figure2_Healthy_vs_SAM.png", plot = p_fig2,
       width = 8.5, height = 4.8, dpi = 300, bg = "white")

# 4. Figure 3: 1,000-Child Virtual Clinical Trial & Dose Optimization (Stage 4)
indiv_pk$Group <- factor(indiv_pk$Group, levels = c(
  "Healthy (15 mg/kg)", "SAM (15 mg/kg - WHO)", "SAM (20 mg/kg)", "SAM (25 mg/kg)"
))

p_fig3 <- ggplot(indiv_pk, aes(x = Group, y = Plasma_AUC24, fill = Group)) +
  geom_boxplot(alpha = 0.85, outlier.alpha = 0.25) +
  geom_hline(yintercept = 40, linetype = "dashed", color = "darkred", linewidth = 0.8) +
  scale_fill_manual(values = c("#1B4F72", "#C0392B", "#E67E22", "#27AE60")) +
  labs(
    title = "In Silico Dose Optimization in Pediatric SAM (N = 500 per arm)",
    subtitle = "Dashed red line = Target Plasma AUC0-24 (40 mg·h/L)",
    x = NULL,
    y = "Plasma AUC0-24 (mg·h/L)"
  ) +
  theme_minimal(base_size = 12) +
  theme(legend.position = "none", axis.text.x = element_text(angle = 15, hjust = 1))

ggsave("figures/Figure3_Virtual_Trial_PTA.png", plot = p_fig3,
       width = 8.0, height = 5.0, dpi = 300, bg = "white")

# 5. Figure 4: Local Sensitivity Analysis Tornado Plot (Stage 4B)
p_fig4 <- ggplot(tornado_df, aes(x = Label, y = Pct_Change, fill = Perturbation)) +
  geom_col(width = 0.65, position = "identity", alpha = 0.9) +
  geom_hline(yintercept = 0, color = "black", linewidth = 0.6) +
  coord_flip() +
  scale_fill_manual(values = c("-50% Parameter" = "#1B4F72", "+50% Parameter" = "#C0392B")) +
  labs(
    title = "Local Sensitivity Analysis (±50% Malnutrition Covariates)",
    subtitle = paste0("Reference: 3-year-old SAM child on 15 mg/kg (Baseline AUC0-24 = ",
                      round(base_auc, 1), " mg·h/L)"),
    x = NULL,
    y = "Change in Plasma AUC0-24 (%)",
    fill = "Perturbation"
  ) +
  theme_minimal(base_size = 12) +
  theme(legend.position = "bottom")

ggsave("figures/Figure4_Sensitivity_Tornado.png", plot = p_fig4,
       width = 8.5, height = 4.8, dpi = 300, bg = "white")

cat("Export complete! Check your 'figures/' and 'results/' folders.\n")