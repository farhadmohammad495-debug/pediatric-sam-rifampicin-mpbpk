install.packages("mrgsolve")

install.packages(c("mrgsolve", "dplyr", "ggplot2"))
Sys.which("make")

library(mrgsolve)
library(dplyr)
library(ggplot2)

# 1. Define the 1-compartment oral PK model
rif_1cmt_code <- '
$PROB Stage 1: 1-Compartment Oral Rifampicin Prototype

$PARAM
KA = 1.2,   // Absorption rate constant (1/h)
CL = 10.0,  // Clearance (L/h)
V  = 50.0   // Volume of distribution (L)

$CMT GUT CENT

$MAIN
double KE = CL / V; // Elimination rate constant (1/h)

$ODE
dxdt_GUT  = -KA * GUT;
dxdt_CENT =  KA * GUT - KE * CENT;

$TABLE
double CP = CENT / V; // Plasma concentration (mg/L)

$CAPTURE CP
'

# 2. Compile the model
mod <- mcode("rif_1cmt", rif_1cmt_code)

# 3. Define a 600 mg oral dose into compartment 1 (GUT), every 24h for 3 days
dose_regimen <- ev(amt = 600, cmt = 1, ii = 24, addl = 2)

# 4. Simulate for 72 hours
sim_out <- mod %>%
  ev(dose_regimen) %>%
  mrgsim(end = 72, delta = 0.1) %>%
  as.data.frame()

# 5. Quick summary check (Cmax and Tmax after the first dose)
first_dose_pk <- sim_out %>%
  filter(time <= 24) %>%
  summarise(
    Cmax_mg_L = max(CP),
    Tmax_h    = time[which.max(CP)]
  )
print(first_dose_pk)

# 6. Plot plasma concentration vs. time
ggplot(sim_out, aes(x = time, y = CP)) +
  geom_line(color = "#1B4F72", linewidth = 1) +
  geom_hline(yintercept = 8, linetype = "dashed", color = "darkred") +
  labs(
    title = "Stage 1 Prototype: Adult Oral Rifampicin (600 mg QD)",
    subtitle = "Dashed line = typical target Cmax threshold (8 mg/L)",
    x = "Time (hours)",
    y = "Plasma Concentration (mg/L)"
  ) +
  theme_minimal()



library(mrgsolve)
library(dplyr)
library(tidyr)
library(ggplot2)

# 1. Define the 9-compartment Adult mPBPK model for Rifampicin
rif_mpbpk_code <- '
$PROB Stage 2: 9-Compartment Adult mPBPK Model (Rifampicin, 70 kg)

$PARAM
// Drug-specific parameters (Rifampicin baseline)
KA     = 1.2,    // Oral absorption rate constant (1/h)
FA     = 0.90,   // Fraction absorbed from gut lumen
FUP    = 0.15,   // Fraction unbound in plasma
BP     = 0.90,   // Blood-to-plasma concentration ratio
CL_INT = 65.0,   // Unbound hepatic intrinsic clearance (L/h)
CL_R   = 1.0,    // Renal plasma clearance (L/h)

// Tissue-to-plasma partition coefficients (Kp)
KP_GUT    = 1.5,
KP_SPLEEN = 1.2,
KP_LIVER  = 3.5,
KP_KIDNEY = 2.0,
KP_LUNG   = 1.5,
KP_OTHER  = 0.7,

// Adult 70 kg physiological organ volumes (L)
V_GUT    = 1.65,
V_SPLEEN = 0.18,
V_LIVER  = 1.80,
V_KIDNEY = 0.31,
V_LUNG   = 0.50,
V_OTHER  = 60.16,
V_ART    = 1.80,
V_VEN    = 3.60,

// Adult 70 kg regional blood flows (L/h)
Q_CO     = 336.0,
Q_GUT    = 50.4,
Q_SPLEEN = 10.1,
Q_HA     = 21.8,  // Hepatic artery
Q_KIDNEY = 63.8

$CMT GUT_LUMEN GUT SPLEEN LIVER KIDNEY LUNG OTHER ART VEN

$MAIN
F_GUT_LUMEN = FA; // Apply oral fraction absorbed to the dose

// Derived blood flows to guarantee exact mass balance
double Q_LIVER = Q_HA + Q_GUT + Q_SPLEEN;
double Q_OTHER = Q_CO - Q_LIVER - Q_KIDNEY;

$ODE
// Organ & blood concentrations (mg/L)
double C_GUT    = GUT    / V_GUT;
double C_SPLEEN = SPLEEN / V_SPLEEN;
double C_LIVER  = LIVER  / V_LIVER;
double C_KIDNEY = KIDNEY / V_KIDNEY;
double C_LUNG   = LUNG   / V_LUNG;
double C_OTHER  = OTHER  / V_OTHER;
double C_ART    = ART    / V_ART;
double C_VEN    = VEN    / V_VEN;

// Venous blood concentrations leaving each organ (mg/L)
double CB_GUT    = (C_GUT    / KP_GUT)    * BP;
double CB_SPLEEN = (C_SPLEEN / KP_SPLEEN) * BP;
double CB_LIVER  = (C_LIVER  / KP_LIVER)  * BP;
double CB_KIDNEY = (C_KIDNEY / KP_KIDNEY) * BP;
double CB_LUNG   = (C_LUNG   / KP_LUNG)   * BP;
double CB_OTHER  = (C_OTHER  / KP_OTHER)  * BP;

// 1. Gut Lumen (oral dose site)
dxdt_GUT_LUMEN = -KA * GUT_LUMEN;

// 2. Gut Tissue
dxdt_GUT = KA * GUT_LUMEN + Q_GUT * (C_ART - CB_GUT);

// 3. Spleen
dxdt_SPLEEN = Q_SPLEEN * (C_ART - CB_SPLEEN);

// 4. Liver (dual blood supply + hepatic metabolism)
dxdt_LIVER = Q_HA * C_ART + Q_GUT * CB_GUT + Q_SPLEEN * CB_SPLEEN
             - Q_LIVER * CB_LIVER
             - FUP * CL_INT * (C_LIVER / KP_LIVER);

// 5. Kidneys (renal excretion)
dxdt_KIDNEY = Q_KIDNEY * (C_ART - CB_KIDNEY)
              - CL_R * (C_KIDNEY / KP_KIDNEY);

// 6. Lungs (pulmonary TB target site)
dxdt_LUNG = Q_CO * (C_VEN - CB_LUNG);

// 7. Lumped Other Tissues
dxdt_OTHER = Q_OTHER * (C_ART - CB_OTHER);

// 8. Arterial Blood
dxdt_ART = Q_CO * (CB_LUNG - C_ART);

// 9. Venous Blood
dxdt_VEN = Q_LIVER * CB_LIVER + Q_KIDNEY * CB_KIDNEY + Q_OTHER * CB_OTHER
           - Q_CO * C_VEN;

$TABLE
double CP_VEN = (VEN / V_VEN) / BP;  // Venous plasma concentration (mg/L)
double C_LUNG_TISSUE = LUNG / V_LUNG; // Total lung tissue concentration (mg/L)

$CAPTURE CP_VEN C_LUNG_TISSUE
'

# 2. Compile the 9-compartment model
mod_adult <- mcode("rif_adult_mpbpk", rif_mpbpk_code)

# 3. Simulate 600 mg oral Rifampicin once daily for 3 days (72 hours)
dose_adult <- ev(amt = 600, cmt = 1, ii = 24, addl = 2)

sim_adult <- mod_adult %>%
  ev(dose_adult) %>%
  mrgsim(end = 72, delta = 0.1) %>%
  as.data.frame()

# 4. Calculate Day 1 PK metrics (Cmax, Tmax, AUC0-24) using trapezoidal rule
day1 <- sim_adult %>% filter(time <= 24)

pk_summary <- day1 %>%
  summarise(
    Plasma_Cmax_mg_L = max(CP_VEN),
    Plasma_Tmax_h    = time[which.max(CP_VEN)],
    Plasma_AUC24     = sum(diff(time) * (head(CP_VEN, -1) + tail(CP_VEN, -1)) / 2),
    Lung_Cmax_mg_L   = max(C_LUNG_TISSUE),
    Lung_AUC24       = sum(diff(time) * (head(C_LUNG_TISSUE, -1) + tail(C_LUNG_TISSUE, -1)) / 2)
  )
print(pk_summary)

# 5. Reshape and plot Plasma vs. Lung concentration-time curves
plot_data <- sim_adult %>%
  select(time, `Venous Plasma` = CP_VEN, `Lung Tissue` = C_LUNG_TISSUE) %>%
  pivot_longer(-time, names_to = "Compartment", values_to = "Concentration")

ggplot(plot_data, aes(x = time, y = Concentration, color = Compartment)) +
  geom_line(linewidth = 1) +
  geom_hline(yintercept = 8, linetype = "dashed", color = "gray40") +
  scale_color_manual(values = c("Venous Plasma" = "#1B4F72", "Lung Tissue" = "#B03A2E")) +
  labs(
    title = "Stage 2: 9-Compartment Adult mPBPK Model (Rifampicin 600 mg QD)",
    subtitle = "Dashed line = 8 mg/L clinical target plasma Cmax threshold",
    x = "Time (hours)",
    y = "Concentration (mg/L)",
    color = "Site"
  ) +
  theme_minimal()

print(pk_summary)








