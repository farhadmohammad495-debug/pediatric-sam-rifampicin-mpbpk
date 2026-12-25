library(mrgsolve)
library(dplyr)
library(tidyr)
library(ggplot2)

# 1. Calibrated 9-compartment Adult mPBPK model + Mass-Balance Tracking
rif_mpbpk_cal_code <- '
$PROB Stage 2B: Calibrated Adult mPBPK Model (Rifampicin, 70 kg)

$PARAM
// Drug-specific parameters
KA     = 1.2,    // Oral absorption rate constant (1/h)
FA     = 0.90,   // Fraction absorbed from gut lumen
FUP    = 0.15,   // Fraction unbound in plasma
BP     = 0.90,   // Blood-to-plasma ratio
CL_INT = 65.0,   // Unbound hepatic intrinsic clearance (L/h)
CL_R   = 1.0,    // Renal plasma clearance (L/h)

// Partition coefficients (KP_OTHER calibrated to 0.4 for Vss ~ 39 L)
KP_GUT    = 1.5,
KP_SPLEEN = 1.2,
KP_LIVER  = 3.5,
KP_KIDNEY = 2.0,
KP_LUNG   = 1.5,
KP_OTHER  = 0.4,

// Adult 70 kg organ volumes (L)
V_GUT    = 1.65,
V_SPLEEN = 0.18,
V_LIVER  = 1.80,
V_KIDNEY = 0.31,
V_LUNG   = 0.50,
V_OTHER  = 60.16,
V_ART    = 1.80,
V_VEN    = 3.60,

// Adult 70 kg blood flows (L/h)
Q_CO     = 336.0,
Q_GUT    = 50.4,
Q_SPLEEN = 10.1,
Q_HA     = 21.8,
Q_KIDNEY = 63.8

// 9 physiological compartments + 2 cumulative elimination trackers
$CMT GUT_LUMEN GUT SPLEEN LIVER KIDNEY LUNG OTHER ART VEN ELIM_HEP ELIM_REN

$MAIN
F_GUT_LUMEN = FA;

double Q_LIVER = Q_HA + Q_GUT + Q_SPLEEN;
double Q_OTHER = Q_CO - Q_LIVER - Q_KIDNEY;

$ODE
double C_GUT    = GUT    / V_GUT;
double C_SPLEEN = SPLEEN / V_SPLEEN;
double C_LIVER  = LIVER  / V_LIVER;
double C_KIDNEY = KIDNEY / V_KIDNEY;
double C_LUNG   = LUNG   / V_LUNG;
double C_OTHER  = OTHER  / V_OTHER;
double C_ART    = ART    / V_ART;
double C_VEN    = VEN    / V_VEN;

double CB_GUT    = (C_GUT    / KP_GUT)    * BP;
double CB_SPLEEN = (C_SPLEEN / KP_SPLEEN) * BP;
double CB_LIVER  = (C_LIVER  / KP_LIVER)  * BP;
double CB_KIDNEY = (C_KIDNEY / KP_KIDNEY) * BP;
double CB_LUNG   = (C_LUNG   / KP_LUNG)   * BP;
double CB_OTHER  = (C_OTHER  / KP_OTHER)  * BP;

// Elimination rates (mg/h)
double RATE_HEP = FUP * CL_INT * (C_LIVER / KP_LIVER);
double RATE_REN = CL_R * (C_KIDNEY / KP_KIDNEY);

dxdt_GUT_LUMEN = -KA * GUT_LUMEN;
dxdt_GUT       =  KA * GUT_LUMEN + Q_GUT * (C_ART - CB_GUT);
dxdt_SPLEEN    =  Q_SPLEEN * (C_ART - CB_SPLEEN);
dxdt_LIVER     =  Q_HA * C_ART + Q_GUT * CB_GUT + Q_SPLEEN * CB_SPLEEN
                  - Q_LIVER * CB_LIVER - RATE_HEP;
dxdt_KIDNEY    =  Q_KIDNEY * (C_ART - CB_KIDNEY) - RATE_REN;
dxdt_LUNG      =  Q_CO * (C_VEN - CB_LUNG);
dxdt_OTHER     =  Q_OTHER * (C_ART - CB_OTHER);
dxdt_ART       =  Q_CO * (CB_LUNG - C_ART);
dxdt_VEN       =  Q_LIVER * CB_LIVER + Q_KIDNEY * CB_KIDNEY + Q_OTHER * CB_OTHER
                  - Q_CO * C_VEN;

// Track cumulative eliminated mass for conservation check
dxdt_ELIM_HEP  = RATE_HEP;
dxdt_ELIM_REN  = RATE_REN;

$TABLE
double CP_VEN        = (VEN / V_VEN) / BP;
double C_LUNG_TISSUE = LUNG / V_LUNG;
double TOTAL_MASS    = GUT_LUMEN + GUT + SPLEEN + LIVER + KIDNEY +
                       LUNG + OTHER + ART + VEN + ELIM_HEP + ELIM_REN;

$CAPTURE CP_VEN C_LUNG_TISSUE TOTAL_MASS
'

# 2. Compile calibrated model
mod_adult_cal <- mcode("rif_adult_mpbpk_cal", rif_mpbpk_cal_code)

# 3. Single-dose 600 mg run (24h) for Mass-Balance & Day 1 PK check
sim_day1 <- mod_adult_cal %>%
  ev(amt = 600, cmt = 1) %>%
  mrgsim(end = 24, delta = 0.1) %>%
  as.data.frame()

# 4. Print calibrated Day 1 PK metrics
pk_cal <- sim_day1 %>%
  summarise(
    Plasma_Cmax_mg_L = max(CP_VEN),
    Plasma_Tmax_h    = time[which.max(CP_VEN)],
    Plasma_AUC24     = sum(diff(time) * (head(CP_VEN, -1) + tail(CP_VEN, -1)) / 2),
    Lung_Cmax_mg_L   = max(C_LUNG_TISSUE),
    Lung_AUC24       = sum(diff(time) * (head(C_LUNG_TISSUE, -1) + tail(C_LUNG_TISSUE, -1)) / 2),
    Max_Mass_mg      = max(TOTAL_MASS),
    Min_Mass_mg      = min(TOTAL_MASS[time > 0])
  )
print(pk_cal)

# 5. Plot calibrated 24h Plasma vs. Lung profile
plot_cal <- sim_day1 %>%
  select(time, `Venous Plasma` = CP_VEN, `Lung Tissue` = C_LUNG_TISSUE) %>%
  pivot_longer(-time, names_to = "Compartment", values_to = "Concentration")

ggplot(plot_cal, aes(x = time, y = Concentration, color = Compartment)) +
  geom_line(linewidth = 1) +
  geom_hline(yintercept = 8, linetype = "dashed", color = "gray40") +
  scale_color_manual(values = c("Venous Plasma" = "#1B4F72", "Lung Tissue" = "#B03A2E")) +
  labs(
    title = "Stage 2B: Calibrated Adult mPBPK Model (Rifampicin 600 mg Single Dose)",
    subtitle = "KP_OTHER = 0.4 | Dashed line = 8 mg/L clinical target Cmax",
    x = "Time (hours)",
    y = "Concentration (mg/L)",
    color = "Site"
  ) +
  theme_minimal()

print(pk_cal)