library(mrgsolve)
library(dplyr)
library(tidyr)
library(ggplot2)

# 1. Define the Pediatric + Malnutrition 9-Compartment mPBPK Model
rif_ped_mal_code <- '
$PROB Stage 3: Pediatric Malnutrition mPBPK Model (Rifampicin)

$PARAM
// Patient covariates (defaults = 3-year-old healthy child)
AGE = 3.0,    // Age (years)
WT  = 14.0,   // Body weight (kg)
WHZ = 0.0,    // Weight-for-Height Z-score (wasting; < -3 = SAM)
HAZ = 0.0,    // Height-for-Age Z-score (stunting; < -3 = severe)

// Drug-specific adult baseline parameters
KA       = 1.2,
FA_BASE  = 0.90,
FUP_BASE = 0.15,
BP       = 0.90,
CL_INT_A = 65.0,
CL_R_A   = 1.0,

// Calibrated partition coefficients
KP_GUT    = 1.5,
KP_SPLEEN = 1.2,
KP_LIVER  = 3.5,
KP_KIDNEY = 2.0,
KP_LUNG   = 1.5,
KP_OTHER  = 0.4,

// Malnutrition sensitivity coefficients (literature-informed placeholders)
THETA_VLIV = 0.08, // Liver volume reduction per unit negative WHZ
THETA_CL   = 0.07, // Intrinsic clearance reduction per unit negative WHZ
THETA_ALB  = 0.12, // FUP increase (hypoalbuminemia) per unit negative WHZ
THETA_STNT = 0.05, // FUP increase per unit negative HAZ
THETA_GUT  = 0.08  // Gut absorption (Fa) reduction per unit negative WHZ

$CMT GUT_LUMEN GUT SPLEEN LIVER KIDNEY LUNG OTHER ART VEN

$MAIN
// 1. Allometric scaling factors relative to 70 kg adult
double WT_RATIO = WT / 70.0;
double Q_SCALE  = pow(WT_RATIO, 0.75);

// 2. Pediatric ontogeny (Post-Menstrual Age in weeks)
double PMA = AGE * 52.0 + 40.0;
double MF_HEP = pow(PMA, 2.0) / (pow(55.0, 2.0) + pow(PMA, 2.0));
double MF_REN = pow(PMA, 3.4) / (pow(47.7, 3.4) + pow(PMA, 3.4));

// 3. Restrict malnutrition penalties to negative Z-scores only
double WHZ_NEG = (WHZ < 0.0) ? WHZ : 0.0;
double HAZ_NEG = (HAZ < 0.0) ? HAZ : 0.0;

// 4. Scaled organ volumes (L)
double V_GUT    = 1.65  * WT_RATIO;
double V_SPLEEN = 0.18  * WT_RATIO;
double V_LIVER  = 1.80  * WT_RATIO * (1.0 + THETA_VLIV * WHZ_NEG);
double V_KIDNEY = 0.31  * WT_RATIO;
double V_LUNG   = 0.50  * WT_RATIO;
double V_OTHER  = 60.16 * WT_RATIO;
double V_ART    = 1.80  * WT_RATIO;
double V_VEN    = 3.60  * WT_RATIO;

// 5. Scaled blood flows (L/h)
double Q_CO     = 336.0 * Q_SCALE;
double Q_GUT    = 50.4  * Q_SCALE;
double Q_SPLEEN = 10.1  * Q_SCALE;
double Q_HA     = 21.8  * Q_SCALE;
double Q_KIDNEY = 63.8  * Q_SCALE;
double Q_LIVER  = Q_HA + Q_GUT + Q_SPLEEN;
double Q_OTHER  = Q_CO - Q_LIVER - Q_KIDNEY;

// 6. Malnutrition-adjusted drug disposition parameters
double FUP    = FUP_BASE * (1.0 - THETA_ALB * WHZ_NEG - THETA_STNT * HAZ_NEG);
if (FUP > 0.50) FUP = 0.50; // Physiological cap

double FA     = FA_BASE * (1.0 + THETA_GUT * WHZ_NEG);
if (FA < 0.25) FA = 0.25;   // Physiological floor
F_GUT_LUMEN   = FA;

double CL_INT = CL_INT_A * Q_SCALE * MF_HEP * (1.0 + THETA_CL * WHZ_NEG);
double CL_R   = CL_R_A   * Q_SCALE * MF_REN;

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

dxdt_GUT_LUMEN = -KA * GUT_LUMEN;
dxdt_GUT       =  KA * GUT_LUMEN + Q_GUT * (C_ART - CB_GUT);
dxdt_SPLEEN    =  Q_SPLEEN * (C_ART - CB_SPLEEN);
dxdt_LIVER     =  Q_HA * C_ART + Q_GUT * CB_GUT + Q_SPLEEN * CB_SPLEEN
                  - Q_LIVER * CB_LIVER - FUP * CL_INT * (C_LIVER / KP_LIVER);
dxdt_KIDNEY    =  Q_KIDNEY * (C_ART - CB_KIDNEY) - CL_R * (C_KIDNEY / KP_KIDNEY);
dxdt_LUNG      =  Q_CO * (C_VEN - CB_LUNG);
dxdt_OTHER     =  Q_OTHER * (C_ART - CB_OTHER);
dxdt_ART       =  Q_CO * (CB_LUNG - C_ART);
dxdt_VEN       =  Q_LIVER * CB_LIVER + Q_KIDNEY * CB_KIDNEY + Q_OTHER * CB_OTHER
                  - Q_CO * C_VEN;

$TABLE
double CP_VEN        = (VEN / V_VEN) / BP;
double C_LUNG_TISSUE = LUNG / V_LUNG;

$CAPTURE CP_VEN C_LUNG_TISSUE FUP FA
'

# 2. Compile the pediatric malnutrition model
mod_ped <- mcode("rif_ped_mal", rif_ped_mal_code)

# 3. Build a 2-patient comparison dataset (both on WHO 15 mg/kg dose)
patients <- data.frame(
  ID    = c(1, 2),
  Group = c("Healthy (WHZ=0, HAZ=0)", "SAM (WHZ=-3, HAZ=-3)"),
  AGE   = c(3.0, 3.0),
  WT    = c(14.0, 10.0),
  WHZ   = c(0.0, -3.0),
  HAZ   = c(0.0, -3.0),
  amt   = c(14.0 * 15, 10.0 * 15), # WHO 15 mg/kg dosing
  cmt   = 1,
  evid  = 1,
  time  = 0
)

# 4. Run 24-hour simulation
sim_ped <- mod_ped %>%
  data_set(patients) %>%
  mrgsim(end = 24, delta = 0.1) %>%
  as.data.frame() %>%
  left_join(select(patients, ID, Group), by = "ID")

# 5. Print PK comparison table
ped_summary <- sim_ped %>%
  group_by(Group) %>%
  summarise(
    Plasma_Cmax = max(CP_VEN),
    Plasma_AUC24 = sum(diff(time) * (head(CP_VEN, -1) + tail(CP_VEN, -1)) / 2),
    Lung_Cmax   = max(C_LUNG_TISSUE),
    Lung_AUC24  = sum(diff(time) * (head(C_LUNG_TISSUE, -1) + tail(C_LUNG_TISSUE, -1)) / 2),
    FUP_used    = first(FUP),
    FA_used     = first(FA)
  )
print(ped_summary)

# 6. Plot Healthy vs. SAM (Plasma & Lung)
plot_ped <- sim_ped %>%
  select(time, Group, `Venous Plasma` = CP_VEN, `Lung Tissue` = C_LUNG_TISSUE) %>%
  pivot_longer(c(`Venous Plasma`, `Lung Tissue`),
               names_to = "Site", values_to = "Concentration")

ggplot(plot_ped, aes(x = time, y = Concentration, color = Group)) +
  geom_line(linewidth = 1) +
  geom_hline(yintercept = 8, linetype = "dashed", color = "gray40") +
  facet_wrap(~Site) +
  scale_color_manual(values = c("Healthy (WHZ=0, HAZ=0)" = "#1B4F72",
                                "SAM (WHZ=-3, HAZ=-3)"   = "#C0392B")) +
  labs(
    title = "Stage 3: 3-Year-Old Healthy vs. SAM Child (WHO 15 mg/kg Rifampicin)",
    subtitle = "Dashed line = 8 mg/L clinical target Cmax threshold",
    x = "Time (hours)",
    y = "Concentration (mg/L)",
    color = "Nutritional Status"
  ) +
  theme_minimal() +
  theme(legend.position = "bottom")