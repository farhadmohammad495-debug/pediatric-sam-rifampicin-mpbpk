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