```

## Model Summary

- **Compartments (9):** Gut lumen, gut tissue, spleen, liver (dual hepatic artery and portal vein perfusion), kidneys, lungs, lumped remaining tissues, arterial blood, and venous blood.
- **Adult verification (70 kg, 600 mg single oral dose):** Venous plasma `Cmax` = 8.20 mg/L, `Tmax` = 1.7 h, `AUC0-24` = 49.55 mg·h/L; lung tissue `AUC0-24` = 74.33 mg·h/L; mass conservation verified at 540.0 mg (600 mg × `Fa` 0.90).
- **Pediatric virtual trial:** 500 healthy and 500 SAM virtual children (ages 1–10 years) simulated across 15, 20, and 25 mg/kg regimens with log-normal inter-individual variability on `CLint` (30% CV), `ka` (30% CV), and `fup` (15% CV).

## Summary of Simulation Results

### Virtual Trial Target Attainment (N = 500 per arm)

| Arm | Median Plasma AUC0-24 (IQR) | Median Cmax (mg/L) | PTA (AUC0-24 >= 40) | PTA (Cmax >= 8) | Median Lung AUC0-24 |
| :--- | :--- | :--- | :--- | :--- | :--- |
| Healthy (15 mg/kg) | 62.5 (24.4) | 12.8 | 90.0% | 99.8% | 93.8 |
| SAM (15 mg/kg, WHO) | 36.0 (16.5) | 9.00 | 38.8% | 75.2% | 54.0 |
| SAM (20 mg/kg) | 48.0 (22.0) | 12.0 | 73.2% | 97.4% | 72.0 |
| SAM (25 mg/kg) | 60.0 (27.5) | 15.0 | 90.6% | 99.8% | 90.0 |

*Units: AUC0-24 in mg·h/L; Cmax in mg/L.*

### Local Sensitivity Analysis (±50% Perturbation, 3-Year-Old SAM Reference)

| Covariate | Base Value | AUC0-24 (-50%) | AUC0-24 (+50%) | Total Spread |
| :--- | :--- | :--- | :--- | :--- |
| Gut enteropathy (`Fa` via WHZ) | 0.08 | 43.0 | 31.2 | 31.6% |
| Hepatic clearance (`CLint` via WHZ) | 0.07 | 33.1 | 42.3 | 24.8% |
| Hypoalbuminemia (`fup` via WHZ) | 0.12 | 41.7 | 33.4 | 22.1% |
| Stunting protein binding (`fup` via HAZ) | 0.05 | 38.9 | 35.5 | 9.14% |
| Liver volume reduction (`Vliver` via WHZ) | 0.08 | 37.1 | 37.1 | 0.0025% |

## Requirements

- R >= 4.1.0 (tested on R 4.6.1 with RTools 4.5 on Windows)
- Packages: `mrgsolve`, `dplyr`, `tidyr`, `ggplot2`

## Reproduction

Run the Scripts in sequence from the repository root:

```r
source("Scripts/stage2b_adult_calibration.R")
source("Scripts/stage3_pediatric_malnutrition.R")
source("Scripts/stage4_virtual_trial.R")
source("Scripts/stage4b_sensitivity_analysis.R")
source("Scripts/stage5_export_figures.R")
```

## Author

Mohammad Farhad  
Department of Pharmacy, Comilla University, Bangladesh

## License

MIT License. See `LICENSE` for details.
