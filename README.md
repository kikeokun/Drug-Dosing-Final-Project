# Vancomycin Dosing under Different Conditions

This project will simulate three vancomycin dosing conditions in a virtual population built from NHANES and compare how often each condition maintains the target exposure range. The goal is to see which strategy keeps the most patients in the therapeutic exposure range, and how that varies by age, sex, BMI category, and renal function.


## Research question

Which vancomycin dosing strategy gives the highest proportion of patients in the therapeutic range (24-hour AUC of 400-600 mg*h/L) while minimizing the proportion above 600 mg*h/L? How does this vary by age, sex, BMI category, and renal function?

## Dosing strategies

| Strategy | Regimen |
|---|---|
| Fixed | 1000 mg every 12 hours |
| Weight-based | 15 mg/kg every 12 hours |
| Weight-based, renal-adjusted | 15 mg/kg, with the interval set by estimated creatinine clearance |

**Hypothesis:** Fixed and weight-based dosing will over-dose patients with reduced kidney function, and the renal-adjusted strategy will correct this.

## Background

Vancomycin is an antibiotic used for serious gram-positive infections such as MRSA. It has a narrow therapeutic window: too little exposure risks treatment failure, and too much increases the risk of kidney damage. Because vancomycin is cleared mainly by the kidneys, the right dose depends heavily on renal function.

## Data

- **Population:** NHANES 2021-2023 cycle (file suffix `_L`), accessed with the `nhanesA` R package
  - `DEMO_L`: demographics (age, sex)
  - `BMX_L`: body measures (weight, height, BMI)
  - `BIOPRO_L`: standard biochemistry (serum creatinine)
- **Cohort:** adults (age 18 and older) with complete data for all variables above
- **Validation:** R's built-in `Theoph` dataset (theophylline concentration over time), used to check that the concentration function produces a true concentration curve
- **PK parameters:** taken from published population models and equations (see Methods and References)

## Methods

1. Download and merge the three NHANES tables by participant ID (`SEQN`), then filter to adults with complete data.
2. Derive covariates:
   - BMI category (Underweight, Normal, Overweight, Obese) with `case_when()`
   - Creatinine clearance (CrCl) using the Cockcroft-Gault equation, using actual body weight
   - Renal function category (Normal, Mild, Moderate, Severe) based on CrCl
3. Build a virtual cohort by resampling NHANES rows and adding log-normal random variability to clearance and volume of distribution.
4. Simulate a one-compartment model for each patient under each strategy, summing the contribution of every dose.
5. Compute 24-hour AUC at steady state (and peak and trough concentrations) per patient and strategy, then classify exposure as Low, Target, or High.
6. Summarize the percent Low, Target, and High by strategy and subgroup with `group_by()` and `summarize()`.
7. Run sensitivity analyses on clearance variability and the target range window.

### Model assumptions and simplifications

- One-compartment model; each dose is treated as an instantaneous injection (no infusion time).
- Clearance from CrCl: `CL (mL/min) = 0.689 * CrCl + 3.66`, converted to L/h. Volume of distribution: `0.7 L/kg * weight`. *(Confirm these against the published source before reporting.)*
- Random variability is log-normal with mean 1 and coefficient of variation `cv` (default 0.3).
- Renal-adjusted intervals: 12 h if CrCl >= 90, 24 h if CrCl is 50-89, 48 h otherwise. *(Placeholder cutoffs; replace with a published dosing guideline.)*
- Survey weights from NHANES are not used, so results describe the virtual population and are not nationally representative.
- Cockcroft-Gault with actual body weight can overestimate kidney function in obese patients.

## Functions

| Function | Purpose |
|---|---|
| `user_cohort()` | Builds the cleaned adult cohort with BMI category, CrCl, and renal category |
| `pk_parameters(crcl, wt)` | Returns an individual's clearance (CL) and volume of distribution (Vd) |
| `virtual_coh(cohort, n, cv)` | Builds the virtual cohort of `n` patients with variability `cv` |
| `dosing(strategy, wt, crcl)` | Returns dose and interval for `"fixed"`, `"weight"`, or `"renal"` |
| `conc(cl, vd, dose, interval, time)` | Concentration over time, summing the contribution of every dose |
| `auc(conc, time)` | Area under the curve by the trapezoidal rule |
| `exposure(auc, low, high)` | Classifies AUC as Low, Target, or High |
| `sum_table(results, by)` | Summary table of exposure percentages by group *(not yet written)* |

## Planned outputs

- A table of Low, Target, and High percentages by strategy and subgroup
- A bar chart of exposure category by strategy, grouped by renal function
- A density plot of AUC by strategy with the therapeutic window marked

## Project structure

```
vancomycin-dosing/
├── README.md
├── 01_cohort.R            # user_cohort(): data download, cleaning, covariates
├── 02_virtual_cohort.R    # PK and dosing functions, virtual cohort
└── data/                  # (if any local files are used)
```

## How to run

1. Install the required packages:

   ```r
   install.packages(c("tidyverse", "nhanesA"))
   ```

2. Open the RStudio project and run the scripts in order:

   ```r
   source("01_cohort.R")
   source("02_virtual_cohort.R")
   ```

An internet connection is needed the first time, because NHANES tables are downloaded from the CDC. Scripts use `set.seed()` so random results are reproducible.

## Status

Work in progress. The cohort, PK parameter, virtual cohort, dosing, concentration, AUC, and exposure functions are written and tested on example patients. Still to do: full simulation across all patients and strategies, steady-state handling for patients with very low clearance, `Theoph` validation, summary tables and plots, and sensitivity analysis.

## References

- NHANES, National Center for Health Statistics, CDC. https://wwwn.cdc.gov/nchs/nhanes
- Paul, A. *Mastering Health Data Science Using R.* https://alicepaul.github.io/health-data-science-using-r/
- Cockcroft DW, Gault MH. Prediction of creatinine clearance from serum creatinine. *Nephron.* 1976.
- Vancomycin clearance equation: Matzke et al., 1984 *(verify citation and values)*
- Renal dosing guideline for interval cutoffs: *(add source)*
