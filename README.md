# Vancomycin Dosing under Different Conditions
## STAT1560 Final Project | December 2026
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
- **PK parameters:** taken from published population models and equations (see Methods and References below)
- **No data files stored in repository:** NHANES tables are downloaded from the CDC each time code runs

## Methods

1. Download and merge the three NHANES tables by participant ID (`SEQN`), then filter to adults with complete data.
2. Derive covariates:
   - BMI category (Underweight, Normal, Overweight, Obese) with `case_when()`
   - Creatinine clearance (CrCl) using the Cockcroft-Gault equation, using actual body weight
   - Renal function category from CrCl: Normal (>= 90 mL/min), Mild (60 to 89), Moderate (30 to 59), Severe(< 30)
3. Build a virtual cohort by resampling NHANES rows and adding log-normal random variability to clearance and volume of distribution.
4. Simulate a one-compartment model for each patient under each strategy, summing the contribution of every dose.
5. Compute 24-hour AUC at steady state (and peak and trough concentrations) per patient and strategy, then classify exposure as Low, Target, or High. Steady state is found for each patient individually (~7 half-lives), so that slow-clearing patients are taken care of.
6. Summarize the percent Low, Target, and High by strategy and subgroup (age, sex, BMI category, and renal function) with `sum_table()`.
7. Run sensitivity analyses on clearance variability (`cv` = .1, .3, .5) and the target range window (standard 400-600 mg * h/L vs. narrow window 450-550 mg * h/L).

### Model assumptions and simplifications

- For Vancomycin, I assume a one-compartment model; each dose is treated as an instantaneous injection with no infusion time.
- Clearance from CrCl: `CL (mL/min) = 0.689 * CrCl + 3.66`, converted to L/h. Volume of distribution: `0.7 L/kg * weight`.
- Random variability is log-normal with mean 1 and coefficient of variation `cv` (default 0.3), applied independently to clearance and volume.
- Renal-adjusted intervals: 12 h if CrCl >= 90, 24 h if CrCl is 50-89, 48 h otherwise. These cutoffs are estimates and don't match the renal category boundaries above, so some categories contain patients on different intervals.
- Survey weights from NHANES are not used, so results describe the virtual population and are not nationally representative.
- Cockcroft-Gault with actual body weight can overestimate kidney function in obese patients.

## Project structure

```
vancomycin-dosing/
├── README.md
├── 1_cohort.R            # user_cohort(): NHANES download, cleaning, covariates
├── 2_virtual_cohort.R    # PK and dosing functions, simulation, summaries,
│                         # sensitivity analysis, plots
├── 3_checks.R            # tests for the functions and the full pipeline
└── results/              # output tables and figures (created by the scripts)
```

No data files are stored in this repo. NHANES tables are downloaded from the
CDC each run, so an internet connection is require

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
| `sim_patient(cl, vd, dose, interval)` | Simulates one patient at steady state, returns 24-hr AUC, peak, and trough |
| `run_strategy(virtual, strategy)` | Applies a dosing strategy to every virtual patient and classifies its exposure |
| `sum_table(results, by)` | Summary table of exposure percentages by group and subgroup |

## Planned outputs

- A table of Low, Target, and High percentages by strategy and subgroup
- A bar chart of exposure category by strategy, grouped by renal function
- A density plot of AUC by strategy with the therapeutic window marked

## Checks

Run `source("3_checks.R")`. It stops with an error if any check fails and prints "All checks passed!" otherwise. It verifies that:

* the cohort has only adults and no missing values
* the virtual cohort has the requested number of patients, and all clearances and volumes are positive
* simulated 24-hour AUC matches the analytic answer (daily dose / clearance) within 1%
* the trough concentration is below the peak
* `exposure()` labels Low, Target, and High correctly
* `dosing()` returns the expected interval for a renal-impaired patient
* the full results contain 6,000 rows (2,000 patients x 3 strategies) with no missing AUC

### Validation of the concentration model

R's built-in `Theoph` dataset was initially considered, but it records oral theophylline and this model is intravenous with no absorption phase, so it is not a representative comparison. Instead, `2_virtual_cohort.R` includes plots and tables showing that the model behaves as expected:

* concentrations jump after each dose and decline between doses
* repeated doses approach a repeating steady-state pattern
* concentrations at the same point in consecutive dosing intervals converge

## Limitations
* Instantaneous dosing; real vancomycin is infused over 1 to 2 hours.
* Cockcroft-Gault with actual body weight can overestimate clearance in obese patients.
* Volume of distribution is scaled by weight only.
* Renal dosing cutoffs are estimated, not taken from a clinical guideline.
* Results come from a simulation and are not clinical dosing advice.

## References

- NHANES, National Center for Health Statistics, CDC. https://wwwn.cdc.gov/nchs/nhanes
- Paul, A. *Mastering Health Data Science Using R.* https://alicepaul.github.io/health-data-science-using-r/
- Vancomycin clearance equation (Matzke)
- Renal dosing guideline for interval cutoffs
