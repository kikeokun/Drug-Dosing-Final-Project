# Vancomycin Dosing under Different Conditions
## STAT1560 Final Project | December 2026
This project will simulate three vancomycin dosing conditions in a virtual population built from NHANES and compare how often each condition maintains the target exposure range. The goal is to see which strategy keeps the most patients in the therapeutic exposure range, and how that varies by age, sex, BMI category, and renal function.


## Research question

Which vancomycin dosing strategy gives the highest proportion of patients in the therapeutic range (24-hour AUC of 400-600 mg * h/L) while minimizing the proportion above 600 mg * h/L? How does this vary by age, sex, BMI category, and renal function?

## Dosing strategies

| Strategy | Regimen |
|---|---|
| Fixed | 1000 mg every 12 hours |
| Weight-based | 15 mg/kg every 12 hours |
| Weight-based, renal-adjusted | 15 mg/kg, with the interval set by estimated creatinine clearance |

**Hypothesis:** Fixed and weight-based dosing will over-dose patients with reduced kidney function, and the renal-adjusted strategy will correct this.

## Background

Vancomycin is an antibiotic used for serious gram-positive infections such as MRSA. It has a narrow therapeutic window: too little exposure risks treatment failure, and too much increases the risk of kidney damage. Because vancomycin is cleared mainly by the kidneys, the right dose depends heavily on a patient's renal function.

## Data and Simulation Setup

- **Population:** NHANES 2021-2023 cycle (file suffix `_L`), accessed with the `nhanesA` R package
  - `DEMO_L`: demographics (age, sex)
  - `BMX_L`: body measures (weight, height, BMI)
  - `BIOPRO_L`: standard biochemistry (serum creatinine)
- **Cohort:** adults (age 18 and older) with complete data for all variables above
- **No data files stored in repository:** NHANES tables are downloaded from the CDC each time code runs. Internet is required to load data.

## Methods

1. Download and merge the three NHANES tables by participant ID (`SEQN`), then filter to adults with complete data.
2. Derive covariates:
   - BMI category (Underweight, Normal, Overweight, Obese) with `case_when()`
   - Creatinine clearance (CrCl) using the Cockcroft-Gault equation, using actual body weight
   - Renal function category from CrCl: Normal (>= 90 mL/min), Mild (60 to 89), Moderate (30 to 59), Severe(< 30)
3. Build a virtual cohort of 2,000 patients by resampling NHANES rows and adding log-normal random variability to clearance and volume of distribution.
4. Simulate a one-compartment model for each patient under each strategy, summing the contribution of every dose.
5. Compute 24-hour AUC at steady state (including peak and trough concentrations) per patient and strategy, then classify exposure as Low, Target, or High. Steady state is found for each patient individually (~7 half-lives), so that slow-clearing patients are taken care of.
6. Summarize the percent Low, Target, and High by strategy and subgroup (age, sex, BMI category, and renal function) with `sum_table()`.
7. Run sensitivity analyses on clearance variability (`cv` = .1, .3, .5) and the target range window (standard 400-600 mg * h/L vs. narrow window 450-550 mg * h/L).

### Model assumptions and simplifications

- For Vancomycin, I assume a one-compartment model; each dose is treated as an instantaneous IV injection with no infusion time or absorption phase.
- Clearance from CrCl: `CL (mL/min) = 0.689 * CrCl + 3.66`, converted to L/h. Volume of distribution: `0.7 L/kg * weight`.
- Random variability is log-normal with mean 1 and coefficient of variation `cv` (default 0.3), applied independently to clearance and volume.
- Renal-adjusted intervals: 12 h if CrCl >= 90, 24 h if CrCl is 50-89, 48 h otherwise. These cutoffs are estimates and don't match the renal category boundaries above, so some categories contain patients on different intervals.
- Survey weights from NHANES are not used, so results describe the virtual population and are not nationally representative.

A useful thing abuot this model is that at steady state, "24-hr AUC = daily / clearance", regardless of the interval or volume of distribution. Volume only affects peaks and troughs. This is what the main correctness check is built on.

## Project structure

```
vancomycin-dosing/
├── README.md
├── vancomycin-dosing.Rproj  # open this first so the working directory is the project root
├── cohort_prep.R            # Step-by-step walkthrough of the NHANES cleaning and covariates
│                            #   (exploratory version of user_cohort(); not needed to run the pipeline)
├── PK_functions.R           # Steps 1-6: all functions (cohort, PK parameters, dosing,
│                            #   concentration, AUC, exposure, simulation, summary table),
│                            #   plus the main run of 2,000 virtual patients x 3 strategies
├── PK_analysis.R            # Steps 6-7: subgroup tables, sensitivity analyses,
│                            #   validation plots, saved tables and figures
├── PK_tests.R               # tests for the functions and the full pipeline
└── results/                 # output tables and figures (created by R scripts)
    ├── overall_table.csv
    ├── age_table.csv, sex_table.csv, bmi_table.csv, renal_table.csv
    ├── exposure_by_renal_cat.png
    └── auc_density.png
```

**R script Connections:**

`PK_functions.R` defines every function, calls `user_cohort()` to build `cohort2`, and then builds `virtual` and `results`. `PK_analysis.R` uses those objects, so **run `PK_functions.R` before `PK_analysis.R`** in the same R session.

## How to use code

```r
# 1. open vancomycin-dosing.Rproj in RStudio, then:
source("PK_functions.R") # defines functions, builds cohort2, virtual, results
 
# 2. build a small cohort and look at it
cohort <- user_cohort() # clean adult NHANES cohort
head(cohort[, c("age", "sex", "wt", "crcl", "renal_cat")])
 
# 3. one patient: clearance and volume, regimen, steady-state exposure
pk_parameters(crcl = 100, wt = 80) # cl (L/h) and vd (L)
dosing("renal", wt = c(80, 60), crcl = c(100, 40))
sim_patient(cl = 4.35, vd = 56, dose = 1200, interval = 12)
#> auc24 ~ 551.7 mg*h/L  (= 2400 mg/day / 4.35 L/h)
 
# 4. a virtual population under one strategy
set.seed(1560)
virtual <- virtual_coh(cohort, n = 500, cv = 0.3)
fixed   <- run_strategy(virtual, "fixed")
table(fixed$exposure)
 
# 5. percent Low / Target / High by renal function for all strategies
sum_table(results, by = "renal_cat")
 
# 6. full analysis: tables, sensitivity analyses, figures
source("PK_analysis.R")
```

## Functions

| Function | Purpose |
|---|---|
| `user_cohort()` | Builds the cleaned adult cohort with BMI category, CrCl, and renal category |
| `pk_parameters(crcl, wt)` | Returns an individual's clearance (CL, L/h) and volume of distribution (Vd, L) |
| `virtual_coh(cohort, n, cv)` | Builds the virtual cohort of `n` patients with variability `cv` |
| `dosing(strategy, wt, crcl)` | Returns dose (mg) and interval (h) for `"fixed"`, `"weight"`, or `"renal"` |
| `conc(cl, vd, dose, interval, time)` | Concentration over time, summing the contribution of every dose |
| `auc(conc, time)` | Area under the curve by the trapezoidal rule |
| `exposure(auc, low, high)` | Classifies AUC as Low, Target, or High |
| `sim_patient(cl, vd, dose, interval)` | Simulates one patient at steady state, returns 24-h AUC, peak, and trough |
| `run_strategy(virtual, strategy)` | Applies a dosing strategy to every virtual patient and classifies exposure |
| `sum_table(results, by)` | Summary table of exposure percentages by strategy and subgroup |

**Design Framework:** This model is built top-down (research question -> breakdown into steps -> making one functions per step). Each function takes plain inputs and reutn a dataframe or vector that is used for the next function's input. Thus, each can be tested alone.

**Planned outputs**

- A table of Low, Target, and High percentages by strategy and subgroup
- A bar chart of exposure category by strategy, grouped by renal function
- A density plot of AUC by strategy with the therapeutic window marked

## Checks

Run `source("PK_tests.R")`. It stops with an error if any check fails and prints "All checks passed!" otherwise. It verifies that:

* the cohort has only adults and no missing values
* the virtual cohort has the requested number of patients, and all clearances and volumes are positive
* simulated 24-hour AUC matches the analytic answer (daily dose / clearance) within 1%
* the trough concentration is below the peak
* `exposure()` labels Low, Target, and High correctly
* `dosing()` returns the expected interval for a renal-impaired patient
* the full results contain 6,000 rows (2,000 patients x 3 strategies) with no missing AUC

`PK_tests.R` prints spot check to evaluate by eye such as `pk_parameters()` for a typical patient, the count of count of patients per renal category, and `dosing()` for made-up patients.

`PK_analysis` includes sanity checks such as the percentage in each summary table sum to about 100% within each strategy and subgroup.

### Validation of the concentration model

R's built-in `Theoph` dataset was initially considered, but it records oral theophylline and this model is intravenous with no absorption phase, so it is not a representative comparison. Instead, `PK_functions.R` includes plots and tables showing that the model behaves as expected:

* concentrations jump after each dose and decline between doses
* repeated doses approach a repeating steady-state pattern
* concentrations at the same point in consecutive dosing intervals converge

## Limitations
* Instantaneous dosing; real vancomycin is infused over 1 to 2 hours.
* Cockcroft-Gault with actual body weight can overestimate clearance in obese patients.
* Volume of distribution is scaled by weight only.
* Renal dosing cutoffs are estimated, not taken from a clinical guideline.
* NHANES survey weights are not used, so results are not nationally representative.
* Results come from a simulation and are not clinical dosing advice.

## Work process
1. **Plan:** I made a project proposal with the research question, the three strategies, a seven-step development plan, and a table of the potential functions to build and their expected outputs.

2. **Build top-down:** I started from the final table and figures and worked backwards to the functions needed. `cohort_prep.R` came first as a step-by-step script, then became the function `user_cohort()`. Each following step was written as its own documented function and tried on a made-up patient before running on the full cohort.

3. **Frequent Checks:** Each function was tested on small examples with known answers before the 2,000-patient run, and the full run tested at the end with `PK_tests.R`.

4. **Review and revise plan:** A couple plans changed:
   * A fixed steady-state window failed for slow-clearing patients, so `sim_patient()` computes steady state per patient.
   * Random variability was rescaled so it has mean 1 and does not shift the typical clearance or volume.
   * `Theoph` validation was replaced by a known-answer test and concentration-curve plots.

5. **Documentation:** All results are saved to `results/` so the report can be regenerated by re-running the scripts in the correct sequence.

## References

- Rybak MJ, Le J, Lodise T, et al. Vancomycin monitoring summary. J Pediatr Infect Dis Soc. 2020;9(3):281-284. doi:10.1093/jpids/piaa057
- Paul A. Health Data R. 2024. https://alicepaul.github.io/health-data-science-using-r/
- National Center for Health Statistics. NHANES portal. https://wwwn.cdc.gov/nchs/nhanes
- National Center for Health Statistics. Biochemistry Profile (BIOPRO_L). NHANES August 2021–August 2023. Published September 2025. https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2021/DataFiles/BIOPRO_L.htm
- National Center for Health Statistics. Body Measures (BMX_L). NHANES August 2021–August 2023. Published September 2024. https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2021/DataFiles/BMX_L.htm
- National Center for Health Statistics. Demographic Weights (DEMO_L). NHANES August 2021–August 2023. Published September 2024. https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2021/DataFiles/DEMO_L.htm
- Fewel N. Vanco PK Review. VancoPK, LLC. Updated November 2023. https://vancopk.com/vanco-kinetics-review/
