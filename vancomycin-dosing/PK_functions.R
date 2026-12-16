library(tidyverse)
library(nhanesA)

# runs everything for Step 1
source("C:/Users/kikde/Downloads/STAT1560/Drug-Dosing-Final-Project/vancomycin-dosing/cohort_prep.R")
# i tried to remove the absolute path, but then I get the error that my file
# can't open. 
# Should run as: source("vancomycin-dosing/cohort_prep.R")


# STEP 2: Derive covariates: BMI category using `case_when` and creatinine
# clearance using `mutate`

# user_cohort() is a function, a named bundle of code you can run with one 
# short command instead of re-typing everything
#' Create a Clean Adult NHANES Cohort
#'
#' Downloads demographic (DEMO_L), body measurement(BMX_L), and laboratory data 
#' (BIOPRO_L) from NHANES,joins them by participant ID, keeps adults with 
#' complete data, and derives BMI category and creatinine clearance.
#'
#' @return A data frame of adult participants with demographic, body
#'   measurement, creatinine, BMI category, creatinine clearance, and renal
#'   category columns.
#'
#' @examples
#' cohort <- user_cohort()
user_cohort <- function() {
  demo <- nhanes("DEMO_L") |> select(SEQN, RIDAGEYR, RIAGENDR)
  bodmx  <- nhanes("BMX_L")   |>  select(SEQN, BMXWT, BMXHT, BMXBMI)
  biochem  <- nhanes("BIOPRO_L") |> select(SEQN, LBXSCR)
  
  demo |>
    inner_join(bodmx, by = "SEQN") |>
    inner_join(biochem, by = "SEQN") |>
    rename(id = SEQN, age = RIDAGEYR, sex = RIAGENDR,
           wt = BMXWT, ht = BMXHT, bmi = BMXBMI, scr = LBXSCR) |>
    filter(age >= 18) |>
    drop_na() |> # very important to ensure that NAs are fully removed
    mutate(
      bmi_cat = case_when(
        bmi < 18.5 ~ "Underweight",
        bmi < 25   ~ "Normal",
        bmi < 30   ~ "Overweight",
        TRUE       ~ "Obese"
      ),
      crcl = ((140 - age) * wt) / (72 * scr),
      crcl = if_else(sex == "Female", crcl * 0.85, crcl),
      renal_cat = case_when(
        crcl >= 90 ~ "Normal",
        crcl >= 60 ~ "Mild",
        crcl >= 30 ~ "Moderate",
        TRUE       ~ "Severe"
      ))
}

cohort2 <- user_cohort()

set.seed(1560)

# STEP 3: Build virtual patient cohort by resampling NHANES roaw and adding
# random variability to Vd and clearance

#' Calculate Vancomycin Clearance and Volume
#'
#' Calculates clearance from creatinine clearance and volume of distribution
#' from body weight.
#'
#' @param crcl Creatinine clearance in mL/min.
#' @param wt Body weight in kg.
#'
#' @return A tibble with clearance (`cl`, L/hr) and volume of distribution
#'   (`vd`, L).
#'
#' @examples
#' pk_parameters(crcl = 100, wt = 80)
pk_parameters <- function(crcl, wt) {
  # clearance uses a published relationship between vancomycin clearance and 
  # creatinine clearance: Standard Linear Regression (Matzke / Classic PK Model)
  # volume uses .7 L/kg: standard population estimate for volume of distribution
  
  cl_ml_min <- .689 * crcl + 3.66 # clearance in mL/min
  cl <- cl_ml_min * 60 / 1000 # conversion to L/hr
  vd <- .7 * wt # Vd in liters
  tibble(cl = cl, vd = vd)
}

#' Create a Virtual Patient Cohort
#'
#' Resamples patients from a cohort and adds random variability to clearance
#' and volume of distribution.
#'
#' @param cohort A data frame containing patient characteristics, including
#'   creatinine clearance (`crcl`) and weight (`wt`).
#' @param n Number of virtual patients to create.
#' @param cv Coefficient of variation for clearance and volume variability.
#'
#' @return A data frame with `n` sampled patients and simulated `cl` and `vd`
#'   columns.
#'
#' @examples
#' virtual_coh(cohort, n = 100, cv = 0.3)
virtual_coh <- function(cohort, n, cv = 0.3) { # cv = .3 is 30% variability
  sdlog <- sqrt(log(1 + cv^2)) # done so variability doesn't shift typical vals
  
  cohort |>
    slice_sample(n = n, replace = TRUE) |>
    mutate(
      pk = map2(crcl, wt, pk_parameters),
      pk_id = row_number()
    ) |>
    unnest(pk) |>
    mutate(
      cl = cl * rlnorm(n(), meanlog = -sdlog^2 / 2, sdlog = sdlog),
      vd = vd * rlnorm(n(), meanlog = -sdlog^2 / 2, sdlog = sdlog)
    ) |>
    select(-pk_id)
}

# STEP 4: Simulate the one-compartment model for each patient under each
# dosing strategy

#' Choose a Vancomycin Dosing Regimen
#'
#' Returns a dose and dosing interval for each patient under the selected
#' strategy.
#'
#' @param strategy Dosing strategy: `"fixed"`, `"weight"`, or `"renal"`.
#' @param wt Patient body weight in kg. Can be a vector.
#' @param crcl Patient creatinine clearance in mL/min. Can be a vector.
#'
#' @return A tibble with `dose` (mg) and `interval` (hours) for each patient.
#'
#' @examples
#' dosing("renal", wt = c(80, 60), crcl = c(100, 40))
dosing <- function(strategy, wt, crcl) {
  if(strategy == "fixed") {
    dose <- rep(1000, length(wt))
    interval <- rep(12, length(wt)) # 1000 mg every 12 hrs
  } else if(strategy == "weight") {
    dose <- 15 * wt
    interval <- rep(12, length(wt)) # 15 mg/kg every 12 hrs
  } else if(strategy == "renal") {
    dose <-  15 * wt
    interval <- case_when( # 15 mg/kg with an interval set by crcl
      crcl >= 90 ~ 12,
      crcl >= 50 ~ 24,
      T ~ 48) # renal cutoffs and intervals will change!! (estimated values)
  } else {stop("the strategy MUSt be 'fixed', 'weight', or 'renal'")}
  tibble(dose = dose, interval = interval)
}

# STEP 5: Compute the Outputs

# making the drug concentration function, which gives the conc in the patient's
# blood at a given time after dosing begins
#' Calculate Drug Concentration Over Time
#'
#' Calculates concentration after repeated doses in a one-compartment model
#' with first-order elimination.
#'
#' @param cl Drug clearance in L/hr.
#' @param vd Volume of distribution in L.
#' @param dose Dose amount in mg.
#' @param interval Time between doses in hours.
#' @param time Times after dosing begins, in hours.
#'
#' @return A numeric vector of concentrations in mg/L, one for each time value.
#'
#' @examples
#' conc(cl = 4.35, vd = 56, dose = 1200, interval = 12,
#'      time = c(0, 6, 12))
conc <- function(cl, vd, dose, interval, time) {
  Ke <- cl/vd # elimination rate constant per hr
  
  sapply(time, function(t) { # basically after enough doses, the concentrations 
    # level off at steady state
    dose_times <- seq(0, t, by = interval) # every dose given up til time "t"
    sum((dose/vd) * exp(-Ke * (t - dose_times)))}) # each dose adds dose/vd mg/L
  # to the blood, and the amount decays exponentially  at Ke
}

#' Calculate Area Under the Concentration-Time Curve
#'
#' Uses the trapezoidal rule to estimate exposure over the time interval.
#'
#' @param conc Numeric vector of concentrations, in mg/L.
#' @param time Numeric vector of corresponding times, in hours.
#'
#' @return A numeric AUC value in mg·h/L.
#'
#' @examples
#' auc(conc = c(10, 8, 6), time = c(0, 1, 2))
auc <- function(conc, time) {
  sum(diff(time) * (head(conc, -1) + tail(conc, -1)) / 2)
} 
# diff(time) let's us know the width of each step in time
# head() and tail() line up each concentration with the next


# exposure function labels each auc based on the established 400-600mg*h/L window
#' Classify AUC Exposure
#'
#' Labels each AUC value as Low, Target, or High.
#'
#' @param auc Numeric AUC value in mg·h/L.
#' @param low Lower boundary of the target range. Set to 400.
#' @param high Upper boundary of the target range. Set to 600.
#'
#' @return A factor with levels: Low, Target, High.
#'
#' @examples
#' exposure(c(300, 500, 700))
exposure <- function(auc, low = 400, high = 600) {
  case_when(
    auc < low ~ "Low",
    auc <= high ~ "Target",
    T ~ "High") |> 
    factor(levels = c("Low", "Target", "High"))
}

# function finds steady state for each patient instead of using a fixed window, 
# which fixes the problem with slow-clearing patients
#' Simulate One Patient's Steady-State Exposure
#'
#' Simulates concentrations over one dosing interval after about seven
#' half-lives and calculates AUC, peak, and trough.
#'
#' @param cl Drug clearance in L/hr.
#' @param vd Volume of distribution in L.
#' @param dose Dose amount in mg.
#' @param interval Time between doses in hours.
#'
#' @return A tibble with `auc24` (mg·h/L), `peak` (mg/L), and
#'   `trough` (mg/L).
#'
#' @examples
#' sim_patient(cl = 4.35, vd = 56, dose = 1200, interval = 12)
sim_patient <- function(cl, vd, dose, interval) {
  t_half <- log(2) * vd / cl # half-life in hours
  start  <- ceiling(7 * t_half / interval) * interval 
  # about 7 half-lives, on a dose time  
  time   <- seq(start, start + interval, by = 0.1) 
  # one full dosing interval
  c <- conc(cl, vd, dose, interval, time)
  
  tibble(
    auc24  = auc(c, time) * 24 / interval,  # scaled to a 24-hour exposure
    peak   = max(c),
    trough = min(c))
}

#' Simulate Patients Under a Dosing Strategy
#'
#' Applies a dosing strategy to each patient, simulates exposure, and
#' classifies each patient's AUC.
#'
#' @param virtual Data frame of virtual patients with `wt`, `crcl`, `cl`,
#'   and `vd` columns.
#' @param strategy Dosing strategy: `"fixed"`, `"weight"`, or `"renal"`.
#'
#' @return A data frame containing the patient data, dose, interval,
#'   `auc24`, peak, trough, strategy, and exposure columns.
#'
#' @examples
#' run_strategy(virtual_patients, "fixed")
run_strategy <- function(virtual, strategy) {
  regimen <- dosing(strategy, virtual$wt, virtual$crcl)
  
  virtual |> 
    bind_cols(regimen) |> 
    mutate(sim = pmap(list(cl, vd, dose, interval), sim_patient)) |> 
    unnest(sim) |> 
    mutate(strategy = strategy,
           exposure = exposure(auc24))
}

set.seed(1560) # for reproducibility
virtual <- virtual_coh(cohort2, n = 2000, cv = 0.3)

test <- run_strategy(head(virtual, 20), "fixed")
test |>  select(age, wt, crcl, dose, interval, auc24, exposure)

fixed <- run_strategy(virtual, "fixed")
weight <- run_strategy(virtual, "weight")
renal  <- run_strategy(virtual, "renal")

results <- bind_rows(fixed, weight, renal)
count(results, strategy, exposure) # identify the number of patients in 
# each exposure group

# STEP 6: Summarize to determine percent below, within, and above target by 
# subgroup and strategy

#' Summarize Exposure by Strategy and Subgroup
#'
#' Counts Low, Target, and High exposure outcomes and calculates percentages
#' within each strategy and subgroup.
#'
#' @param results Data frame of simulated results with `strategy` and
#'   `exposure` columns.
#' @param by Character vector naming subgroup columns to summarize by.
#'
#' @return A data frame with counts (`n`) and percentages (`pct`) for each
#'   strategy, subgroup, and exposure category.
#'
#' @examples
#' sum_table(results, by = "renal_cat")
sum_table <- function(results, by) {
  results |> 
    count(strategy, across(all_of(by)), exposure) |> 
    group_by(strategy, across(all_of(by))) |> 
    mutate(pct = round(100 * n / sum(n), 1)) |> 
    ungroup()
}

sum_table(results, by = "renal_cat")
