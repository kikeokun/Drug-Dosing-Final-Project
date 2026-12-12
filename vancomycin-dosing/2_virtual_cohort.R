library(tidyverse)
library(nhanesA)

# runs everything for Step 1
source("C:/Users/kikde/Downloads/STAT1560/Drug-Dosing-Final-Project/vancomycin-dosing/1_cohort.R")

cohort2 <- user_cohort()

set.seed(1560)

# making the virtual cohort

vrtl <- cohort2 |> slice_sample(n = 1500, replace = T)

# function takes a patient's creatinine clearance and weight and return 
# their vancomycin clearance (CL) and volume of distribution (Vd)
# go back and add the roxygen comments

# STEP 3: Build virtual patient cohort by resampling NHANES roaw and adding
# random variability to Vd and clearance
pk_parameters <- function(crcl, wt) {
  cl_ml_min <- .689 * crcl + 3.66 # clearance in mL/min
  cl <- cl_ml_min * 60 / 1000 # coversion to L/hr
  vd <- .7 * wt # Vd in liters
  tibble(cl = cl, vd = vd)
}

# clearance uses a published relationship between vancomycin clearance and 
# creatinine clearance: Standard Linear Regression (Matzke / Classic PK Model)
# volume uses .7 L/kg: standard population estimate for volume of distribution

# testing on an average patient
pk_parameters(crcl = 100, wt = 80)

# making sure two patients with identical clearance aren't mistaken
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

# test the virtual cohort
set.seed(1560)
virtual <- virtual_coh(cohort2, n = 2000, cv = .3)
summary(virtual$cl)

# STEP 4: Simulate the one-compartment model for each patient under each
# dosing strategy

# make a dosing() function that take the strategy name and reurns the dose and
# interval for each patient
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

# testing with made-up patients to verify functionality
dosing("renal", wt = 80, crcl = 100)
dosing("weight", wt = 45, crcl = 40) # math verification based on equations


# STEP 5: Compute the Outputs
# make the drug concentration function, which given tha conc in the patient's
# blookd at a given time after dosing begins

conc <- function(cl, vd, dose, interval, time) {
  Ke <- cl/vd # elimination rate constant per hr
  
  sapply(time, function(t) { # basically after enough doses, the concentrations 
    # level off at steady state
    dose_times <- seq(0, t, by = interval) # every dose given up til time "t"
    sum((dose/vd) * exp(-Ke * (t - dose_times)))}) # each dose adds dose/vd mg/L
  # to the blood, and the amount decays exponentially  at Ke
}

# test with the same patient from above, including the outputs of dosing
conc(cl = 4.35, vd = 56, dose = 1200, interval = 12, time = c(0, 6, 12))

# total drug exposure over time: AUC or area under the curve basically tells
# you the total systemic exposure to a drug over a specific period of time

auc <- function(conc, time) {
  sum(diff(time) * (head(conc, -1) + tail(conc, -1)) / 2)
} 
# diff(time) let's us know the widht of each step in time
# head() and tail() line up each concentration with the next

# test on same patient with target AUC over 24hr at steady state
t <- seq(120, 144, by = 0.1) # assumes SS; would fail in poor kidney fn patients
c_test <- conc(cl = 4.35, vd = 56, dose = 1200, interval = 12, time = t)
auc(c_test, t)

# exposure function labels each auc based on the established 400-600mg*h/L window
exposure <- function(auc, low = 400, high = 600) {
  case_when(
    auc < low ~ "Low",
    auc <= high ~ "Target",
    T ~ "High") |> factor(levels = c("Low", "Target", "High"))
}

# function finds steady state for each patient instead of using a fixed window, 
# which fixes the problem with slow-clearing patients.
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
    trough = min(c)
  )
}

sim_patient(cl = 4.35, vd = 56, dose = 1200, interval = 12)

run_strategy <- function(virtual, strategy) {
  regimen <- dosing(strategy, virtual$wt, virtual$crcl)
  
  virtual %>%
    bind_cols(regimen) %>%
    mutate(sim = pmap(list(cl, vd, dose, interval), sim_patient)) %>%
    unnest(sim) %>%
    mutate(strategy = strategy,
           exposure = exposure(auc24))
}

set.seed(1560)
virtual <- virtual_coh(cohort2, n = 2000, cv = 0.3)

test <- run_strategy(head(virtual, 20), "fixed")
test %>% select(age, wt, crcl, dose, interval, auc24, exposure)

fixed <- run_strategy(virtual, "fixed")
weight <- run_strategy(virtual, "weight")
renal  <- run_strategy(virtual, "renal")

results <- bind_rows(fixed, weight, renal)

dim(results)
count(results, strategy, exposure) # identify the number of patients in each exposure group

sum_table <- function(results, by) {
  results %>%
    count(strategy, across(all_of(by)), exposure) %>%
    group_by(strategy, across(all_of(by))) %>%
    mutate(pct = round(100 * n / sum(n), 1)) %>%
    ungroup()
}

sum_table(results, by = "renal_cat")

# REMAINING TASKS:
# Still have to finish steps 6&7; before I can make the tables, chart, and plot
# Also need to do Validation with Theoph, checking that my concentration  
# function makes a true curve.