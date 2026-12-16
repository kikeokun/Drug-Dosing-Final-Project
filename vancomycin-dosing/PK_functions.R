library(tidyverse)
library(nhanesA)

# runs everything for Step 1
source("C:/Users/kikde/Downloads/STAT1560/Drug-Dosing-Final-Project/vancomycin-dosing/cohort_analysis.R")

# STEP 2: Derive covariates: BMI category using `case_when` and creatinine
# clearance using `mutate`

# user_cohort() is a function, a named bundle of code you can run with one 
# short command instead of re-typing everything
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
  cl_ml_min <- .689 * crcl + 3.66 # clearance in mL/min
  cl <- cl_ml_min * 60 / 1000 # coversion to L/hr
  vd <- .7 * wt # Vd in liters
  tibble(cl = cl, vd = vd)
}

# clearance uses a published relationship between vancomycin clearance and 
# creatinine clearance: Standard Linear Regression (Matzke / Classic PK Model)
# volume uses .7 L/kg: standard population estimate for volume of distribution

# testing on an average patient (brief check)
pk_parameters(crcl = 100, wt = 80)

# making sure two patients with identical clearance aren't mistaken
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

# test the virtual cohort
set.seed(1560)
virtual <- virtual_coh(cohort2, n = 2000, cv = .3)
summary(virtual$cl) # statistical overview of clearance with vrtl cohort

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

# testing with made-up patients to verify functionality
dosing("renal", wt = 80, crcl = 100)
dosing("weight", wt = 45, crcl = 40) # math verification based on equations


# STEP 5: Compute the Outputs
# make the drug concentration function, which given tha conc in the patient's
# blood at a given time after dosing begins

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
  
  virtual |> 
    bind_cols(regimen) |> 
    mutate(sim = pmap(list(cl, vd, dose, interval), sim_patient)) |> 
    unnest(sim) |> 
    mutate(strategy = strategy,
           exposure = exposure(auc24))
}

set.seed(1560)
virtual <- virtual_coh(cohort2, n = 2000, cv = 0.3)

test <- run_strategy(head(virtual, 20), "fixed")
test |>  select(age, wt, crcl, dose, interval, auc24, exposure)

fixed <- run_strategy(virtual, "fixed")
weight <- run_strategy(virtual, "weight")
renal  <- run_strategy(virtual, "renal")

results <- bind_rows(fixed, weight, renal)

dim(results)
count(results, strategy, exposure) # identify the number of patients in each exposure group

sum_table <- function(results, by) {
  results |> 
    count(strategy, across(all_of(by)), exposure) |> 
    group_by(strategy, across(all_of(by))) |> 
    mutate(pct = round(100 * n / sum(n), 1)) |> 
    ungroup()
}

sum_table(results, by = "renal_cat")

# renal breakdown
results <- results |>
  mutate(
    age_cat = cut(
      age,
      breaks = c(18, 30, 50, 70, Inf),
      right = FALSE, # includes 18 in the first age band
      labels = c("18-29", "30-49", "50-69", "70+")),
   
     renal_cat = factor(
      renal_cat,
      levels = c("Normal", "Mild", "Moderate", "Severe")
    ))


age_table   <- sum_table(results, by = "age_cat")
sex_table   <- sum_table(results, by = "sex")
bmi_table   <- sum_table(results, by = "bmi_cat")
renal_table <- sum_table(results, by = "renal_cat")

overall_table <- results |>
  count(strategy, exposure) |>
  group_by(strategy) |>
  mutate(pct = round(100 * n / sum(n), 1)) |> # where pct is the percentage of 
# patients within that strategy and subgroup

  ungroup()

overall_table

# check that each table’s percentages sum to about 100%
renal_table |>
  group_by(strategy, renal_cat) |>
  summarize(total_pct = sum(pct))

# STEP 7: Sensitivity Analysis

# One sensitivity check: see whether changing clearance and volume variability 
# (cv) changes the results
cv_values <- c(0.1, 0.3, 0.5)
cv_results <- tibble() # to present them in a table to help us visualize

for (cv_value in cv_values) {
  set.seed(1560)
  
  virtual_cv <- virtual_coh(cohort2, n = 2000, cv = cv_value)
  
  run_one <- bind_rows(
    run_strategy(virtual_cv, "fixed"),
    run_strategy(virtual_cv, "weight"),
    run_strategy(virtual_cv, "renal"))
  
  run_one$cv <- cv_value
  cv_results <- bind_rows(cv_results, run_one)
}

# then summarize the results
cv_summary <- cv_results |>
  group_by(cv, strategy) |>
  summarize(
    pct_target = round(100 * mean(exposure == "Target"), 1),
    pct_high = round(100 * mean(exposure == "High"), 1))

# increased variability makes it harder to hit the target range; as cv increases
# the percentage within the target range decrease
# pct_high means above the upper target cutoff
# pct_target is the amount of patients within the target range w/ variability

cv_summary

# testing the target narrow window between 450-550 mg*h/L
window_results <- results |>
  mutate(
    exposure_narrow = case_when(
      auc24 < 450 ~ "Low",
      auc24 <= 550 ~ "Target",
      TRUE ~ "High"
    ))

window_summary <- window_results |>
  group_by(strategy) |>
  summarize(
    pct_target = round(100 * mean(exposure_narrow == "Target"), 1),
    pct_high = round(100 * mean(exposure_narrow == "High"), 1))

window_summary

# compares the target to the window sensivity
window_comparison <- results |>
  group_by(strategy) |>
  summarize(
    target_400_600 = round(100 * mean(auc24 >= 400 & auc24 <= 600), 1),
    high_400_600   = round(100 * mean(auc24 > 600), 1),
    target_450_550 = round(100 * mean(auc24 >= 450 & auc24 <= 550), 1),
    high_450_550   = round(100 * mean(auc24 > 550), 1))

window_comparison


# VALIDATION MODEL: Not using Theophylline given that there is no oral 
# absorption included in my simulation
# PK Function functionality: concentrations rise after doses, decline between 
# doses, and approach a repeating steady-state pattern
# expected concentration curve after one dose
cl_test <- 4.35
vd_test <- 56
dose_test <- 1200
interval_test <- 12

time_test <- seq(0, 12, by = 0.1)
# spikes at hour 12 where the next dose is administered

conc_test <- conc(
  cl = cl_test,
  vd = vd_test,
  dose = dose_test,
  interval = interval_test,
  time = time_test)

curve_data <- tibble(
  time = time_test,
  concentration = conc_test)

ggplot(curve_data, aes(x = time, y = concentration)) +
  geom_line() +
  labs(
    title = "Concentration after One Dose",
    x = "Time (hours)",
    y = "Concentration (mg/L)"
  ) + theme_minimal()

# the curve rises and falls with repeated doses
time_repeat <- seq(0, 72, by = 0.1)

conc_repeat <- conc(
  cl = cl_test,
  vd = vd_test,
  dose = dose_test,
  interval = interval_test,
  time = time_repeat)

repeat_data <- tibble(
  time = time_repeat,
  concentration = conc_repeat)

ggplot(repeat_data, aes(x = time, y = concentration)) +
  geom_line() +
  labs(
    title = "Concentration after Repeated Doses",
    x = "Time (hours)",
    y = "Concentration (mg/L)"
  ) + theme_minimal()

# check that the concentrations at the same point after each dose get 
# closer together as the model approaches steady state
steady_times <- c(48, 60, 72)

steady_check <- tibble(
  time = steady_times,
  concentration = conc(
    cl = cl_test,
    vd = vd_test,
    dose = dose_test,
    interval = interval_test,
    time = steady_times
  ))

steady_check

# Check to compare the concentration over the same 12 hour period at 
# different points on the curve
steady_times <- c(60, 60.5, 66, 71.9)
later_times  <- steady_times + 12

initial_check <- tibble(
  time = steady_times,
  concentration = conc(cl_test, vd_test, dose_test, 
                       interval_test, steady_times))

after_check <- tibble(
  time = later_times,
  concentration = conc(cl_test, vd_test, dose_test, 
                       interval_test, later_times))

initial_check
after_check

message("PK Function Works and Model outputs Steady-State Dosing Graphs!")

# save the files needed to make the summary table and plots
write.csv(overall_table, "C:/Users/kikde/Downloads/STAT1560/Drug-Dosing-Final-Project/vancomycin-dosing/results/overall_table.csv", row.names = FALSE)
write.csv(age_table,     "C:/Users/kikde/Downloads/STAT1560/Drug-Dosing-Final-Project/vancomycin-dosing/results/age_table.csv",     row.names = FALSE)
write.csv(sex_table,     "C:/Users/kikde/Downloads/STAT1560/Drug-Dosing-Final-Project/vancomycin-dosing/results/sex_table.csv",     row.names = FALSE)
write.csv(bmi_table,     "C:/Users/kikde/Downloads/STAT1560/Drug-Dosing-Final-Project/vancomycin-dosing/results/bmi_table.csv",     row.names = FALSE)
write.csv(renal_table,   "C:/Users/kikde/Downloads/STAT1560/Drug-Dosing-Final-Project/vancomycin-dosing/results/renal_table.csv",   row.names = FALSE)

# the chart shows the exposure percentages by strategy within renal categories
renal_plot <- ggplot(results, aes(x = strategy, fill = exposure)) +
  geom_bar(position = "fill") +
  facet_wrap(~renal_cat) +
  labs(
    x = "Dosing strategy",
    y = "Proportion of patients",
    fill = "AUC category"
  ) +
  theme_minimal()

renal_plot

ggsave("C:/Users/kikde/Downloads/STAT1560/Drug-Dosing-Final-Project/vancomycin-dosing/results/exposure_by_renal_cat.png", plot = renal_plot,
       width = 10, height = 6)

# plots AUC distributions by strategy
auc_plot <- ggplot(results, aes(x = auc24, fill = strategy)) +
  geom_density(alpha = 0.5) +
  coord_cartesian(xlim = c(0, 3000)) + # allow x scaling wihtout dropping data
  geom_vline(xintercept = c(400, 600), linetype = "dashed") +
  labs(
    title = "AUC by Strategy",
    x = "AUC (mg·h/L)",
    y = "Density")

auc_plot

ggsave("C:/Users/kikde/Downloads/STAT1560/Drug-Dosing-Final-Project/vancomycin-dosing/results/auc_density.png", plot = auc_plot,
       width = 10, height = 6)