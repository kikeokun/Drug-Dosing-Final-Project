source("C:/Users/kikde/Downloads/STAT1560/Drug-Dosing-Final-Project/vancomycin-dosing/PK_functions.R")
# i tried to remove the absolute path, but then I get the error that my file
# can't open. 
# Should run as: source("vancomycin-dosing/PK_functions.R")

# Cohort
cohort2 <- user_cohort()
stopifnot(all(cohort2$age >= 18), !anyNA(cohort2))

# Virtual cohort
set.seed(1560)
virtual <- virtual_coh(cohort2, n = 2000, cv = 0.3)
stopifnot(nrow(virtual) == 2000, all(virtual$cl > 0), all(virtual$vd > 0))

# 1) Known-answer tests for a simulated patient
expected_auc <- 2400 / 4.35   # daily dose / clearance
sim <- sim_patient(cl = 4.35, vd = 56, dose = 1200, interval = 12)

stopifnot(abs(sim$auc24 - expected_auc) / expected_auc < 0.01)
stopifnot(sim$trough < sim$peak)

stopifnot(as.character(exposure(c(300, 500, 700))) == c("Low", "Target", "High"))
stopifnot(dosing("renal", wt = 80, crcl = 40)$interval == 48)

# Tests from functions to verify functionality
# 2a) testing on an average patient (brief check)
pk_parameters(crcl = 100, wt = 80)

# 2b) test the virtual cohort
set.seed(1560)
virtual <- virtual_coh(cohort2, n = 2000, cv = .3)
summary(virtual$cl) # statistical overview of clearance with vrtl cohort

# 2c) testing with made-up patients to verify functionality
dosing("renal", wt = 80, crcl = 100)
dosing("weight", wt = 45, crcl = 40) # math verification based on equations

# 2d) test with the same patient from above, including the outputs of dosing
conc(cl = 4.35, vd = 56, dose = 1200, interval = 12, time = c(0, 6, 12))
# total drug exposure over time: AUC or area under the curve basically tells
# you the total systemic exposure to a drug over a specific period of time

# 2e) test on same patient with target AUC over 24hr at steady state
t <- seq(120, 144, by = 0.1) # assumes SS; would fail in poor kidney fn patients
c_test <- conc(cl = 4.35, vd = 56, dose = 1200, interval = 12, time = t)
auc(c_test, t)

# 2f) exposure function
exposure(c(300, 500, 700))

# 3) tests that concentration starts at dose / volume and falls before the next dose
conc_check <- conc(
  cl = 4.35,
  vd = 56,
  dose = 1200,
  interval = 12,
  time = c(0, 6, 11.9)
)

stopifnot(
  abs(conc_check[1] - 1200 / 56) < 0.001,
  conc_check[1] > conc_check[2], # concentration should be declining
  conc_check[2] > conc_check[3]
)


# 4) check that the functions work across all 2000 patients and 3 strategies
results <- bind_rows(
  run_strategy(virtual, "fixed"),
  run_strategy(virtual, "weight"),
  run_strategy(virtual, "renal")
)

count(results, renal_cat) # visual check of the category distributions
stopifnot(nrow(results) == 6000, !anyNA(results$auc24))

message("All checks passed!")
