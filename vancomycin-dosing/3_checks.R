source("C:/Users/kikde/Downloads/STAT1560/Drug-Dosing-Final-Project/vancomycin-dosing/2_virtual_cohort.R")

# Cohort
cohort2 <- user_cohort()
stopifnot(all(cohort2$age >= 18), !anyNA(cohort2))

# Virtual cohort
set.seed(1560)
virtual <- virtual_coh(cohort2, n = 2000, cv = 0.3)
stopifnot(nrow(virtual) == 2000, all(virtual$cl > 0), all(virtual$vd > 0))

# Known-answer tests
# these are combined tests from my functions, but included here for clarity

expected_auc <- 2400 / 4.35   # daily dose / clearance
sim <- sim_patient(cl = 4.35, vd = 56, dose = 1200, interval = 12)

stopifnot(abs(sim$auc24 - expected_auc) / expected_auc < 0.01)
stopifnot(sim$trough < sim$peak)

stopifnot(as.character(exposure(c(300, 500, 700))) == c("Low", "Target", "High"))
stopifnot(dosing("renal", wt = 80, crcl = 40)$interval == 48)

# Full results
results <- bind_rows(
  run_strategy(virtual, "fixed"),
  run_strategy(virtual, "weight"),
  run_strategy(virtual, "renal")
)

count(results, renal_cat)
stopifnot(nrow(results) == 6000, !anyNA(results$auc24))

message("All checks passed!")
