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