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

pk_parameters <- function(crcl, wt) {
  cl_ml_min <- .689 * crcl + 3.66 # clearance in mL/min
  cl <- cl_ml_min * 60 / 1000 # coversion to L/hr
  vd <- .7 * wt # Vd in liters
  tibble(cl = cl, vd = vd)
}