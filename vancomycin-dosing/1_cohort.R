library(tidyverse)
library(nhanesA)

# NHANES: A continuous program from the CDC's National Center for Health 
# Statistics that collects health, dietary, physical exam, and lab data 
# from U.S. adults and children 

# these are the parameters for the dosing conditions
# SEQN: participant ID
# RIDAGEYR: age (years)
# RIAGENDR: sex (male/female)
# BMXWT: weight (kg)
# BMXHT: height (cm)
# BMXBMI: BMI
# LBXSCR: Serum Creatinine (mg/dL)

# STEP 1: Clean and create complete adult data
# pull survey data from august 2021-2023
demo <- nhanes("DEMO_L") # makes table of the demographic information
c("SEQN", "RIDAGEYR", "RIAGENDR") %in% names(demo) # checks for age and sex

bodmx <- nhanes("BMX_L") # makes table of the body measurements
c("SEQN", "BMXWT", "BMXHT", "BMXBMI") %in% names(bodmx) # checks for weight,
# height, and BMI needed for the weight-based scaling

biochem <- nhanes("BIOPRO_L") # makes table of the biochemical profiles
c("SEQN", "LBXSCR") %in% names(biochem) # checks for the creatinine data

# now, we want to make the cohort, based on only the parameters needed

demo_1 <- demo |> select(SEQN, RIDAGEYR, RIAGENDR)
bodmx_1 <- bodmx |> select(SEQN, BMXWT, BMXHT, BMXBMI) 
biochem_1 <- biochem |> select(SEQN, LBXSCR) 

# make the joint cohort; keeps only the participants that show up in all tables
cohort_raw_data <- demo_1 |> inner_join(bodmx_1, by = "SEQN") |> 
  inner_join(biochem_1, by = "SEQN")

# changing column names for simplicity
cohort_raw_data <- cohort_raw_data |> rename(id = SEQN,        # ID
                                             age = RIDAGEYR,   # Age
                                             sex = RIAGENDR,   # Sex
                                             wt = BMXWT,       # Weight
                                             ht = BMXHT,       # Height
                                             bmi = BMXBMI,     # BMI
                                             scr = LBXSCR)     # Creatinine

# since table still includes children, next step is to filter them out
cohort <- cohort_raw_data |> filter(age >= 18) |> drop_na()
summary(cohort)

# STEP 2: Derive covariates: BMI category and Creatinine clearance
# sorting by BMI category
cohort <- cohort |>
  mutate(bmi_cat = case_when(
    bmi < 18.5 ~ "Underweight",
    bmi < 25   ~ "Normal",
    bmi < 30   ~ "Overweight",
    TRUE       ~ "Obese"
  ))

# estimate creatinine clearance, using the Cockcroft-Gault equation:
# CrCl (mL/min) = ((140 - Age (years)) × Weight(kg)) / (72 × SCr (mg/dL)) (x 0.85 if female)

cohort <- cohort |>
  mutate(crcl = ((140 - age) * wt) / (72 * scr), # male
         crcl = if_else(sex == "Female", crcl * 0.85, crcl)) # female

summary(cohort$crcl)


cohort <- cohort |>
  mutate(renal_cat = case_when(
    crcl >= 90 ~ "Normal",
    crcl >= 60 ~ "Mild",
    crcl >= 30 ~ "Moderate",
    TRUE       ~ "Severe"
  ))

count(cohort, renal_cat)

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
    drop_na() |>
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
      )
    )
}

cohort2 <- user_cohort()
