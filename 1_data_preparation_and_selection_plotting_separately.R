# ---------------------------
# Script Name: 1_data_preparation_and_selection_plotting_separately.R
# Purpose: Prepare data. 
#          Clean data & select age-correlated biomarkers.
#          Cleaning based only on those select age-correlated biomarkers to aviod loss of data.
#
# Author: Jakob Lindh
# Date Created: 2024-10-09
# Email: jakob.lindh@ki.se
# ---------------------------

# Load required packages
library(tidyverse)
library(readxl)
library(haven)
library(e1071)    # For skewness and kurtosis
library(ggplot2)  # For plotting histograms and scatter plots
library(lubridate) # For date calculations

# ---------------------------
# Functions
# ---------------------------

# Convert specified columns to numeric, handling comma-to-dot conversion
convert_columns_to_numeric <- function(df, columns) {
  df[columns] <- lapply(df[columns], function(x) {
    as.numeric(gsub(",", ".", as.character(x)))
  })
  return(df)
}

# Remove outliers from a column (values beyond 5 SDs from mean)
remove_outliers <- function(column) {
  mean_val <- mean(as.numeric(column), na.rm = TRUE)
  sd_val <- sd(as.numeric(column), na.rm = TRUE)
  lower_bound <- mean_val - 5 * sd_val
  upper_bound <- mean_val + 5 * sd_val
  
  # Remove outliers
  ifelse(column >= lower_bound & column <= upper_bound, column, NA)
}

# Calculate completeness summary and print it
calculate_completeness <- function(df, biomarkers) {
  completeness <- sapply(df[biomarkers], function(x) sum(!is.na(x)))
  total_observations <- nrow(df)
  percentage <- completeness / total_observations * 100
  completeness_df <- data.frame(Biomarker = biomarkers, Completeness = completeness, Percentage = percentage)
  print(completeness_df)
  return(completeness_df)
}

# Calculate Pearson and Spearman correlations
calculate_correlations <- function(data, biomarkers, age_col = "age") {
  results <- data.frame(Biomarker = character(),
                        Pearson_r = numeric(),
                        Spearman_r = numeric(),
                        Selected = logical(),
                        stringsAsFactors = FALSE)
  
  for (bm in biomarkers) {
    temp_data <- data %>% select(all_of(c(age_col, bm))) %>% drop_na()
    pearson_r <- cor(temp_data[[bm]], temp_data[[age_col]], method = "pearson")
    spearman_r <- cor(temp_data[[bm]], temp_data[[age_col]], method = "spearman")
    selected <- abs(pearson_r) > 0.1 | abs(spearman_r) > 0.1
    results <- rbind(results, data.frame(Biomarker = bm,
                                         Pearson_r = pearson_r,
                                         Spearman_r = spearman_r,
                                         Selected = selected))
  }
  return(results)
}

# Calculate skewness and kurtosis
calculate_skewness_kurtosis <- function(df, biomarkers) {
  results <- data.frame(Biomarker = biomarkers,
                        Skewness = sapply(df[biomarkers], skewness, na.rm = TRUE),
                        Kurtosis = sapply(df[biomarkers], kurtosis, na.rm = TRUE))
  return(results)
}

# Generate histograms for biomarkers
plot_histograms <- function(data, biomarkers, output_dir) {
  for (bm in biomarkers) {
    p <- ggplot(data, aes_string(x = bm)) +
      geom_histogram(bins = 30, fill = "blue", color = "black") +
      theme_minimal() +
      labs(title = paste("Histogram of", bm),
           x = bm,
           y = "Frequency")
    ggsave(filename = paste0(output_dir, "/", bm, "_histogram.png"), plot = p)
  }
}

# Generate scatter plots of biomarkers vs age
plot_scatterplots <- function(data, biomarkers, output_dir) {
  for (bm in biomarkers) {
    p <- ggplot(data, aes_string(x = "age", y = bm)) +
      geom_point(alpha = 0.5) +
      theme_minimal() +
      labs(title = paste("Scatter Plot of", bm, "vs Age"),
           x = "Age",
           y = bm)
    ggsave(filename = paste0(output_dir, "/", bm, "_scatterplot.png"), plot = p)
  }
}

# ---------------------------
# Environment Setup
# ---------------------------
main_folder <- "C:/Users/jakolin/OneDrive - Karolinska Institutet/Manuscript_TwinGene"

# Define the output directory
output_dir <- file.path(main_folder, "Output")

# Create the output directory if it doesn't exist
if (!dir.exists(output_dir)) {
  dir.create(output_dir, recursive = TRUE)
}

# Create subdirectories for histograms and scatter plots
histograms_dir <- file.path(output_dir, "Histograms")
scatterplots_dir <- file.path(output_dir, "Scatter Plots")

# Create the subdirectories if they don't exist
if (!dir.exists(histograms_dir)) {
  dir.create(histograms_dir, recursive = TRUE)
}
if (!dir.exists(scatterplots_dir)) {
  dir.create(scatterplots_dir, recursive = TRUE)
}

# ---------------------------
# Load and Prepare Datasets
# ---------------------------

# Main datasets
pre_df <- read_excel(file.path(main_folder, "Data", "df_unfiltered_raw_id_240208.xlsx"))
cys_crea <- read_sas(file.path(main_folder, "Data", "tg_cystatin_creatinine_id_240208.sas7bdat"))
mort <- read_sas(file.path(main_folder, "Data", "mortality.sas7bdat"))

# Additional datasets to be merged later
prs <- read.table(file.path(main_folder, "Data", "prs_240529.txt"), header = TRUE, sep = "\t", stringsAsFactors = FALSE)
fi <- read_sas(file.path(main_folder, "Data", "salt_fi_240523.sas7bdat"))
telo <- read_sas(file.path(main_folder, "Data", "twingene_telomere_qced_240523.sas7bdat"))

# Transform frailty index
fi <- fi %>%
  mutate(fi_10percent_log = log(fi_10percent)) %>%
  filter(fi_10percent_log != -Inf)

# Merge datasets
merged_df <- pre_df %>%
  left_join(cys_crea %>% select(twin_id, P_Krea, P_CysC, age_at_bloodsample), by = "twin_id") %>%
  left_join(mort %>% select(twin_id, deathdate), by = "twin_id")

# Define study end date
end_of_study_date <- as.Date("2024-02-26") # Confirmed

# Calculate age and mortality status("1 = dead, 0 = alive")
merged_df <- merged_df %>%
  mutate(
    birthdate = as.Date(birthdate),
    deathdate = if_else(!is.na(deathdate),
                        as.Date(paste0(substr(deathdate, 1, 4), "-", substr(deathdate, 5, 6), "-01")),
                        NA_Date_),
    status = as.numeric(if_else(!is.na(deathdate), 1, 0)),
    age_end_of_followup = if_else(!is.na(deathdate),
                                  as.numeric(difftime(deathdate, birthdate, units = "days")) / 365.25,
                                  as.numeric(difftime(end_of_study_date, birthdate, units = "days")) / 365.25)
  )

# ---------------------------
# Data Cleaning Before Transformation
# ---------------------------

# Define raw biomarkers
raw_biomarkers <- c("S_Glukos", "S_HDL_Kolesterol", "fS_LDL_Kolesterol",
                    "S_Kolesterol", "fS_Triglycerider", "B_HbA1c",
                    "bmi", "P_Krea", "P_CysC", "crp")

# Convert specified raw_biomarkers to numeric
merged_df <- convert_columns_to_numeric(merged_df, raw_biomarkers)

# Remove entries > 100 in crp (assuming crp is in mg/L)
merged_df$crp <- ifelse(merged_df$crp <= 100, merged_df$crp, NA)

# Data exclusion step: Completeness before removing outliers
print("Completeness Before Removing Outliers:")
initial_completeness <- calculate_completeness(merged_df, raw_biomarkers)

# Apply remove_outliers function to each raw biomarker column
for (col in raw_biomarkers) {
  merged_df[[col]] <- remove_outliers(merged_df[[col]])
}

# Data exclusion step: Completeness after removing outliers
print("Completeness After Removing Outliers:")
post_outlier_completeness <- calculate_completeness(merged_df, raw_biomarkers)

# Note: We are not excluding rows with missing values at this point to avoid unnecessary data loss.

# ---------------------------
# Data Transformation
# ---------------------------
# Transform data to match NHANES labels, units and distribution
df_transformed <- merged_df %>%
  mutate(
    glucose_mmol = log(as.numeric(S_Glukos)),                               # Unit mmol/L
    hdl = as.numeric(S_HDL_Kolesterol) * 38.665,                       # Convert mmol/L to mg/dL
    ldl = as.numeric(fS_LDL_Kolesterol) * 38.665,                      # Convert mmol/L to mg/dL
    totchol = as.numeric(S_Kolesterol) * 38.665,                       # Convert mmol/L to mg/dL
    trig = log(as.numeric(fS_Triglycerider) * 88.5),                   # Convert mmol/L to mg/dL and log transform
    lnhba1c = log(as.numeric(B_HbA1c)),                                 # Unit % and log transform
    lncreat_umol = log(as.numeric(P_Krea)),                            # Unit µmol/L and log transform
    cyst = as.numeric(P_CysC),                                         # Unit mg/L
    lncrp = log(as.numeric(crp) * 10),                                 # Convert mg/L to mg/dL and log transform
    sex = as.numeric(sex),                                             # Ensure sex is a numeric
    age = as.numeric(age_at_bloodsample)                               # Use age at blood sample
  )

# ---------------------------
# Exploratory Data Analysis
# ---------------------------
# Define transformed biomarkers
transformed_biomarkers <- c("glucose_mmol", "hdl", "ldl", "totchol", "trig",
                            "lnhba1c", "lncreat_umol", "cyst", "lncrp")

# Calculate skewness and kurtosis
skew_kurt_results <- calculate_skewness_kurtosis(df_transformed, transformed_biomarkers)
print("Skewness and Kurtosis of Transformed Biomarkers:")
print(skew_kurt_results)
write.csv(skew_kurt_results, file.path(output_dir, "skewness_kurtosis_results.csv"), row.names = FALSE)

# Generate histograms
plot_histograms(df_transformed, transformed_biomarkers, histograms_dir)

# Generate scatter plots of biomarkers vs age
plot_scatterplots(df_transformed, transformed_biomarkers, scatterplots_dir)

# ---------------------------
# Stratified Correlation Calculation
# ---------------------------
# Split data into male and female datasets
df_male <- df_transformed %>% filter(sex == 1)
df_female <- df_transformed %>% filter(sex == 2)

# Calculate correlations in males
correlation_results_male <- calculate_correlations(df_male, transformed_biomarkers, age_col = "age")

# Calculate correlations in females
correlation_results_female <- calculate_correlations(df_female, transformed_biomarkers, age_col = "age")

# Save correlation results
write.csv(correlation_results_male, file.path(output_dir, "correlation_results_male.csv"), row.names = FALSE)
write.csv(correlation_results_female, file.path(output_dir, "correlation_results_female.csv"), row.names = FALSE)

# Select biomarkers based on correlation threshold (|r| > 0.1)
selected_biomarkers_male <- correlation_results_male %>%
  filter(Selected == TRUE) %>%
  pull(Biomarker)

selected_biomarkers_female <- correlation_results_female %>%
  filter(Selected == TRUE) %>%
  pull(Biomarker)

# Save sex-specific selected biomarkers
writeLines(selected_biomarkers_male, file.path(output_dir, "selected_biomarkers_male.txt"))
writeLines(selected_biomarkers_female, file.path(output_dir, "selected_biomarkers_female.txt"))

# Combine selected biomarkers (union of male and female selected biomarkers)
selected_biomarkers_anywhere <- union(selected_biomarkers_male, selected_biomarkers_female)
writeLines(selected_biomarkers_anywhere, file.path(output_dir, "selected_biomarkers_anywhere.txt"))

# ---------------------------
# Data Exclusion Based on Selected Biomarkers
# ---------------------------
# Exclude rows with missing values in selected biomarkers, age and bmi
df_selected <- df_transformed %>%
  drop_na(all_of(c("age", "bmi", selected_biomarkers_anywhere)))

observations_after_selected_biomarkers <- nrow(df_selected)
cat("Number of observations after excluding based on selected biomarkers:", observations_after_selected_biomarkers, "\n")

# ---------------------------
# Incorporate Additional Data
# ---------------------------
# Prepare additional datasets
fi_cleaned <- fi %>%
  select(twin_id, eversmok, edyrs, bestzyg, fi_10percent_log)

telo_cleaned <- telo %>%
  select(twin_id, ts_qced) %>%
  mutate(Telomere = ifelse(ts_qced > 0, log(ts_qced), NA)) %>%
  select(twin_id, Telomere)

prs_cleaned <- prs %>%
  select(twin_id, SCORE1_SUM) %>%
  rename(PRS = SCORE1_SUM)

# Merge additional data into df_selected
df_final <- df_selected %>%
  left_join(fi_cleaned, by = "twin_id") %>%
  left_join(telo_cleaned, by = "twin_id") %>%
  left_join(prs_cleaned, by = "twin_id")

# Rename columns for consistency
df_final <- df_final %>%
  rename(
    smoker = eversmok,
    education_years = edyrs,
    Frailty_Index = fi_10percent_log,
    zygosity = bestzyg
  ) %>%
  mutate(
    smoker = as.numeric(smoker),
    zygosity = as.numeric(zygosity)
  )

# Exclude rows with missing values in PRS, Frailty_Index, and Telomere. There are also 6 missing values in education_years, remove.
df_final <- df_final %>%
  drop_na(PRS, Frailty_Index, Telomere, education_years)

# Update final number of observations
final_observations <- nrow(df_final)
cat("Final number of observations after merging additional data and cleaning:", final_observations, "\n")

# ---------------------------
# Reorder Columns in df_final
# ---------------------------
# Desired column order
desired_order <- c(
  "twin_id", "pair_id", "zygosity", "age_at_bloodsample", "age_end_of_followup", "status",
  "sex", "bmi", "smoker", "education_years",
  selected_biomarkers_anywhere,  # Include all selected biomarkers
  "Frailty_Index", "Telomere", "PRS"
)

# Reorder the columns, ensure that the columns exist in df_final
available_columns <- intersect(desired_order, names(df_final))
df_final <- df_final %>%
  select(all_of(available_columns))

# ---------------------------
# Data Exclusion Summary
# ---------------------------

exclusion_summary <- data.frame(
  Step = c(
    "Initial Dataset",
    "After Outlier Removal",
    "After Excluding Missing in Selected Biomarkers",
    "After Merging Additional Data and Excluding Missing Values"
  ),
  Observations = c(
    nrow(merged_df),
    nrow(df_transformed),
    observations_after_selected_biomarkers,
    final_observations
  )
)

# Combine initial_completeness and post_outlier_completeness into a single data frame. This to get insight into the outliner exclusion step
completeness_comparison <- initial_completeness %>%
  rename(
    Completeness_Before = Completeness,
    Percentage_Before = Percentage
  ) %>%
  left_join(
    post_outlier_completeness %>%
      rename(
        Completeness_After = Completeness,
        Percentage_After = Percentage
      ),
    by = "Biomarker"
  ) %>%
  mutate(
    Completeness_Diff = Completeness_Before - Completeness_After,
    Percentage_Diff = Percentage_Before - Percentage_After
  )


print("Data Exclusion Summary:")
print(exclusion_summary)

# Display the comparison table
print("Insight into Exclusion Step2: Completeness Comparison Before and After Outlier Removal:")
print(completeness_comparison)

# ---------------------------
# Save the Final Cleaned Data as 1_TwinGene_df_no_BioAge
# ---------------------------

# Save the file
write.csv(df_final, file.path(main_folder, "Data", "1_TwinGene_df_no_BioAge.csv"), row.names = FALSE)

# ---------------------------
# Clean the Environment
# ---------------------------
rm(list = ls())

# ---------------------------
# End of Script
# ---------------------------
