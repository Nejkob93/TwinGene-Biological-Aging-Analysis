# ---------------------------
# Script Name: 1_data_preparation_and_selection.R
# Purpose: Prepare data.
#          Clean data & select age-correlated biomarkers.
#          Visualize distributions and correlations.
#
# Author: Jakob Lindh
# Date Created: 2024-10-12
# Email: jakob.lindh@ki.se
# ---------------------------

# Load required packages
library(tidyverse)
library(readxl)
library(haven)
library(e1071)    # For skewness and kurtosis
library(ggplot2)  # For plotting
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
                        stringsAsFactors = FALSE)
  
  for (bm in biomarkers) {
    temp_data <- data %>% select(all_of(c(age_col, bm))) %>% drop_na()
    pearson_r <- cor(temp_data[[bm]], temp_data[[age_col]], method = "pearson")
    spearman_r <- cor(temp_data[[bm]], temp_data[[age_col]], method = "spearman")
    results <- rbind(results, data.frame(Biomarker = bm,
                                         Pearson_r = pearson_r,
                                         Spearman_r = spearman_r))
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

# ---------------------------
# Environment Setup
# ---------------------------
main_folder <- "C:/Users/jakolin/OneDrive - Karolinska Institutet/Manuscript_TwinGene"
output_dir <- file.path(main_folder, "Output")
data_folder <- file.path(main_folder, "Data")

# ---------------------------
# Load datasets
# ---------------------------

# Main datasets
pre_df <- read_excel(file.path(data_folder, "df_unfiltered_raw_id_240208.xlsx"))
cys_crea <- read_sas(file.path(data_folder, "tg_cystatin_creatinine_id_240208.sas7bdat"))
mort <- read_sas(file.path(data_folder, "mortality.sas7bdat"))

# Additional datasets to be merged later
prs <- read.table(file.path(data_folder, "prs_240529.txt"), header = TRUE, sep = "\t", stringsAsFactors = FALSE)
fi <- read_sas(file.path(data_folder, "salt_fi_240523.sas7bdat"))
telo <- read_sas(file.path(data_folder, "twingene_telomere_qced_240523.sas7bdat"))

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

# Create a copy of merged_df before outlier removal
merged_df_before_outlier <- merged_df

# Apply remove_outliers function to each raw biomarker column
for (col in raw_biomarkers) {
  merged_df[[col]] <- remove_outliers(merged_df[[col]])
}

# Create data frames of raw biomarkers before and after outlier removal
biomarkers_before <- merged_df_before_outlier %>% select(twin_id, all_of(raw_biomarkers))
biomarkers_after <- merged_df %>% select(twin_id, all_of(raw_biomarkers))

# For each biomarker, check if the value was non-NA before and is NA after
outlier_na <- ( !is.na(biomarkers_before[raw_biomarkers]) ) & is.na(biomarkers_after[raw_biomarkers])

# For each participant, check if any biomarker became NA due to outlier removal
participants_affected <- apply(outlier_na, 1, any)

# Number of participants affected by outlier removal
num_participants_affected <- sum(participants_affected)
total_participants <- nrow(merged_df)
percentage_affected <- (num_participants_affected / total_participants) * 100

cat("Number of participants who had at least one biomarker value set to NA due to outlier removal:", num_participants_affected, "\n")
cat("Total participants:", total_participants, "\n")
cat("Percentage of participants affected by outlier removal:", round(percentage_affected, 2), "%\n")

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
skew_kurt_biomarkers <- calculate_skewness_kurtosis(df_transformed, transformed_biomarkers)
print("Skewness and Kurtosis of Transformed Biomarkers:")
print(skew_kurt_biomarkers)
write.csv(skew_kurt_biomarkers, file.path(output_dir, "skewness_kurtosis_biomarkers.csv"), row.names = FALSE)

# ---------------------------
# Visualize Skewness and Kurtosis
# ---------------------------

# Reshape data for plotting
skew_kurt_long <- skew_kurt_biomarkers %>%
  pivot_longer(
    cols = c("Skewness", "Kurtosis"),
    names_to = "Statistic",
    values_to = "Value"
  )

# Plot skewness and kurtosis
skew_kurt_plot <- ggplot(skew_kurt_long, aes(x = Biomarker, y = Value, fill = Statistic)) +
  geom_bar(stat = "identity", position = "dodge", color = "black") +
  theme_minimal() +
  labs(
    title = "Skewness and Kurtosis of Transformed Biomarkers",
    x = "Biomarker",
    y = "Value"
  ) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

# Save the skewness and kurtosis plot
ggsave(
  filename = file.path(output_dir, "skewness_kurtosis_biomarkers.png"),
  plot = skew_kurt_plot,
  width = 10,
  height = 6,
  dpi = 300
)
# ---------------------------
# Generate Histograms
# ---------------------------

# Reshape data to long format for plotting histograms
df_long_hist <- df_transformed %>%
  pivot_longer(
    cols = all_of(transformed_biomarkers),
    names_to = "Biomarker",
    values_to = "Value"
  )

# Create histograms faceted by Biomarker
hist_plot <- ggplot(df_long_hist, aes(x = Value)) +
  geom_histogram(bins = 30, fill = 'skyblue', color = 'black', alpha = 0.7) +
  facet_wrap(~ Biomarker, scales = "free") +
  theme_minimal() +
  labs(
    title = "Distributions of Transformed Biomarkers",
    x = "Value",
    y = "Frequency"
  )

# Save the histogram plot
ggsave(
  filename = file.path(output_dir, "biomarkers_histogram.png"),
  plot = hist_plot,
  width = 12,
  height = 8,
  dpi = 300
)

# ---------------------------
# Generate Scatter Plots of Biomarkers vs Age
# ---------------------------

# Reshape data to long format for scatter plots
df_long_scatter <- df_transformed %>%
  pivot_longer(
    cols = all_of(transformed_biomarkers),
    names_to = "Biomarker",
    values_to = "Value"
  )

# Create scatter plots of Biomarker vs age, colored by sex
scatter_plot <- ggplot(df_long_scatter, aes(x = age_at_bloodsample, y = Value, color = factor(sex))) +
  geom_point(alpha = 0.5) +
  facet_wrap(~ Biomarker, scales = "free") +
  theme_minimal() +
  labs(
    title = "Scatter Plots of Transformed Biomarkers vs Age",
    x = "Age at Baseline",
    y = "Value",
    color = "Sex"
  ) +
  scale_color_manual(values = c("1" = "blue", "2" = "red"), labels = c("Male", "Female"))

# Save the scatter plot
ggsave(
  filename = file.path(output_dir, "biomarkers_scatterplots.png"),
  plot = scatter_plot,
  width = 12,
  height = 8,
  dpi = 300
)

# ---------------------------
# Stratified Correlation Calculation
# ---------------------------

# Split data into male and female datasets
df_male <- df_transformed %>% filter(sex == 1)
df_female <- df_transformed %>% filter(sex == 2)

# Calculate correlations in males
correlation_biomarkers_male <- calculate_correlations(df_male, transformed_biomarkers, age_col = "age_at_bloodsample")
correlation_biomarkers_male$Sex <- "Male"

# Calculate correlations in females
correlation_biomarkers_female <- calculate_correlations(df_female, transformed_biomarkers, age_col = "age_at_bloodsample")
correlation_biomarkers_female$Sex <- "Female"

# Combine correlation results
correlations_biomarkers_CA_sex <- rbind(correlation_biomarkers_male, correlation_biomarkers_female)

# Save correlation results
write.csv(correlations_biomarkers_CA_sex, file.path(output_dir, "correlations_biomarkers_CA_sex.csv"), row.names = FALSE)

# ---------------------------
# Visualize Correlations and Selected Biomarkers
# ---------------------------

# Add a column indicating whether the biomarker was selected (|r| > 0.1)
correlations_biomarkers_CA_sex <- correlations_biomarkers_CA_sex %>%
  mutate(
    Selected_Pearson = ifelse(abs(Pearson_r) > 0.1, "Selected", "Not Selected"),
    Selected_Spearman = ifelse(abs(Spearman_r) > 0.1, "Selected", "Not Selected")
  )

# Reshape data for plotting
correlation_long <- correlations_biomarkers_CA_sex %>%
  pivot_longer(
    cols = c("Pearson_r", "Spearman_r"),
    names_to = "Correlation_Type",
    values_to = "Correlation"
  ) %>%
  mutate(
    Selected = ifelse(Correlation_Type == "Pearson_r", Selected_Pearson, Selected_Spearman),
    Correlation_Type = ifelse(Correlation_Type == "Pearson_r", "Pearson", "Spearman")
  )

# Plot correlations
correlation_plot <- ggplot(correlation_long, aes(x = Biomarker, y = Correlation, fill = Selected)) +
  geom_bar(stat = "identity", position = position_dodge(), color = "black") +
  facet_grid(Sex ~ Correlation_Type) +
  geom_hline(yintercept = 0.1, linetype = "dashed", color = "red") +
  geom_hline(yintercept = -0.1, linetype = "dashed", color = "red") +
  theme_minimal() +
  labs(
    title = "Correlations of Biomarkers with Age by Sex",
    x = "Biomarker",
    y = "Correlation"
  ) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

# Save the correlation plot
ggsave(
  filename = file.path(output_dir, "correlations_biomarkers_CA_sex.png"),
  plot = correlation_plot,
  width = 14,
  height = 8,
  dpi = 300
)

# ---------------------------
# Select Biomarkers Based on Correlation Threshold (|r| > 0.1)
# ---------------------------

# Determine selected biomarkers for each sex and correlation type
selected_biomarkers_male <- correlation_biomarkers_male %>%
  filter(abs(Pearson_r) > 0.1 | abs(Spearman_r) > 0.1) %>%
  pull(Biomarker)

selected_biomarkers_female <- correlation_biomarkers_female %>%
  filter(abs(Pearson_r) > 0.1 | abs(Spearman_r) > 0.1) %>%
  pull(Biomarker)

# Combine selected biomarkers (union of male and female selected biomarkers)
selected_biomarkers_anywhere <- union(selected_biomarkers_male, selected_biomarkers_female)

# Save selected biomarkers
writeLines(selected_biomarkers_male, file.path(output_dir, "selected_biomarkers_male.txt"))
writeLines(selected_biomarkers_female, file.path(output_dir, "selected_biomarkers_female.txt"))
writeLines(selected_biomarkers_anywhere, file.path(output_dir, "selected_biomarkers_anywhere.txt"))


# ---------------------------
# Data Exclusion Based on Selected Biomarkers
# ---------------------------
# Exclude rows with missing values in selected biomarkers, age and bmi
df_selected <- df_transformed %>%
  drop_na(all_of(c("age", "bmi", selected_biomarkers_anywhere)))

# Number of participants before excluding missing data on selected biomarkers
participants_before_selection <- nrow(df_transformed)

# Number of participants after excluding missing data on selected biomarkers
observations_after_selected_biomarkers <- nrow(df_selected)

# Number of participants excluded due to missing data on selected biomarkers
number_excluded_selected_biomarkers <- participants_before_selection - observations_after_selected_biomarkers

# Percentage of participants with complete data on selected biomarkers
percentage_complete <- (observations_after_selected_biomarkers / participants_before_selection) * 100

cat("Number of participants with complete data on selected biomarkers:", observations_after_selected_biomarkers, "\n")
cat("Number of participants excluded due to missing data on selected biomarkers:", number_excluded_selected_biomarkers, "\n")
cat("Percentage of participants with complete data on selected biomarkers:", round(percentage_complete, 2), "%\n")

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

# Exclude rows with missing values in PRS, Frailty_Index, Telomere, and education_years
df_final <- df_final %>%
  drop_na(PRS, Frailty_Index, Telomere, education_years)

# Number of participants before merging additional data
participants_before_merging <- observations_after_selected_biomarkers

# Number of participants after merging additional data and excluding missing values
final_observations <- nrow(df_final)

# Number of participants excluded due to missing PRS, FI, Telomere, and education_years
number_excluded_additional_data <- participants_before_merging - final_observations

# Percentage of participants remaining after merging additional data
percentage_remaining <- (final_observations / participants_before_merging) * 100

cat("Final number of participants after merging additional data and cleaning:", final_observations, "\n")
cat("Number of participants excluded due to missing PRS, FI, Telomere, or education_years:", number_excluded_additional_data, "\n")
cat("Percentage of participants remaining after merging additional data:", round(percentage_remaining, 2), "%\n")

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
    total_participants,
    total_participants,  # Participant count remains the same after outlier removal
    observations_after_selected_biomarkers,
    final_observations
  ),
  Excluded = c(
    NA,
    num_participants_affected,  # Participants with at least one biomarker set to NA due to outliers
    number_excluded_selected_biomarkers,
    number_excluded_additional_data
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

# Save exclusion summary
write.csv(exclusion_summary, file.path(output_dir, "data_exclusion_summary.csv"), row.names = FALSE)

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
