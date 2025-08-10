# ---------------------------
# Script Name: 3_cox_models_and_forest_plots.R
# Purpose: Create Univariate and Multivariate Cox models
#          and generate forest plots using df.
#
# Author: Jakob Lindh
# Date Created: 2024-10-11
# Email: jakob.lindh@ki.se
# ---------------------------

# Load required libraries
library(survival)
library(dplyr)
library(ggplot2)
library(cowplot)

# ---------------------------
# Environment Setup
# ---------------------------
main_folder <- "C:/Users/jakolin/OneDrive - Karolinska Institutet/Manuscript_TwinGene"
output_dir <- file.path(main_folder, "Output")
data_folder <- file.path(main_folder, "Data")

# ---------------------------
# Load datasets
# ---------------------------

# Load the TwinGene dataset with BioAge measures
df <- read.csv(file.path(data_folder, "2_TwinGene_df_with_BioAge.csv"))

# Adding descriptions to the columns
attr(df$status, "label") <- "1 = dead, 0 = alive"
attr(df$smoker, "label") <- "1 = smoker, 0 = not smoker"
attr(df$sex, "label") <- "1 = Male, 2 = Female"
attr(df$zygosity, "label") <- "1 = MZ, 2 = DZ same sex, 3 = unknown, 4 = DZ opposite sex"
attr(df$age_end_of_followup, "label") <- "2024-02-26"
attr(df$Frailty_Index, "label") <- "10%"

# ---------------------------
# Data Preparation
# ---------------------------

# Ensure variable types are correct
df$zygosity <- factor(df$zygosity)
df$smoker <- as.numeric(df$smoker)
df$sex <- as.numeric(df$sex)
df$pair_id <- as.character(df$pair_id)  # Ensure pair_id is a character

# Exclude observations with invalid times
df <- df %>%
  filter(age_end_of_followup > age_at_bloodsample)

# Create twin_status variable
df <- df %>%
  group_by(pair_id) %>%
  mutate(n_in_pair = n()) %>%
  ungroup() %>%
  mutate(
    twin_status = case_when(
      n_in_pair == 1 ~ 'Single Responder',
      zygosity == 1 ~ 'MZ Twin',
      zygosity %in% c(2, 4) ~ 'DZ Twin',
      TRUE ~ 'Unknown'
    )
  )

# Check if there are any 'Unknown' twin statuses
unknown_count <- df %>%
  filter(twin_status == 'Unknown') %>%
  nrow()

cat("Number of 'Unknown' twin statuses:", unknown_count, "\n")

# Convert twin_status to factor and set the desired order
df$twin_status <- factor(df$twin_status,
                         levels = c("Single Responder", "DZ Twin", "MZ Twin"))

# Filter dataset to include only twins (MZ and DZ)
twin_data <- df %>%
  filter(twin_status %in% c("MZ Twin", "DZ Twin"))

# Filter dataset to ensure only complete pairs are included
complete_pairs <- twin_data %>%
  group_by(pair_id) %>%
  filter(n() == 2) %>%  # Keep pairs that have exactly two observations
  ungroup()

# ---------------------------
# Define predictors and covariates
# ---------------------------

predictors <- c("kdm", "phenoage", "hd", "Telomere", "PRS", "Frailty_Index")
covariates <- "sex + bmi + smoker + education_years"

# ---------------------------
# Function to extract Cox model summaries
# ---------------------------

extract_cox_summary <- function(cox_model) {
  summary_model <- summary(cox_model)
  hr_exp <- summary_model$coef[, "exp(coef)"]
  ci <- confint(cox_model)
  ci_lower <- exp(ci[, 1])
  ci_upper <- exp(ci[, 2])
  p_values <- summary_model$coef[, "Pr(>|z|)"]
  result <- data.frame(
    Variable = rownames(summary_model$coef),
    HR = hr_exp,
    CI_lower = ci_lower,
    CI_upper = ci_upper,
    P_value = p_values,
    stringsAsFactors = FALSE
  )
  return(result)
}

# ---------------------------
# Function to create forest plots using ggplot2
# ---------------------------

plot_forest_gg <- function(results_df, plot_title) {
  # Adjust Variable names if needed
  results_df$Variable <- factor(results_df$Variable, levels = rev(results_df$Variable))
  
  # Create labels for p-values
  results_df$P_value_label <- ifelse(results_df$P_value < 0.0001, "< 0.0001",
                                     paste0("P = ", formatC(results_df$P_value, format = "f", digits = 4)))
  
  # Create the ggplot
  p <- ggplot(results_df, aes(x = HR, y = Variable)) +
    geom_point(shape = 15, size = 4, color = "royalblue") +
    geom_errorbarh(aes(xmin = CI_lower, xmax = CI_upper), height = 0.2, color = "darkblue") +
    geom_text(aes(label = P_value_label), vjust = -1.5, hjust = 0.5, size = 3.5) +  # Place p-value above the point
    geom_vline(xintercept = 1, linetype = "dashed") +
    scale_x_continuous(breaks = c(0.5, 1, 1.5, 2), limits = c(0.5, 2)) +
    labs(title = plot_title, x = "Hazard Ratio", y = "") +
    theme_minimal() +
    theme(
      axis.text.y = element_text(size = 10),
      plot.title = element_text(hjust = 0.5)
    )
  return(p)
}

# ---------------------------
# Fit Cox models using df
# ---------------------------

cox_models <- list()
for (var in predictors) {
  formula <- as.formula(paste0("Surv(age_at_bloodsample, age_end_of_followup, status) ~ ", 
                               var, " + ", covariates, " + cluster(pair_id)"))
  cox_models[[var]] <- coxph(formula, data = df)
}

# ---------------------------
# Extract Summaries from Cox Models
# ---------------------------

# Create an empty list to store the extracted summaries
extracted_summaries <- list()

# Loop through each Cox model, extract the summary, and store it
for (var in predictors) {
  extracted_summaries[[var]] <- extract_cox_summary(cox_models[[var]])
}

# ---------------------------
# Combine the Top Rows from Summaries
# ---------------------------

# Extract the top row (main variable) from each summary
top_rows <- lapply(extracted_summaries, function(x) x[1, ])

# Combine the top rows into one data frame
combined_top_summary <- do.call(rbind, top_rows)

# Save combined_top_summary as forest_plot_combined_top_summary.csv
write.csv(combined_top_summary, file.path(output_dir, "forest_plot_combined_top_summary.csv"), row.names = FALSE)

# Print the combined summary
print(combined_top_summary)

# ---------------------------
# Create Forest Plot using ggplot2
# ---------------------------

# Create the plot
forest_plot <- plot_forest_gg(combined_top_summary, "Hazard Ratios and 95% Confidence Intervals")

# Save the plot
ggsave(filename = file.path(output_dir, "Forest_Plot_df.png"), plot = forest_plot, width = 8, height = 6)

# ---------------------------
# Stratifying by Zygosity (MZ vs DZ)
# ---------------------------

# Subset data based on zygosity
df_MZ <- df %>% filter(zygosity == 1)
df_DZ <- df %>% filter(zygosity %in% c(2, 4))

# ---------------------------
# MZ Twins
# ---------------------------

# Fit Cox models for MZ twins
cox_models_MZ <- list()
for (var in predictors) {
  formula <- as.formula(paste0("Surv(age_at_bloodsample, age_end_of_followup, status) ~ ",
                               var, " + ", covariates, " + strata(pair_id)"))
  cox_models_MZ[[var]] <- coxph(formula, data = df_MZ)
}

# Extract Summaries from Cox Models for MZ twins
extracted_summaries_MZ <- list()
for (var in predictors) {
  extracted_summaries_MZ[[var]] <- extract_cox_summary(cox_models_MZ[[var]])
}

# Combine the Top Rows from Summaries for MZ twins
top_rows_MZ <- lapply(extracted_summaries_MZ, function(x) x[1, ])
combined_top_summary_MZ <- do.call(rbind, top_rows_MZ)
combined_top_summary_MZ$Zygosity <- "MZ"

# ---------------------------
# DZ Twins
# ---------------------------

# Fit Cox models for DZ twins
cox_models_DZ <- list()
for (var in predictors) {
  formula <- as.formula(paste0("Surv(age_at_bloodsample, age_end_of_followup, status) ~ ",
                               var, " + ", covariates, " + strata(pair_id)"))
  cox_models_DZ[[var]] <- coxph(formula, data = df_DZ)
}

# Extract Summaries from Cox Models for DZ twins
extracted_summaries_DZ <- list()
for (var in predictors) {
  extracted_summaries_DZ[[var]] <- extract_cox_summary(cox_models_DZ[[var]])
}

# Combine the Top Rows from Summaries for DZ twins
top_rows_DZ <- lapply(extracted_summaries_DZ, function(x) x[1, ])
combined_top_summary_DZ <- do.call(rbind, top_rows_DZ)
combined_top_summary_DZ$Zygosity <- "DZ"

# ---------------------------
# Create Side-by-Side Forest Plots for MZ and DZ Twins
# ---------------------------

# Create plots
forest_plot_MZ <- plot_forest_gg(combined_top_summary_MZ, "MZ Twins")
forest_plot_DZ <- plot_forest_gg(combined_top_summary_DZ, "DZ Twins")

# Combine the plots side by side
combined_plot_zygosity <- plot_grid(forest_plot_MZ, forest_plot_DZ, labels = c("", ""), ncol = 2)

# Save the combined plot
ggsave(filename = file.path(output_dir, "Forest_Plot_MZ_DZ.png"), plot = combined_plot_zygosity, width = 16, height = 6)


# Combine top summary zygosity
combined_top_summary_zygosity <- rbind(combined_top_summary_MZ, combined_top_summary_DZ)

# Save combined_top_summary_zygosity
write.csv(combined_top_summary_zygosity, file.path(output_dir, "combined_top_summary_zygosity.csv"), row.names = FALSE)

# Print the combined summary
print(combined_top_summary_zygosity)


# ---------------------------
# Stratifying by Sex
# ---------------------------

# Subset Data for Male and Female
df_male <- complete_pairs %>% filter(sex == 1)
df_female <- complete_pairs %>% filter(sex == 2)

# Update covariates to exclude sex
covariates_sex <- "bmi + smoker + education_years"

# ---------------------------
# Males
# ---------------------------

# Fit Cox Models for Males
cox_models_male <- list()
for (var in predictors) {
  formula <- as.formula(paste0("Surv(age_at_bloodsample, age_end_of_followup, status) ~ ",
                               var, " + ", covariates_sex, " + cluster(pair_id)"))
  cox_models_male[[var]] <- coxph(formula, data = df_male)
}

# Extract Summaries from Cox Models for Males
extracted_summaries_male <- list()
for (var in predictors) {
  extracted_summaries_male[[var]] <- extract_cox_summary(cox_models_male[[var]])
}

# Combine the Top Rows from Summaries for Males
top_rows_male <- lapply(extracted_summaries_male, function(x) x[1, ])
combined_top_summary_male <- do.call(rbind, top_rows_male)
combined_top_summary_male$Sex <- "male"

# ---------------------------
# Females
# ---------------------------

# Fit Cox Models for Females
cox_models_female <- list()
for (var in predictors) {
  formula <- as.formula(paste0("Surv(age_at_bloodsample, age_end_of_followup, status) ~ ",
                               var, " + ", covariates_sex, " + cluster(pair_id)"))
  cox_models_female[[var]] <- coxph(formula, data = df_female)
}

# Extract Summaries from Cox Models for Females
extracted_summaries_female <- list()
for (var in predictors) {
  extracted_summaries_female[[var]] <- extract_cox_summary(cox_models_female[[var]])
}

# Combine the Top Rows from Summaries for Females
top_rows_female <- lapply(extracted_summaries_female, function(x) x[1, ])
combined_top_summary_female <- do.call(rbind, top_rows_female)
combined_top_summary_female$Sex <- "female"

# ---------------------------
# Create Side-by-Side Forest Plots for Males and Females
# ---------------------------

# Create plots
forest_plot_male <- plot_forest_gg(combined_top_summary_male, "Males")
forest_plot_female <- plot_forest_gg(combined_top_summary_female, "Females")

# Combine the plots side by side
combined_plot_sex <- plot_grid(forest_plot_male, forest_plot_female, labels = c("A", "B"), ncol = 2)

# Save the combined plot
ggsave(filename = file.path(output_dir, "Forest_Plot_Males_Females.png"), plot = combined_plot_sex, width = 16, height = 6)

# Combine top summary sex
combined_top_summary_sex <- rbind(combined_top_summary_male, combined_top_summary_female)

# Save combined_top_summary_sex
write.csv(combined_top_summary_sex, file.path(output_dir, "combined_top_summary_sex.csv"), row.names = FALSE)

# Print the combined summary sex
print(combined_top_summary_sex)


# ---------------------------
# Multivariate Cox Models and Forest Plots
# ---------------------------

# Common variables to include in each multivariate model
common_vars <- c("Telomere", "PRS", "Frailty_Index")

# Function to perform multivariable Cox analysis and create forest plots
run_multivariate_cox <- function(data, main_var, common_vars, covariates, file_path, plot_title) {
  # Combine variables for the model
  vars_in_model <- c(main_var, common_vars)
  formula_str <- paste0("Surv(age_at_bloodsample, age_end_of_followup, status) ~ ",
                        paste(vars_in_model, collapse = " + "), " + ",
                        covariates, " + cluster(pair_id)")
  formula <- as.formula(formula_str)
  
  # Fit the Cox model
  cox_model <- coxph(formula, data = data)
  
  # Extract summary statistics
  results <- extract_cox_summary(cox_model)
  
  # Filter results to include only variables of interest
  results <- results[results$Variable %in% vars_in_model, ]
  
  # Print the results
  print(results)
  
  # Save the results
  variable_name <- paste0("combined_top_summary_multivariate_", main_var)
  assign(variable_name, results, envir = .GlobalEnv)  # Save in the global environment
  
  # Save the results to CSV
  write.csv(results, file.path(output_dir, paste0(variable_name, ".csv")), row.names = FALSE)
  
  # Create the forest plot using ggplot2
  plot_title_full <- paste0("Multivariate Model: ", main_var, " + Telomere + PRS + Frailty Index")
  forest_plot <- plot_forest_gg(results, plot_title_full)
  
  # Save the plot
  ggsave(filename = file_path, plot = forest_plot, width = 8, height = 6)
}

# ---------------------------
# Run Multivariate Models for Each Main Variable
# ---------------------------

# Covariates remain the same
covariates_multivar <- covariates  # You can modify if needed

# List to store file paths and plot titles
multivar_models <- list(
  list(main_var = "kdm", file_name = "Forest_Plot_Multivariate_kdm.png"),
  list(main_var = "phenoage", file_name = "Forest_Plot_Multivariate_phenoage.png"),
  list(main_var = "hd", file_name = "Forest_Plot_Multivariate_hd.png")
)

# Run multivariate Cox models and create forest plots
for (model in multivar_models) {
  file_path <- file.path(output_dir, model$file_name)
  run_multivariate_cox(
    data = df,
    main_var = model$main_var,
    common_vars = common_vars,
    covariates = covariates_multivar,
    file_path = file_path,
    plot_title = paste0("Multivariate Model with ", model$main_var)
  )
}

# ---------------------------
# Clean the Environment
# ---------------------------
rm(list = ls())

# ---------------------------
# End of Script
# ---------------------------