# ---------------------------
# Script Name: 2_biological_age_calculation.R
# Purpose: Calculate biological ages using the BioAge package.
#          Train algorithms using NHANES III data and project onto TwinGene data.
#
# Author: Jakob Lindh
# Date Created: 2024-10-10
# Email: jakob.lindh@ki.se
# ---------------------------

# Load required libraries
library(dplyr)
library(BioAge)
library(ggplot2)

# ---------------------------
# Environment Setup
# ---------------------------
main_folder <- "C:/Users/jakolin/OneDrive - Karolinska Institutet/Manuscript_TwinGene"
output_dir <- file.path(main_folder, "Output")
data_folder <- file.path(main_folder, "Data")

# ---------------------------
# Load datasets
# ---------------------------

# Load your TwinGene dataset and name it 'df'
df <- read.csv(file.path(data_folder, "1_TwinGene_df_no_BioAge.csv"))

# Load selected biomarkers
selected_biomarkers <- readLines(file.path(output_dir, "selected_biomarkers_anywhere.txt"))

# ---------------------------
# Data Preparation
# ---------------------------

# Rename columns to match NHANES III
df <- df %>%
  rename(
    sampleID = twin_id,
    gender = sex,
    age = age_at_bloodsample
  )

# Ensure 'gender' and 'smoker' are numeric
df$gender <- as.numeric(df$gender)
df$smoker <- as.numeric(df$smoker)

# ---------------------------
# Step 1: Train Algorithms Using NHANES III Data
# ---------------------------

# Train HD using NHANES III data
hd <- hd_nhanes(biomarkers = selected_biomarkers)

# Train KDM using NHANES III data
kdm <- kdm_nhanes(biomarkers = selected_biomarkers)

# Train PhenoAge using NHANES III data
phenoage <- phenoage_nhanes(biomarkers = selected_biomarkers)


# Assemble NHANES IV dataset with projected biological aging measures for analysis
data = merge(hd$data, kdm$data) %>% merge(., phenoage$data)

# ---------------------------
# Step 2: Project Algorithms onto TwinGene Data
# ---------------------------

### Project HD onto TwinGene data
# HD calculation for males
df_hd_m <- df %>%
  filter(gender == 1) %>%
  hd_calc(
    data = .,
    reference = df %>% filter(gender == 1),
    biomarkers = selected_biomarkers
  )

# HD calculation for females
df_hd_f <- df %>%
  filter(gender == 2) %>%
  hd_calc(
    data = .,
    reference = df %>% filter(gender == 2),
    biomarkers = selected_biomarkers
  )

# Combine HD data
hd_data <- bind_rows(df_hd_m$data, df_hd_f$data)


### Project KDM onto TwinGene data
# KDM males
df_kdm_m <- kdm_calc(
  data = df %>%
    filter(gender == 1),
  biomarkers = selected_biomarkers,
  fit = kdm$fit$male,
  s_ba2 = kdm$fit$male$s_b2
)

# KDM females
df_kdm_f <- kdm_calc(
  data = df %>%
    filter(gender == 2),
  biomarkers = selected_biomarkers,
  fit = kdm$fit$female,
  s_ba2 = kdm$fit$female$s_b2
)

# Combine the KDM datasets
kdm_data <- rbind(df_kdm_f$data, df_kdm_m$data)


### Project Phenoage onto TwinGene data
# Phenoage males
df_phenoage_m <- phenoage_calc(
  data = df %>%
    filter(gender == 1),
  biomarkers = selected_biomarkers,
  fit = phenoage$fit
)

# Phenoage females
df_phenoage_f <- phenoage_calc(
  data = df %>%
    filter(gender == 2),
  biomarkers = selected_biomarkers,
  fit = phenoage$fit
)


# Combine the Phenoage datasets
phenoage_data <- rbind(df_phenoage_f$data, df_phenoage_m$data)

# ---------------------------
# Step 3: Merge Biological Age Data
# ---------------------------

# Merge the calculated biological ages back into df
df_bioage <- df %>%
  left_join(hd_data %>% select(sampleID, hd, hd_log), by = "sampleID") %>%
  left_join(kdm_data %>% select(sampleID, kdm, kdm_advance), by = "sampleID") %>%
  left_join(phenoage_data %>% select(sampleID, phenoage, phenoage_advance), by = "sampleID")

# Rename sampleID back to twin_id 
df_bioage <- df_bioage %>%
  rename(
    twin_id = sampleID,
    sex= gender,
    age_at_bloodsample = age
  )

# ---------------------------
# Step 4: Standardize Predictors
# ---------------------------

# Standardize variables
df_bioage_standard <- df_bioage %>%
  mutate(across(
    c(kdm, phenoage, hd, Telomere, PRS, Frailty_Index),
    ~ as.numeric(scale(.))
  ))

# ---------------------------
# Step 5: Plot Histograms of Standardized Predictor Distributions and Chronological Age
# ---------------------------

# Reshape the data to long format for plotting, include a local copy where age_end_of_followup is conditionally filtered for status == 0 (alive)
df_long <- df_bioage_standard %>%
  mutate(age_end_of_followup_alive = ifelse(status == 0, age_end_of_followup, NA)) %>% # Create a temporary column
  pivot_longer(
    cols = c(kdm, phenoage, hd, Telomere, PRS, Frailty_Index, age_at_bloodsample, age_end_of_followup_alive),
    names_to = "Variable",
    values_to = "Value"
  )

# Ensure Variable is a factor
df_long$Variable <- factor(df_long$Variable, levels = unique(df_long$Variable))

# Create the histogram plot
hist_plot <- ggplot(df_long, aes(x = Value)) +
  geom_histogram(bins = 30, fill = 'skyblue', color = 'black', alpha = 0.7) +
  facet_wrap(~ Variable, scales = "free") +
  theme_minimal() +
  labs(
    title = "Distributions of Standardized Predictors and Chronological Age",
    x = "Standardized Value",
    y = "Frequency"
  )

# Save the plot
ggsave(
  filename = file.path(output_dir, "standardized_bioage_predictors_histogram.png"),
  plot = hist_plot,
  width = 12,
  height = 8,
  dpi = 300
)


# ---------------------------
# Step 6: Plot Correlations Among Biological Aging Measures
# ---------------------------


agevar2 <- c("kdm", "phenoage", "hd", "Telomere", "PRS", "Frailty_Index", "age_at_bloodsample")

# Prepare labels for each variable in to_test
label2 = c(
  "PRS" = "Polygenic\n Risk Score",
  "age_at_bloodsample" = "Chronological\n Age",  
  "phenoage"="Phenotypic\n Age",    
  "kdm"="KDM",
  "hd" = "Homeostatic\n Dysregulation",
  "Frailty_Index" = "Frailty Index",  
  "Telomere" = "Telomere\n Length"
)

# Use variable name to define the axis type ("int" or "float")
axis_type = c(
  "PRS"="float",  
  "age_at_bloodsample" = "float",  
  "phenoage"="float",  
  "kdm"="float",
  "hd"="float",
  "Frailty_Index"="float",
  "Telomere"="float"
)

# Open the PNG device
file_path <- file.path(output_dir, "correlations_predictors_CA.png")
png(file_path, width = 800, height = 600)

# Plot the correlations among biological aging measures
plot_baa(df_bioage_standard, agevar2, label2, axis_type)

# Close the device
dev.off()


# ---------------------------
# Step 7: Save the Final Data as 2_TwinGene_df_with_BioAge
# ---------------------------

# Save the file
write.csv(df_bioage_standard, file.path(main_folder, "Data", "2_TwinGene_df_with_BioAge.csv"), row.names = FALSE)

# ---------------------------
# Clean the Environment
# ---------------------------
rm(list = ls())

# ---------------------------
# End of Script
# ---------------------------
