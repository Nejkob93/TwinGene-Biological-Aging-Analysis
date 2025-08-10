# ---------------------------
# Script Name: 4_create_table1.R
# Purpose: Create Table 1 for the dataset df.
#
# Author: Jakob Lindh
# Date Created: 2024-10-11
# Email: jakob.lindh@ki.se
# ---------------------------

# Load required libraries
library(dplyr)
library(table1)
library(htmltools)
library(webshot2)

# ---------------------------
# Environment Setup
# ---------------------------

main_folder <- "C:/Users/jakolin/OneDrive - Karolinska Institutet/Manuscript_TwinGene"
output_dir <- file.path(main_folder, "Output")
data_folder <- file.path(main_folder, "Data")

# ---------------------------
# Load and Prepare Dataset
# ---------------------------

# Load your dataset
df <- read.csv(file.path(data_folder, "2_TwinGene_df_with_BioAge.csv"))

# Recode the sex variable to be a factor with labels "Male" and "Female"
df$sex <- factor(df$sex, levels = c(1, 2), labels = c("Male", "Female"))

# Get counts per sex
sex_counts <- table(df$sex)

# Update levels of sex to include counts
levels(df$sex) <- paste0(levels(df$sex), " (N=", sex_counts, ")")

# ---------------------------
# Recode Zygosity and Create Twin Status Variable
# ---------------------------

# Recode the zygosity variable
df$zygosity <- factor(df$zygosity, levels = c(1, 2, 3, 4),
                      labels = c("MZ", "DZ same sex", "Unknown", "DZ opposite sex"))

# Create the twin_status variable
df <- df %>%
  group_by(pair_id) %>%
  mutate(n_in_pair = n()) %>%
  ungroup() %>%
  mutate(
    twin_status = case_when(
      n_in_pair == 1 ~ 'Single Responder',
      zygosity == "MZ" ~ 'MZ Twin',
      zygosity %in% c("DZ same sex", "DZ opposite sex") ~ 'DZ Twin',
      TRUE ~ 'Unknown'
    )
  )

# Exclude 'Unknown' twin status if there would be any (it's)
df <- df %>% filter(twin_status != 'Unknown')

# Convert twin_status to factor and set the desired order
df$twin_status <- factor(df$twin_status,
                         levels = c("Single Responder", "DZ Twin", "MZ Twin"))

# ---------------------------
# Recode Categorical Variables
# ---------------------------

# Recode status and smoker as factors
df$status <- factor(df$status, levels = c(0, 1), labels = c("Alive", "Deceased"))
df$smoker <- factor(df$smoker, levels = c(0, 1), labels = c("Non-smoker", "Smoker"))

# ---------------------------
# Define Variable Labels for the Table
# ---------------------------

# Create a variable for Number of Participants
df$Number_of_Participants <- 1

# Assign label to the new variable
label(df$Number_of_Participants) <- "Number of participants<sup>c</sup>"

# Assign labels to other variables
label(df$age_at_bloodsample) <- "Age at baseline"
label(df$bmi) <- "BMI (kg/m²)"
label(df$status) <- "Death during follow-up"
label(df$smoker) <- "Smoking Status"
label(df$education_years) <- "Education (years)"

# ---------------------------
# Create Additional Variables
# ---------------------------

# Create 'age_at_death' variable
df <- df %>%
  mutate(age_at_death = ifelse(status == "Deceased", age_end_of_followup, NA_real_))
label(df$age_at_death) <- "Age at death<sup>d</sup>"

# Create 'Years_of_follow_up' variable
df <- df %>%
  mutate(Years_of_follow_up = age_end_of_followup - age_at_bloodsample)
label(df$Years_of_follow_up) <- "Years of follow-up"

# Define variables to include in the table
vars_to_include <- c("Number_of_Participants", "age_at_bloodsample", "bmi", "Years_of_follow_up",
                     "status", "age_at_death", "smoker", "education_years")

# ---------------------------
# Custom Rendering Functions
# ---------------------------


# Function for continuous variables: mean (SD)
my_render_cont <- function(x) {
  with(stats.apply.rounding(stats.default(x), digits = 2),
       sprintf("%s (%s)", MEAN, SD))
}

# Function for categorical variables: counts and percentages
my_render_cat <- function(x, ...) {
  c("", sapply(stats.default(x, ...), function(y) {
    with(y, sprintf("%d (%.1f%%)", FREQ, PCT))
  }))
}

# Custom rendering function for Number of Participants
my_render_n <- function(x) {
  # Calculate the sum (count) of the variable
  total_n <- sum(x, na.rm = TRUE)
  # Return the count as a string
  sprintf("%d", total_n)
}

# Function to render only 'Deceased' for 'Death during follow-up'
my_render_deceased <- function(x, name, ...) {
  deceased_count <- sum(x == "Deceased", na.rm = TRUE)
  deceased_pct <- (deceased_count / sum(!is.na(x))) * 100
  sprintf("%d (%.1f%%)", deceased_count, deceased_pct)
}

# Main rendering function
my_render_var <- function(x, name, ...) {
  if (name == "Number_of_Participants") {
    my_render_n(x)
  } else if (name == "status") {
    my_render_deceased(x)
  } else if (is.numeric(x)) {
    my_render_cont(x)
  } else {
    my_render_cat(x)
  }
}

# Custom function to render stratification labels
my_render_strat <- function(label, n, ...) {
  # Remove variable names from the label
  label_clean <- gsub(".*=", "", label)
  
  # Add superscripts for "Single Responder" and "DZ Twin"
  label_clean <- gsub("Single Responder", "Single Responder<sup>a</sup>", label_clean)
  label_clean <- gsub("DZ Twin", "DZ Twin<sup>b</sup>", label_clean)
  
  # Return the cleaned label with superscripts
  return(label_clean)
}
# ---------------------------
# Create the Table
# ---------------------------

# Create Table 1, stratified by sex and twin_status
tbl1 <- table1(
  as.formula(paste("~", paste(vars_to_include, collapse = " + "), "| sex + twin_status")),
  data = df,
  render = my_render_var,
  render.strat = my_render_strat,
  overall = FALSE,
  footnote = "<sup>a</sup>Single responders include twins whose partner did not respond in SALT, twins from opposite-sex twin pairs, and one randomly selected member of each same-sex twin pair.<br>
              <sup>b</sup>DZ twins referes to the same-sex dizygotic twins.<br>
              <sup>c</sup>Number of participants refers to the count of of single responders or the quantity of individuals within of individuals in DZ/MZ twin pairs.<br>
              <sup>d</sup>Age at death is calculated only for deceased participants."
)

# ---------------------------
# View & Save Table
# ---------------------------

# Print the table in R
print(tbl1)

# Save the table as an HTML file
html_file <- file.path(output_dir, "Table1.html")
save_html(tbl1, file = html_file)

# Save the table as a JPEG image
image_file <- file.path(output_dir, "Table1.jpeg")
webshot2::webshot(url = html_file, 
                  file = image_file, 
                  selector = "table",
                  zoom = 2,
                  delay = 0.5)

# ---------------------------
# Clean the Environment
# ---------------------------
rm(list = ls())

# ---------------------------
# End of Script
# ---------------------------
