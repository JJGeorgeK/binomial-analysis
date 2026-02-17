# 01_data_preparation.R
# Author: [Your name]
# Date: [Date]
# Purpose: Prepare mayfly occurrence data for binomial GLM analysis ----

# Load packages ----
library(tidyverse)
library(janitor)
library(here)

# Read data ----
mayfly_raw <- read_csv(here("data", "mayfly_contamination.csv"))

# Examine structure ----
glimpse(mayfly_raw)
summary(mayfly_raw)

# Calculate key variables ----
# set up win/loss columns


# Data quality checks ----


# Check ranges


# Exploratory plots ----
# Proportion vs copper
# [Your code here]

# Distribution of copper
# [Your code here]

# Explore confounders
# Look at correlation between copper and oxygen levels
# [Your code here - e.g., copper vs DO relationship]

# Save cleaned data ----
# write_csv(mayfly, here("data", "mayfly_clean.csv"))
