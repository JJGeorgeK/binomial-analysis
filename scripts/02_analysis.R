# 02_binomial_analysis.R
# Author: [Your name]
# Date: [Date]
# Purpose: Binomial GLM analysis of copper effects on mayfly occurrence ----

# Load packages ----
library(tidyverse)
library(performance)
library(emmeans)
library(here)
library(broom)
library(MASS)

# Load cleaned data ----
# source(here("scripts", "01_data_preparation.R"))
# OR
# mayfly <- read_csv(here("data", "mayfly_clean.csv"))

# 1. Fit initial binomial GLM ----
# Using cbind specification (recommended)
# [Your code here]


# Check overdispersion
# [Your code here]

# Diagnostic plots
# [Your code here]


# 2. Add potential confounders ----
# Does dissolved oxygen explain additional variation?
# [Your code here]

# 3. Address overdispersion ----
# If dispersion > 1.5, use quasibinomial
# [Your code here]

# Check diagnostics
# [Your code here]

# Compare inference: binomial vs quasibinomial
# [Your code here]

# 4. Justify final model choice ----
# [Your justification in comments]

# 5. Extract key results ----
# Coefficients as odds ratios
# [Your code here]

# Predicted probabilities across copper gradient
# [Your code here]

# Find LC₅₀ (copper concentration at 50% probability)
# [Your code here]

# Predictions at key concentrations
# [Your code here]

# 6. Generate data for publication figure ----
# [Your code here]
