# 01_data_preparation.R
# Author: [Joel]
# Date: [23-02-26]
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

mayfly <- mayfly_raw |>
  mutate(
    samples_without_mayfly = samples_collected - samples_with_mayfly,
    prop_mayfly = samples_with_mayfly / samples_collected
  )

# Data quality checks ----
mayfly |>
  filter(samples_with_mayfly > samples_collected)

#Negative or impossible values
mayfly |>
  filter(
    samples_collected < 0 |
      samples_with_mayfly < 0 |
      log_copper_ugl < 0 |
      do_mgl < 0
  )

#Missing values
mayfly |>
  summarise(across(everything(), ~ sum(is.na(.))))

#Quick range check of numeric variables
mayfly |>
  summarise(across(where(is.numeric),
                   list(min = ~ min(.x, na.rm = TRUE),
                        max = ~ max(.x, na.rm = TRUE))))

#Check for copper values outside plausible freshwater range (0–200 µg/L)
mayfly |>
  filter(log_copper_ugl > 200)

# Checking for logical impossibilities (e.g., successes > trials),
# negative or biologically implausible values, and missing data.
# These checks ensure the binomial response is valid before modelling.





# Check ranges
mayfly |>
  summarise(across(where(is.numeric),
                   list(
                     min = ~ min(.x, na.rm = TRUE),
                     max = ~ max(.x, na.rm = TRUE)
                   )))

# Sampling effort varies by site (samples_collected ranges from 3 to 8), so models must
# account for different trial sizes using a binomial cbind(successes, failures) response.
# Mayfly proportion spans 0–1 (some sites with 0% and some with 100% detection).
# Dissolved oxygen and log(copper) fall within plausible ranges, with no obvious outliers.




# Exploratory plots ----
# Proportion vs copper
mayfly |>
  mutate(copper_ugl = exp(log_copper_ugl)) |>
  ggplot(aes(x = copper_ugl, y = prop_mayfly)) +
  geom_point(aes(size = samples_collected), alpha = 0.7) +
  scale_x_continuous(trans = "log10") +
  labs(
    x = "Dissolved copper (µg/L, log10 scale)",
    y = "Proportion of kick-net samples with mayflies",
    size = "Samples collected"
  ) +
  theme_minimal()

# Visual inspection suggests [describe pattern]:
# e.g., proportion of mayfly detections appears to decline with increasing copper,
# with potential non-linearity across the contamination gradient.



# Distribution of copper
mayfly |>
  mutate(copper_ugl = exp(log_copper_ugl)) |>
  ggplot(aes(x = copper_ugl)) +
  geom_histogram(bins = 30) +
  scale_x_continuous(trans = "log10") +
  labs(
    x = "Dissolved copper (µg/L, log10 scale)",
    y = "Number of sites"
  ) +
  theme_minimal()
# Copper concentrations span a broad contamination gradient.
# Raw copper appears right-skewed (typical for environmental contaminants),
# supporting the use of log-transformed copper in modelling.




# Explore confounders
# Look at correlation between copper and oxygen levels
mayfly |>
  mutate(copper_ugl = exp(log_copper_ugl)) |>
  ggplot(aes(x = copper_ugl, y = do_mgl)) +
  geom_point(alpha = 0.7) +
  scale_x_continuous(trans = "log10") +
  labs(
    x = "Dissolved copper (µg/L, log10 scale)",
    y = "Dissolved oxygen (mg/L)"
  ) +
  theme_minimal()

# Pearson correlation between log copper and dissolved oxygen
mayfly |>
  summarise(correlation = cor(log_copper_ugl, do_mgl))

# Pearson correlation between log copper and dissolved oxygen = -0.50.
# This indicates a moderate negative relationship: sites with higher copper
# tend to have lower dissolved oxygen.
# Collinearity is possible but not extreme; dissolved oxygen should be tested
# as a covariate in the binomial GLM.


# Save cleaned data ----
write_csv(mayfly, here("data", "mayfly_clean.csv"))
