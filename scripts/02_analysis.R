# 02_binomial_analysis.R
# Author: [Joel]
# Date: [24-02-26]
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
mayfly <- read_csv(here("data", "mayfly_clean.csv"))

# 1. Fit initial binomial GLM ----
# Using cbind specification (recommended)
m1_cu <- glm(
  cbind(samples_with_mayfly, samples_without_mayfly) ~ log_copper_ugl,
  family = binomial,
  data = mayfly
)

summary(m1_cu)


# Check overdispersion
phi_hat <- deviance(m1_cu) / df.residual(m1_cu)
phi_hat

performance::check_overdispersion(m1_cu)

m2_q <- glm(
  cbind(samples_with_mayfly, samples_without_mayfly) ~ log_copper_ugl + do_mgl,
  family = quasibinomial,
  data = mayfly
)

summary(m2_q)
drop1(m2_q, test = "F")

# Diagnostic plots
par(mfrow = c(2, 2))
plot(m2_q)
par(mfrow = c(1, 1))


# 2. Add potential confounders ----
# Does dissolved oxygen explain additional variation?
m2_q <- glm(
  cbind(samples_with_mayfly, samples_without_mayfly) ~ 
    log_copper_ugl + do_mgl,
  family = quasibinomial,
  data = mayfly
)

summary(m2_q)

# Test contribution of each term (use F-test for quasibinomial)
drop1(m2_q, test = "F")

# Check collinearity (important due to moderate Cu–DO correlation)
performance::check_collinearity(m2_q)



# 3. Address overdispersion ----
# If dispersion > 1.5, use quasibinomial
m1_q <- glm(
  cbind(samples_with_mayfly, samples_without_mayfly) ~ log_copper_ugl,
  family = quasibinomial,
  data = mayfly
)

m2_q <- glm(
  cbind(samples_with_mayfly, samples_without_mayfly) ~ 
    log_copper_ugl + do_mgl,
  family = quasibinomial,
  data = mayfly
)

summary(m1_q)
summary(m2_q)


# Check diagnostics
# Cook's distance (influence)
cooks <- cooks.distance(m2_q)

# Summary of influence values
summary(cooks)

# Identify most influential sites (top 5)
mayfly |>
  dplyr::mutate(cooks_d = cooks) |>
  dplyr::arrange(desc(cooks_d)) |>
  dplyr::slice(1:5) |>
  dplyr::select(
    site_id,
    samples_collected,
    samples_with_mayfly,
    do_mgl,
    log_copper_ugl,
    cooks_d
  )

# Standard GLM diagnostic plots
par(mfrow = c(2, 2))
plot(m2_q)
par(mfrow = c(1, 1))

# Compare inference: binomial vs quasibinomial
# Same mean structure; quasibinomial inflates SEs when overdispersion is present.

# Fit the binomial version of the same model (copper + DO)
m2_bin <- glm(
  cbind(samples_with_mayfly, samples_without_mayfly) ~ log_copper_ugl + do_mgl,
  family = binomial,
  data = mayfly
)

# Quasibinomial version 
m2_q <- glm(
  cbind(samples_with_mayfly, samples_without_mayfly) ~ log_copper_ugl + do_mgl,
  family = quasibinomial,
  data = mayfly
)

# Side-by-side coefficient tables (estimate + SE + p-value)
bin_table <- broom::tidy(m2_bin) |>
  dplyr::select(term, estimate, std.error, statistic, p.value) |>
  mutate(model = "binomial")

quasi_table <- broom::tidy(m2_q) |>
  dplyr::select(term, estimate, std.error, statistic, p.value) |>
  mutate(model = "quasibinomial")

bind_rows(bin_table, quasi_table) |>
  arrange(term, model)

# 4. Justify final model choice ----
# Final model choice:
# Overdispersion (φ ≈ 1.6) required use of quasibinomial.
# Dissolved oxygen remained significant under quasibinomial (p ≈ 0.021).
# Collinearity was low (VIF ≈ 1.08).
# Therefore, the final model includes log(copper) and dissolved oxygen
# fitted using a quasibinomial GLM.

# 5. Extract key results ----
# Coefficients as odds ratios
final_model <- m2_q

# Coefficient table on log-odds scale
broom::tidy(final_model)

# Odds ratios 
odds_ratios <- exp(coef(final_model))
odds_ratios

ci_logit <- confint.default(final_model)

or_table <- tibble(
  term = names(coef(final_model)),
  log_odds = coef(final_model),
  OR = exp(coef(final_model)),
  OR_low = exp(ci_logit[, 1]),
  OR_high = exp(ci_logit[, 2])
)

or_table

# Predicted probabilities across copper gradient
# Find LC50 (copper concentration at 50% probability)

b <- coef(m2_q)

do_ref <- median(mayfly$do_mgl)

log_lc50 <- -(b[1] + b["do_mgl"] * do_ref) / b["log_copper_ugl"]

lc50 <- exp(log_lc50)

lc50


# Predictions at key concentrations
# Estimate predicted probability at 5, 20, and 80 µg/L copper

b <- coef(m2_q)

do_ref <- median(mayfly$do_mgl)

# Create table of concentrations
key_conc <- c(5, 20, 80)

# Calculate predicted log-odds
logit_pred <- b[1] +
  b["log_copper_ugl"] * log(key_conc) +
  b["do_mgl"] * do_ref

# Convert to probability scale
prob_pred <- plogis(logit_pred)

# Display results
tibble(
  copper_ugl = key_conc,
  predicted_probability = prob_pred
)

# 6. Generate data for publication figure ----
# Create a prediction dataset across the observed copper gradient
b <- coef(m2_q)
do_ref <- median(mayfly$do_mgl)

# Sequence over observed log(copper)
log_cu_seq <- seq(min(mayfly$log_copper_ugl),
                  max(mayfly$log_copper_ugl),
                  length.out = 200)

# Predicted log-odds and probabilities
eta <- b[1] + b["log_copper_ugl"] * log_cu_seq + b["do_mgl"] * do_ref
p_hat <- plogis(eta)

# 95% CI on the link scale (Wald CI), then transform to probability
X <- model.matrix(~ log_copper_ugl + do_mgl,
                  data = tibble(log_copper_ugl = log_cu_seq, do_mgl = do_ref))

V <- vcov(m2_q)
se_eta <- sqrt(diag(X %*% V %*% t(X)))

p_low <- plogis(eta - 1.96 * se_eta)
p_high <- plogis(eta + 1.96 * se_eta)

# Put predictions into a dataframe for plotting
pred_df <- tibble(
  log_copper_ugl = log_cu_seq,
  copper_ugl = exp(log_cu_seq),      # back-transform for axis labels
  prob = p_hat,
  prob_low = p_low,
  prob_high = p_high
)

# Plot: raw data + fitted line + confidence ribbon
mayfly |>
  mutate(copper_ugl = exp(log_copper_ugl)) |>
  ggplot(aes(x = copper_ugl, y = prop_mayfly)) +
  geom_point(aes(size = samples_collected), alpha = 0.6) +
  geom_ribbon(data = pred_df,
              aes(x = copper_ugl, ymin = prob_low, ymax = prob_high),
              inherit.aes = FALSE, alpha = 0.2) +
  geom_line(data = pred_df,
            aes(x = copper_ugl, y = prob),
            inherit.aes = FALSE, linewidth = 1) +
  scale_x_continuous(trans = "log10") +
  labs(
    x = "Dissolved copper (µg/L, log10 scale)",
    y = "Probability of mayfly detection per kick-net sample",
    size = "Samples collected"
  ) +
  theme_minimal()
