# Mayfly Occurrence and Heavy Metal Contamination Analysis

## Project Overview

Analysis of mayfly presence in freshwater streams across a copper contamination gradient.

## Data

- **Source**: [Provided for course (mayfly_contamination.csv)]
- **Sample size**: 120 sites with [3-8] kick-net samples per site
- **Response variable**: 
  - samples_with_mayfly = number of kick-net samples containing mayflies (success)
  - samples_collected = total kick-net samples (trials)
  - Modelled using cbind(successes, failures) where failures = samples_collected - samples_with_mayfly
- **Primary predictor**: Dissolved copper concentration (3.2-156.8 μg/L)
- **Covariates**: dissolved oxygen (mg/L)

## Files

- `mayfly_contamination.csv`: Raw data
- `01_data_preparation.R`: Data cleaning and exploration
- `02_binomial_analysis.R`: GLM fitting and model selection
- `analysis_report.qmd`: Results write-up and figure
- `README.md`: This file

## Analysis Workflow

1. **Data preparation**: 
   - Created proportion and binary presence variables
   - Checked for data quality issues
   - Explored predictor correlations
   
2. **Model selection**: 
   - Tested for confounding by dissolved oxygen
   - Tested for overdispurtion (dispersion ratio ≈ 1.599, p < 0.001)
   - Refit models using quasibinomial for inference (robust SEs)
   - Tested dissolved oxygen as a covariate; collinearity was low (VIF ≈ 1.08)
3. **Final model**: 
   - cbind(samples_with_mayfly, samples_without_mayfly) ~ log_copper_ugl + do_mgl
   - Dispersion parameter: φ̂=1.6
   - Justification: Overdispersion required quasibinomial inference; dissolved oxygen improved explanation of variation and remained supported after correcting SEs; multicollinearity was negligible.

4. **Key finding**: 
   - Increasing copper strongly reduced mayfly detection, while higher dissolved oxygen increased detection probability.

## Software

- R version: [4.5.2]
- Key packages:
  - tidyverse v[version]
  - performance v[version]
  - emmeans v[version]

## Results

Inference based on quasibinomial GLM due to overdispersion (φ̂ ≈ 1.6). Copper had a strong negative effect on detection: a 1-unit increase in log_copper_ugl reduced the odds of mayfly detection by ~70% (OR = 0.304, 95% CI: 0.198–0.467). Dissolved oxygen had a positive effect: each 1 mg/L increase in do_mgl increased odds by 35% (OR = 1.35, 95% CI: 1.05–1.73).

See `analysis_report.qmd` for full write-up and figure.

## Key Decisions

- Used binomial response specification as successes/failures with cbind() to account for variable sampling effort among sites.
- Checked and addressed overdispersion; used quasibinomial when dispersion ratio exceeded 1.5.
- Tested dissolved oxygen as a covariate due to moderate correlation with copper (r = −0.503); confirmed low VIF (≈ 1.08).
- Reported effects as odds ratios with confidence intervals and interpreted results on the probability scale using model-based predictions.

## Author

[Joel]  
[24/02/26]