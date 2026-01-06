DFMMC
================

<!-- README.md is generated from README.Rmd. Please edit that file -->

# DFMMC: Dynamic Factor Model Matrix Completion

An R package for high-dimensional time series matrix completion under
logistic missing patterns.

## Installation

You can install the development version of DFMMC from
[GitHub](https://github.com/chai-super/DFMMC) with:

``` r
# install.packages("devtools")
devtools::install_github("chai-super/DFMMC")
```

## Example

``` r
library(DFMMC)

# Generate simulated data
set.seed(123)
data_gen <- generate_factor_data_theory(n = 100, p = 200, delta = c(0, 0, 0))

# Generate missing pattern with logistic mechanism
missing_gen <- generate_missing_logistic(data_gen, missing_rate = 0.3)

# Create observed data (missing values set to 0)
Y_obs <- data_gen$Z * missing_gen$W

# Apply DFM-MC algorithm
result <- dfm_mc_completion(
  Y = Y_obs,
  W = missing_gen$W,
  p_est = missing_gen$p_est
)

# Evaluate performance
metrics <- evaluate_performance(
  Theta_true = data_gen$Theta,
  Theta_hat = result$Theta_hat,
  W = missing_gen$W
)

cat("Normalized RMSE:", metrics$RMSE, "\n")
cat("Correlation:", metrics$Correlation, "\n")
```

## Main Functions

1.  `generate_factor_data_theory()` - Generate factor model data with
    theoretical factor strength
2.  `generate_missing_logistic()` - Generate logistic missing patterns
3.  `dfm_mc_completion()` - Main DFM-MC algorithm for matrix completion
4.  `run_dfmmc_experiment()` - Run complete experiments
5.  `create_experiment_configs()` - Create experiment configurations

## Citation

If you use this package, please cite:

> Your Citation Here

## License

MIT License
