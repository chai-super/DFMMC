# Basic usage example for DFMMC package

library(DFMMC)

# Set random seed for reproducibility
set.seed(123)

# Example 1: Simple workflow
cat("=== Example 1: Basic Workflow ===\n")

# Generate data with strong factors
data_gen <- generate_factor_data_theory(
  n = 800,    # 800 time points
  p = 600,   # 600 variables
  delta = c(0, 0, 0)  # Strong factors
)

cat(sprintf("Generated data: %d variables × %d time points\n",
            data_gen$p, data_gen$n))
cat(sprintf("SNR: %.3f\n", data_gen$snr))

# Generate missing pattern
missing_gen <- generate_missing_logistic(
  data_gen,
  missing_rate = 0.2,  # 20% missing
  d1 = 5,   # Individual covariates
  d2 = 4    # Time covariates
)

cat(sprintf("Actual missing rate: %.2f%%\n",
            missing_gen$missing_rate * 100))

# Apply DFM-MC
Y_obs <- data_gen$Z * missing_gen$W

result <- dfm_mc_completion(
  Y = Y_obs,
  W = missing_gen$W,
  p_est = missing_gen$p_est,
  r = 3,
  k0 = 4,
  max_iter = 20
)

cat(sprintf("DFM-MC completed in %d iterations\n", result$iterations))

# Evaluate
metrics <- evaluate_performance(
  Theta_true = data_gen$Theta,
  Theta_hat = result$Theta_hat,
  W = missing_gen$W
)

cat(sprintf("Performance metrics:\n"))
cat(sprintf("  Normalized RMSE: %.4f\n", metrics$RMSE))
cat(sprintf("  Correlation: %.4f\n", metrics$Correlation))
