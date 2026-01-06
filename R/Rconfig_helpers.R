# ==============================================================================
# 评估性能函数
# ==============================================================================

#' Evaluate completion performance
#'
#' Calculates RMSE and correlation between true and estimated matrices.
#'
#' @param Theta_true True signal matrix
#' @param Theta_hat Estimated matrix
#' @param W Missing indicator matrix
#' @return List with RMSE and correlation
#' @export
evaluate_performance <- function(Theta_true, Theta_hat, W) {
  missing_idx <- which(W == 0, arr.ind = TRUE)

  if (nrow(missing_idx) == 0) {
    return(list(RMSE = 0, Correlation = 1))
  }

  true_vals <- numeric(nrow(missing_idx))
  pred_vals <- numeric(nrow(missing_idx))

  for (i in 1:nrow(missing_idx)) {
    row_idx <- missing_idx[i, 1]
    col_idx <- missing_idx[i, 2]
    true_vals[i] <- Theta_true[row_idx, col_idx]
    pred_vals[i] <- Theta_hat[row_idx, col_idx]
  }

  # 标准化RMSE
  true_sd <- sd(true_vals)
  if (true_sd > 1e-10 && !is.na(true_sd)) {
    rmse <- sqrt(mean((true_vals - pred_vals)^2)) / true_sd
  } else {
    rmse <- sqrt(mean((true_vals - pred_vals)^2))
  }

  # 相关系数
  if (length(true_vals) > 1 && length(pred_vals) > 1) {
    if (sd(true_vals) > 1e-10 && sd(pred_vals) > 1e-10 &&
        !is.na(sd(true_vals)) && !is.na(sd(pred_vals))) {
      correlation <- tryCatch({
        cor_val <- cor(true_vals, pred_vals)
        if (is.na(correlation)) 0 else cor_val
      }, error = function(e) 0)
    } else {
      correlation <- 0
    }
  } else {
    correlation <- 0
  }

  return(list(RMSE = rmse, Correlation = correlation))
}

# ==============================================================================
# 实验配置（36种情况）
# ==============================================================================

#' Create experiment configurations
#'
#' Creates a list of 36 experiment configurations for comprehensive testing.
#'
#' @return List of experiment configurations
#' @export
create_experiment_configs <- function() {
  dimensions <- list(
    c(200, 400),   # N=50, T=50
    c(400, 600), # N=100, T=100
    c(600, 800)  # N=200, T=200
  )

  factor_patterns <- list(
    c(0, 0, 0),      # 强因子
    c(0.7, 0.7, 0.7), # 弱因子
    c(0, 0.5, 0.7)      # 混合因子
  )

  pattern_names <- c("强因子", "弱因子", "混合因子")
  missing_rates <- c(0.1, 0.2, 0.3, 0.4)

  # 生成所有实验配置
  all_configs <- list()
  config_id <- 1

  for (dim_idx in 1:length(dimensions)) {
    for (pattern_idx in 1:length(factor_patterns)) {
      for (rate_idx in 1:length(missing_rates)) {
        all_configs[[config_id]] <- list(
          config_id = config_id,
          dimension = dimensions[[dim_idx]],
          delta_pattern = factor_patterns[[pattern_idx]],
          pattern_name = pattern_names[pattern_idx],
          missing_rate = missing_rates[rate_idx],
          seed_base = 1000 + config_id * 100
        )
        config_id <- config_id + 1
      }
    }
  }

  cat(sprintf("总实验配置数: %d\n", length(all_configs)))
  cat(sprintf("预期: 3(维度) × 3(因子模式) × 4(缺失率) = 36\n"))
  cat(sprintf("实际: %d\n", length(all_configs)))

  return(all_configs)
}

# ==============================================================================
# 运行所有实验的辅助函数
# ==============================================================================

#' Run all DFM-MC experiments
#'
#' Runs all 36 experiment configurations and returns results.
#'
#' @return List of experiment results
#' @export
run_all_experiments <- function() {
  configs <- create_experiment_configs()

  cat("\n开始运行36种实验情况...\n")

  results_list <- list()
  success_count <- 0

  for (config_id in 1:length(configs)) {
    config <- configs[[config_id]]

    result <- run_single_experiment(config)

    results_list[[config_id]] <- list(
      config_id = config$config_id,
      dimension = sprintf("%dx%d", config$dimension[1], config$dimension[2]),
      pattern = config$pattern_name,
      target_missing_rate = config$missing_rate,
      snr = ifelse(result$success, result$snr, NA),
      actual_missing_rate = ifelse(result$success, result$actual_missing_rate, NA),
      p_error = ifelse(result$success, result$p_error, NA),
      coef_error = ifelse(result$success, result$coef_error, NA),
      f1_score = ifelse(result$success, result$f1_score, NA),
      sample_to_param_ratio = ifelse(result$success, result$sample_to_param_ratio, NA),
      rmse = ifelse(result$success, result$rmse, NA),
      correlation = ifelse(result$success, result$correlation, NA),
      iterations = ifelse(result$success, result$iterations, NA),
      success = ifelse(result$success, TRUE, FALSE)
    )

    if (result$success) {
      success_count <- success_count + 1
      cat(sprintf("  结果: RMSE=%.4f, 相关系数=%.4f\n",
                  result$rmse, result$correlation))
    } else {
      cat("  实验失败\n")
    }
  }

  cat(sprintf("\n成功完成实验: %d/%d\n", success_count, length(configs)))

  return(results_list)
}

# ==============================================================================
# 结果分析函数
# ==============================================================================

#' Analyze experiment results
#'
#' Analyzes and summarizes experiment results.
#'
#' @param results_list List of experiment results
#' @return Data frame with summary statistics
#' @export
analyze_results <- function(results_list) {
  # 转换为数据框
  results_df <- data.frame()
  for (r in results_list) {
    if (r$success) {
      results_df <- rbind(results_df, data.frame(
        config_id = r$config_id,
        dimension = r$dimension,
        pattern = r$pattern,
        target_missing_rate = r$target_missing_rate,
        actual_missing_rate = r$actual_missing_rate,
        snr = r$snr,
        p_error = r$p_error,
        coef_error = r$coef_error,
        f1_score = r$f1_score,
        sample_to_param_ratio = r$sample_to_param_ratio,
        rmse = r$rmse,
        correlation = r$correlation,
        iterations = r$iterations,
        stringsAsFactors = FALSE
      ))
    }
  }

  return(results_df)
}
