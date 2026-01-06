# ==============================================================================
# 运行单个实验函数
# ==============================================================================

#' Run a single DFM-MC experiment
#'
#' Runs a complete experiment with data generation, missing pattern creation,
#' and matrix completion.
#'
#' @param config Experiment configuration list
#' @return List with experiment results
#' @export
run_single_experiment <- function(config) {
  set.seed(config$seed_base)

  p <- config$dimension[1]
  T_len <- config$dimension[2]
  delta_pattern <- config$delta_pattern
  pattern_name <- config$pattern_name
  target_missing_rate <- config$missing_rate

  cat(sprintf("\n运行实验: N=%d, T=%d, 模式=%s, 缺失率=%.1f\n",
              p, T_len, pattern_name, target_missing_rate))

  # 生成完整数据
  data_gen <- generate_factor_data_theory(n = T_len, p = p, delta = delta_pattern)

  # 生成缺失（使用正确的Logistic缺失机制）
  missing_gen <- tryCatch({
    generate_missing_logistic_correct(
      data_gen,
      missing_rate = target_missing_rate,
      d1 = 10,
      d2 = 8
    )
  }, error = function(e) {
    cat(sprintf("  错误: 生成缺失失败 - %s\n", e$message))
    return(NULL)
  })

  if (is.null(missing_gen)) {
    return(list(success = FALSE))
  }

  # 输出缺失生成信息
  cat(sprintf("  实际缺失率: %.4f (目标: %.4f)\n",
              missing_gen$missing_rate, target_missing_rate))
  cat(sprintf("  观测概率估计误差: %.4f\n", missing_gen$p_error))
  cat(sprintf("  样本量/参数维度: %.1f\n", missing_gen$sample_to_param_ratio))
  cat(sprintf("  稀疏性恢复F1分数: %.3f\n", missing_gen$f1_score))

  # 创建观测数据
  Y_obs <- data_gen$Z
  Y_obs[missing_gen$W == 0] <- 0

  # 应用DFM-MC方法
  dfm_result <- tryCatch({
    dfm_mc_completion_correct(
      Y = Y_obs,
      W = missing_gen$W,
      p_est = missing_gen$p_est,
      r = 3,
      k0 = 4
    )
  }, error = function(e) {
    cat(sprintf("  错误: DFM-MC失败 - %s\n", e$message))
    return(NULL)
  })

  if (is.null(dfm_result)) {
    return(list(
      success = FALSE,
      rmse = NA,
      correlation = NA
    ))
  }

  # 评估性能
  metrics <- evaluate_performance(
    Theta_true = data_gen$Theta,
    Theta_hat = dfm_result$Theta_hat,
    W = missing_gen$W
  )

  return(list(
    success = TRUE,
    snr = data_gen$snr,
    actual_missing_rate = missing_gen$missing_rate,
    p_error = missing_gen$p_error,
    coef_error = missing_gen$coef_error,
    f1_score = missing_gen$f1_score,
    sample_to_param_ratio = missing_gen$sample_to_param_ratio,
    rmse = metrics$RMSE,
    correlation = metrics$Correlation,
    iterations = dfm_result$iterations
  ))
}
