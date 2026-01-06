# ==============================================================================
# 修正的Logistic缺失机制生成函数
# ==============================================================================

#' Generate logistic missing pattern
#'
#' Generates missing values following a logistic regression model with
#' both individual and time covariates.
#'
#' @param data_gen Output from generate_factor_data_theory
#' @param missing_rate Target missing rate
#' @param d1 Dimension of individual covariates
#' @param d2 Dimension of time covariates
#' @return List containing missing pattern information
#' @export
generate_missing_logistic_correct <- function(data_gen, missing_rate = 0.3, d1 = 10, d2 = 8) {
  p <- data_gen$p
  T_len <- data_gen$n

  cat(sprintf("  生成缺失: p=%d, T=%d, d1=%d, d2=%d\n", p, T_len, d1, d2))

  # Step 1: 生成个体协变量矩阵 S ∈ ℝ^{p × d1}
  S <- matrix(rnorm(p * d1, 0, 1), nrow = p, ncol = d1)

  # Step 2: 生成时间协变量矩阵 X ∈ ℝ^{T × d2}
  X <- matrix(rnorm(T_len * d2, 0, 1), nrow = T_len, ncol = d2)

  # Step 3: 设定真实逻辑回归参数
  alpha_true <- rnorm(1, 0, 0.5)
  beta1_true <- numeric(d1)
  beta2_true <- numeric(d2)

  # 随机选择部分协变量有影响（稀疏性）
  active_s <- sample(1:d1, max(3, floor(d1/3)))
  active_t <- sample(1:d2, max(2, floor(d2/3)))

  beta1_true[active_s] <- rnorm(length(active_s), 0, 0.3)
  beta2_true[active_t] <- rnorm(length(active_t), 0, 0.3)

  cat(sprintf("  参数维度: α (1) + β1 (%d) + β2 (%d) = %d\n",
              d1, d2, 1 + d1 + d2))
  cat(sprintf("  稀疏性: %d/%d个个体协变量, %d/%d个时间协变量有影响\n",
              length(active_s), d1, length(active_t), d2))

  # Step 4: 计算线性预测值 η_{i,t} = α + s_i^T β1 + x_t^T β2
  S_beta1 <- S %*% beta1_true
  X_beta2 <- X %*% beta2_true

  eta_matrix <- matrix(alpha_true, nrow = p, ncol = T_len)
  S_beta1_expanded <- matrix(rep(S_beta1, T_len), nrow = p, ncol = T_len)
  X_beta2_expanded <- matrix(rep(t(X_beta2), each = p), nrow = p, ncol = T_len)

  eta_matrix <- eta_matrix + S_beta1_expanded + X_beta2_expanded

  # Step 5: 计算真实观测概率 p_{i,t} = logit^{-1}(η_{i,t})
  p_true <- 1 / (1 + exp(-eta_matrix))

  # 调整截距以使平均观测概率 ≈ 1 - missing_rate
  target_p_obs <- 1 - missing_rate
  current_avg <- mean(p_true)

  # 使用二分法调整截距
  if (abs(current_avg - target_p_obs) > 0.01) {
    binary_search_intercept <- function(target, current_intercept, tolerance = 1e-4, max_iter = 50) {
      lower <- current_intercept - 5
      upper <- current_intercept + 5

      for (iter in 1:max_iter) {
        mid <- (lower + upper) / 2

        eta_test <- matrix(mid, nrow = p, ncol = T_len) + S_beta1_expanded + X_beta2_expanded
        p_test <- 1 / (1 + exp(-eta_test))
        p_test <- pmin(pmax(p_test, 0.1), 0.9)

        current_avg_test <- mean(p_test)

        if (abs(current_avg_test - target) < tolerance) {
          return(mid)
        }

        if (current_avg_test < target) {
          lower <- mid
        } else {
          upper <- mid
        }
      }

      return((lower + upper) / 2)
    }

    alpha_true <- binary_search_intercept(target_p_obs, alpha_true)

    eta_matrix <- matrix(alpha_true, nrow = p, ncol = T_len) +
      S_beta1_expanded + X_beta2_expanded
    p_true <- 1 / (1 + exp(-eta_matrix))
  }

  # 截断在[0.1, 0.9]之间
  p_true <- pmin(pmax(p_true, 0.1), 0.9)

  # 再次检查平均观测概率
  final_avg <- mean(p_true)
  cat(sprintf("  调整后平均观测概率: %.4f (目标: %.4f)\n", final_avg, target_p_obs))

  # Step 6: 生成缺失指示矩阵 W_{i,t} ~ Bernoulli(p_{i,t})
  if (any(is.na(p_true)) || any(is.nan(p_true))) {
    cat("  警告: p_true 包含 NA 或 NaN，将其替换为0.5\n")
    p_true[is.na(p_true) | is.nan(p_true)] <- 0.5
  }

  if (any(p_true < 0) || any(p_true > 1)) {
    cat("  警告: p_true 超出 [0,1] 范围，进行截断\n")
    p_true <- pmin(pmax(p_true, 0), 1)
  }

  W <- matrix(rbinom(p * T_len, 1, p_true), nrow = p, ncol = T_len)

  # Step 7: 从观测数据估计逻辑回归参数
  cat("  拟合逻辑回归...\n")

  # 准备数据：将矩阵转换为长格式
  n_samples <- p * T_len

  # 构建设计矩阵 (n_samples × (1 + d1 + d2))
  design_matrix <- matrix(0, nrow = n_samples, ncol = 1 + d1 + d2)
  design_matrix[, 1] <- 1

  for (j in 1:d1) {
    design_matrix[, 1 + j] <- rep(S[, j], T_len)
  }

  for (j in 1:d2) {
    design_matrix[, 1 + d1 + j] <- rep(X[, j], each = p)
  }

  # 响应变量
  y <- as.vector(W)

  # 使用glmnet进行带正则化的逻辑回归
  cv_fit <- tryCatch({
    glmnet::cv.glmnet(design_matrix, y,
              family = "binomial",
              alpha = 0.5,
              type.measure = "deviance",
              nfolds = min(5, length(unique(y))),
              standardize = FALSE)
  }, error = function(e) {
    cat(sprintf("  警告: cv.glmnet失败: %s\n", e$message))
    return(NULL)
  })

  if (is.null(cv_fit)) {
    lambda_opt <- 0.01
    logistic_fit <- glmnet::glmnet(design_matrix, y,
                           family = "binomial",
                           alpha = 0.5,
                           lambda = lambda_opt,
                           standardize = FALSE)
  } else {
    lambda_opt <- cv_fit$lambda.min
    logistic_fit <- glmnet(design_matrix, y,
                           family = "binomial",
                           alpha = 0.5,
                           lambda = lambda_opt,
                           standardize = FALSE)
  }

  # Step 8: 计算估计的观测概率
  eta_est <- predict(logistic_fit, newx = design_matrix, type = "link")
  p_est <- 1 / (1 + exp(-eta_est))
  p_est <- pmin(pmax(p_est, 0.1), 0.9)
  p_est_matrix <- matrix(p_est, nrow = p, ncol = T_len)

  # Step 9: 评估估计质量
  p_error <- mean(abs(p_est_matrix - p_true))
  beta_est <- as.numeric(coef(logistic_fit))
  beta_true_full <- c(alpha_true, beta1_true, beta2_true)

  if (length(beta_est) != length(beta_true_full)) {
    if (length(beta_est) > length(beta_true_full)) {
      beta_est <- beta_est[1:length(beta_true_full)]
    } else {
      beta_est_full <- rep(0, length(beta_true_full))
      beta_est_full[1:length(beta_est)] <- beta_est
      beta_est <- beta_est_full
    }
  }

  coef_error <- sqrt(mean((beta_est - beta_true_full)^2))

  # 稀疏性恢复指标
  true_active <- which(abs(beta_true_full[-1]) > 1e-4) + 1
  est_active <- which(abs(beta_est[-1]) > 1e-4) + 1

  true_positive <- length(intersect(true_active, est_active))
  false_positive <- length(setdiff(est_active, true_active))
  false_negative <- length(setdiff(true_active, est_active))

  precision <- ifelse(length(est_active) > 0, true_positive / length(est_active), 1)
  recall <- ifelse(length(true_active) > 0, true_positive / length(true_active), 1)
  f1_score <- ifelse(precision + recall > 0, 2 * precision * recall / (precision + recall), 0)

  # 实际缺失率
  actual_missing_rate <- 1 - mean(W)

  return(list(
    W = W,
    p_true = p_true,
    p_est = p_est_matrix,
    covariates = list(
      S = S,
      X = X,
      alpha_true = alpha_true,
      beta1_true = beta1_true,
      beta2_true = beta2_true,
      beta_est = beta_est,
      lambda_opt = lambda_opt
    ),
    missing_rate = actual_missing_rate,
    target_missing_rate = missing_rate,
    p_error = p_error,
    coef_error = coef_error,
    precision = precision,
    recall = recall,
    f1_score = f1_score,
    design_matrix_dim = dim(design_matrix),
    param_dim = 1 + d1 + d2,
    sample_size = n_samples,
    sample_to_param_ratio = n_samples / (1 + d1 + d2)
  ))
}
