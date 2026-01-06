# ==============================================================================
# 数据生成函数 - 修正因子强度定义
# ==============================================================================

#' Generate factor model data with theoretical factor strength
#'
#' This function generates high-dimensional time series data using a dynamic
#' factor model with theoretically defined factor strengths.
#'
#' @param n Number of time points
#' @param p Number of variables (dimensions)
#' @param delta Factor strength parameters (length 3)
#' @param noise_var Noise variance parameter
#' @return List containing generated data
#' @export
generate_factor_data_theory <- function(n, p, delta, noise_var = 0.1) {
  r <- 3

  # 生成因子过程
  Phi <- matrix(c(
    0.9, 0.2, 0.1,
    0.3, 0.8, 0.2,
    0.1, 0.3, 0.7
  ), nrow = r, byrow = TRUE)

  max_eig <- max(abs(eigen(Phi)$values))
  if (max_eig >= 1) {
    Phi <- Phi * 0.9 / max_eig
  }

  # 生成因子创新
  eta <- matrix(rnorm(r * (n + 100)), nrow = r)

  # 生成VAR(1)过程
  F_mat <- matrix(0, r, n + 100)
  F_mat[, 1] <- eta[, 1]

  for (t in 2:(n + 100)) {
    F_mat[, t] <- Phi %*% F_mat[, t-1] + eta[, t]
  }

  F_mat <- F_mat[, 101:(100 + n)]

  # 生成因子载荷矩阵A - 修正因子强度定义
  if (length(delta) != r) {
    stop(sprintf("delta参数长度应为%d，当前为%d", r, length(delta)))
  }

  # 根据Lam et al. (2011)的定义：||a_j||^2 ≍ N^{1-δ_j}
  # 因此每列的范数应为 sqrt(p^{1-δ_j})
  A <- matrix(0, p, r)

  # 首先生成正交基
  for (i in 1:r) {
    # 生成随机向量
    v <- rnorm(p)

    # 与前i-1个向量正交化
    if (i > 1) {
      for (j in 1:(i-1)) {
        proj <- sum(v * A[, j]) / sum(A[, j]^2)
        v <- v - proj * A[, j]
      }
    }

    # 归一化
    v <- v / sqrt(sum(v^2))

    # 缩放到目标范数
    target_norm <- sqrt(p^(1 - delta[i]))
    A[, i] <- v * target_norm
  }

  # 验证范数
  for (j in 1:r) {
    actual_norm <- sqrt(sum(A[, j]^2))
    target_norm <- sqrt(p^(1 - delta[j]))
    cat(sprintf("  因子%d: δ=%.1f, 目标范数=%.2f, 实际范数=%.2f, 比值=%.4f\n",
                j, delta[j], target_norm, actual_norm, actual_norm/target_norm))
  }

  # 生成信号矩阵
  Theta <- A %*% F_mat

  # 计算信号方差
  signal_var <- var(as.vector(Theta))

  # 生成噪声 - 保持信噪比一致
  target_snr <- 1.0
  target_noise_var <- signal_var / target_snr

  # 生成对角协方差矩阵
  noise_cov <- diag(rep(target_noise_var, p))

  # 添加弱相关性
  for (i in 1:(p-1)) {
    for (j in (i+1):min(p, i+5)) {
      corr <- runif(1, -0.1, 0.1)
      noise_cov[i, j] <- noise_cov[j, i] <- corr * sqrt(noise_cov[i, i] * noise_cov[j, j])
    }
  }

  # 确保正定
  noise_cov <- as.matrix(nearPD(noise_cov)$mat)

  # 生成相关噪声
  epsilon <- t(mvrnorm(n, rep(0, p), noise_cov))

  # 生成完整数据
  Z <- Theta + epsilon

  # 计算实际信噪比
  actual_snr <- var(as.vector(Theta)) / var(as.vector(epsilon))

  # 计算每个因子的相对贡献
  factor_contributions <- numeric(r)
  for (j in 1:r) {
    # 修正这里：确保矩阵维度匹配
    # A[, j] 是 p×1 向量，需要转换为矩阵
    # F_mat[j, ] 是 1×n 向量，也需要转换为矩阵
    factor_signal <- matrix(A[, j], ncol = 1) %*% matrix(F_mat[j, ], nrow = 1)
    factor_contributions[j] <- var(as.vector(factor_signal)) / signal_var
  }

  cat(sprintf("  因子贡献率: 因子1=%.2f%%, 因子2=%.2f%%, 因子3=%.2f%%\n",
              factor_contributions[1]*100, factor_contributions[2]*100, factor_contributions[3]*100))
  cat(sprintf("  总信噪比: %.3f\n", actual_snr))

  return(list(
    Z = Z,
    Theta = Theta,
    A = A,
    F = F_mat,
    epsilon = epsilon,
    p = p,
    n = n,
    r = r,
    delta = delta,
    snr = actual_snr,
    factor_contributions = factor_contributions
  ))
}
