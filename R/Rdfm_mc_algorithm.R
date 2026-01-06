# ==============================================================================
# DFM-MC核心算法
# ==============================================================================

#' DFM-MC Matrix Completion Algorithm
#'
#' Implements the Dynamic Factor Model Matrix Completion algorithm for
#' high-dimensional time series with missing values.
#'
#' @param Y Observed data matrix with missing values
#' @param W Missing indicator matrix (1=observed, 0=missing)
#' @param p_est Estimated observation probabilities
#' @param r Number of factors
#' @param k0 Number of lags for covariance estimation
#' @param max_iter Maximum number of iterations
#' @param tol Convergence tolerance
#' @return List with completion results
#' @export
dfm_mc_completion_correct <- function(Y, W, p_est, r = 3, k0 = 4, max_iter = 30, tol = 1e-4) {
  p <- nrow(Y)
  n <- ncol(Y)

  # 初始化：只使用观测数据
  Y_obs <- Y * W

  # 计算加权自协方差矩阵
  compute_weighted_cov <- function(k) {
    Sigma <- matrix(0, p, p)
    count <- 0

    for (t in 1:(n - k)) {
      obs_mask <- W[, t] * W[, t + k]
      if (sum(obs_mask) > 0) {
        w_t <- ifelse(W[, t] == 1, 1/p_est[, t], 0)
        w_tk <- ifelse(W[, t + k] == 1, 1/p_est[, t + k], 0)

        w_t <- pmin(pmax(w_t, 1/20), 20)
        w_tk <- pmin(pmax(w_tk, 1/20), 20)

        Sigma <- Sigma + (w_tk * Y_obs[, t + k]) %*% t(w_t * Y_obs[, t])
        count <- count + 1
      }
    }

    if (count > 0) Sigma / count else matrix(0, p, p)
  }

  # 构建L矩阵
  L <- matrix(0, p, p)
  for (k in 1:k0) {
    Sigma_k <- compute_weighted_cov(k)
    L <- L + Sigma_k %*% t(Sigma_k)
  }

  # 特征值分解
  eigen_result <- eigen(L)

  # 初始因子载荷
  Q <- eigen_result$vectors[, 1:r]

  # 初始因子：加权最小二乘
  F_mat <- matrix(0, r, n)
  for (t in 1:n) {
    obs_idx <- which(W[, t] == 1)
    if (length(obs_idx) >= r) {
      Q_obs <- Q[obs_idx, , drop = FALSE]
      y_obs <- Y_obs[obs_idx, t]
      weights <- 1 / p_est[obs_idx, t]
      weights <- pmin(pmax(weights, 1/20), 20)

      W_diag <- diag(weights)

      if (rcond(t(Q_obs) %*% W_diag %*% Q_obs) > 1e-10) {
        F_mat[, t] <- solve(t(Q_obs) %*% W_diag %*% Q_obs) %*% t(Q_obs) %*% W_diag %*% y_obs
      } else {
        F_mat[, t] <- ginv(t(Q_obs) %*% W_diag %*% Q_obs) %*% t(Q_obs) %*% W_diag %*% y_obs
      }
    }
  }

  # 迭代更新
  Theta_hat <- Q %*% F_mat

  for (iter in 1:max_iter) {
    Theta_old <- Theta_hat

    # 更新Q：只使用观测数据
    Q_new <- matrix(0, p, r)
    for (i in 1:p) {
      obs_idx <- which(W[i, ] == 1)
      if (length(obs_idx) >= r) {
        F_obs <- F_mat[, obs_idx, drop = FALSE]
        y_obs <- Y_obs[i, obs_idx]
        weights <- 1 / p_est[i, obs_idx]
        weights <- pmin(pmax(weights, 1/20), 20)

        W_diag <- diag(weights)

        if (rcond(F_obs %*% W_diag %*% t(F_obs)) > 1e-10) {
          Q_new[i, ] <- solve(F_obs %*% W_diag %*% t(F_obs)) %*% F_obs %*% W_diag %*% y_obs
        } else {
          Q_new[i, ] <- MASS::ginv(F_obs %*% W_diag %*% t(F_obs)) %*% F_obs %*% W_diag %*% y_obs
        }
      } else {
        Q_new[i, ] <- Q[i, ]
      }
    }

    # 正交化
    qr_result <- qr(Q_new)
    Q <- qr.Q(qr_result)

    # 更新F
    F_new <- matrix(0, r, n)
    for (t in 1:n) {
      obs_idx <- which(W[, t] == 1)
      if (length(obs_idx) >= r) {
        Q_obs <- Q[obs_idx, , drop = FALSE]
y_obs <- Y_obs[obs_idx, t]
weights <- 1 / p_est[obs_idx, t]
weights <- pmin(pmax(weights, 1/20), 20)

W_diag <- diag(weights)

if (rcond(t(Q_obs) %*% W_diag %*% Q_obs) > 1e-10) {
  F_new[, t] <- solve(t(Q_obs) %*% W_diag %*% Q_obs) %*% t(Q_obs) %*% W_diag %*% y_obs
} else {
  F_new[, t] <- MASS::ginv(t(Q_obs) %*% W_diag %*% Q_obs) %*% t(Q_obs) %*% W_diag %*% y_obs
}
      }
    }

    F_mat <- F_new
    Theta_hat <- Q %*% F_mat

    # 检查收敛
    delta <- norm(Theta_hat - Theta_old, "F") / (norm(Theta_old, "F") + 1e-10)
    if (delta < tol) break
  }

  return(list(
    Theta_hat = Theta_hat,
    Q = Q,
    F = F_mat,
    iterations = iter
  ))
}
