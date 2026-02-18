# =============================================================================
# var.R - VAR(1) Model with Elastic Net
# =============================================================================
# Model: Y_t = c + A × Y_{t-1} + ε
# Uses glmnet for regularization
# Tunable: alpha (0=ridge, 0.5=elastic, 1=lasso)
# Lambda: auto-selected by cv.glmnet
# =============================================================================

library(glmnet)

#' Fit VAR(1) with elastic net
#' @param Y Matrix (n_days x n_bins), pre-smoothed
#' @param alpha Mixing parameter: 0=ridge, 1=lasso
#' @return List: beta_matrix, intercept, alpha, lambda
fit_var <- function(Y, alpha = 0) {
  
  stopifnot(is.matrix(Y))
  n <- nrow(Y)
  p <- ncol(Y)
  
  if (n < 3) stop("Need at least 3 days")
  
  X <- Y[1:(n-1), , drop = FALSE]
  Ylag <- Y[2:n, , drop = FALSE]
  
  beta_matrix <- matrix(0, p, p)
  intercept <- numeric(p)
  lambda_used <- numeric(p)
  
  for (i in 1:p) {
    y_i <- Ylag[, i]
    
    # CV to find best lambda
    cv_fit <- tryCatch(
      cv.glmnet(X, y_i, alpha = alpha, nfolds = min(5, nrow(X) - 1)),
      error = function(e) NULL
    )
    
    if (is.null(cv_fit)) {
      # Fallback to simple OLS
      fit_lm <- lm(y_i ~ X)
      intercept[i] <- coef(fit_lm)[1]
      beta_matrix[i, ] <- coef(fit_lm)[-1]
      lambda_used[i] <- 0
    } else {
      fit <- glmnet(X, y_i, alpha = alpha, lambda = cv_fit$lambda.min)
      intercept[i] <- as.numeric(coef(fit)[1])
      beta_matrix[i, ] <- as.numeric(coef(fit)[-1])
      lambda_used[i] <- cv_fit$lambda.min
    }
  }
  
  list(
    beta_matrix = beta_matrix,
    intercept = intercept,
    alpha = alpha,
    lambda = mean(lambda_used),
    n_train = n - 1,
    n_bins = p
  )
}

#' Predict next day
predict_var <- function(model, x_today) {
  as.vector(model$intercept + model$beta_matrix %*% x_today)
}

#' Fit and predict in one call
fit_predict_var <- function(Y_train, x_today, alpha = 0) {
  model <- fit_var(Y_train, alpha)
  predict_var(model, x_today)
}