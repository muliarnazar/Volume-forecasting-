# =============================================================================
# ar.R - AR(1) Per-Bin Model
# =============================================================================
# Model: Y_t(bin_j) = c_j + φ_j × Y_{t-1}(bin_j) + ε_j
# No tuning needed - simple univariate regression per bin
# =============================================================================

#' Fit AR(1) model for each bin
#' @param Y Matrix (n_days x n_bins), pre-smoothed
#' @return List: phi, intercept, beta_matrix
fit_ar <- function(Y) {
  
  stopifnot(is.matrix(Y))
  n <- nrow(Y)
  p <- ncol(Y)
  
  if (n < 3) stop("Need at least 3 days")
  
  X <- Y[1:(n-1), , drop = FALSE]
  Ylag <- Y[2:n, , drop = FALSE]
  
  phi <- numeric(p)
  intercept <- numeric(p)
  
  for (j in 1:p) {
    x <- X[, j]
    y <- Ylag[, j]
    
    xbar <- mean(x)
    ybar <- mean(y)
    
    Sxx <- sum((x - xbar)^2)
    Sxy <- sum((x - xbar) * (y - ybar))
    
    phi[j] <- if (Sxx > 1e-10) Sxy / Sxx else 0
    intercept[j] <- ybar - phi[j] * xbar
  }
  
  list(
    phi = phi,
    intercept = intercept,
    beta_matrix = diag(phi),
    n_train = n - 1,
    n_bins = p
  )
}

#' Predict next day
#' @param model Fitted AR model
#' @param x_today Vector (length n_bins)
#' @return Predicted vector
predict_ar <- function(model, x_today) {
  as.vector(model$intercept + model$phi * x_today)
}

#' Fit and predict in one call
fit_predict_ar <- function(Y_train, x_today) {
  model <- fit_ar(Y_train)
  predict_ar(model, x_today)
}