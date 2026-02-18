# =============================================================================
# fofr.R - Function-on-Function Regression (15 bins)
# =============================================================================

library(fda)

#' Fit FOFR model
#' @param day_mat Matrix (n_days x 15 bins)
#' @param nbasis_x Basis functions for X smoothing
#' @param norder Spline order
#' @param lambda_x Roughness penalty for X
#' @param nbasis_beta Basis functions for beta surface
#' @param lambda_beta Roughness penalty for beta
fit_fofr_model <- function(day_mat,
                           nbasis_x = 10,
                           norder = 6,
                           lambda_x = 1e-4,
                           nbasis_beta = 15,
                           lambda_beta = 1e-2) {
  
  stopifnot(is.matrix(day_mat), ncol(day_mat) == 15)
  bins <- 1:15
  rng <- c(1, 15)
  
  # 1. Smooth daily observations
  basis_x <- create.bspline.basis(rng, nbasis_x, norder)
  fd_par_x <- fdPar(basis_x, int2Lfd(2), lambda_x)
  smooth_result <- smooth.basis(bins, t(day_mat), fd_par_x)
  
  if (!inherits(smooth_result$fd, "fd")) {
    stop("Smoothing failed to produce valid functional data object")
  }
  
  fd_all <- smooth_result$fd
  n_day <- nrow(day_mat)
  Y_fd <- fd_all[2:n_day]
  X_fd <- fd_all[1:(n_day - 1)]
  
  # 2. Set up beta-basis
  beta_basis <- create.bspline.basis(rng, nbasis_beta, norder)
  b0_par <- fdPar(beta_basis, int2Lfd(2), 1e-8)
  zero_coef <- matrix(0, nbasis_beta, nbasis_beta)
  bsurf <- bifd(zero_coef, beta_basis, beta_basis)
  b1_par <- bifdPar(bsurf, 2, 2, lambda_beta, lambda_beta)
  
  # 3. Fit functional linear model
  fit <- linmod(X_fd, Y_fd, list(b0_par, b1_par))
  
  # 4. Extract and return model components
  list(
    beta0_fd = fit$beta0estfd,
    beta1_bifd = fit$beta1estbifd,
    beta_matrix = eval.bifd(bins, bins, fit$beta1estbifd),
    basis_x = basis_x,
    bins = bins,
    lambda_x = lambda_x,
    norder = norder
  )
}

#' Forecast one step ahead
#' @param model Fitted FOFR model
#' @param x_today Vector of 15 values (today's data)
forecast_fofr <- function(model, x_today) {
  
  bins <- model$bins
  
  if (is.matrix(x_today)) {
    stopifnot(ncol(x_today) == 15)
    x_fd <- smooth.basis(bins, t(x_today),
                         fdPar(model$basis_x, int2Lfd(2), model$lambda_x))$fd
  } else {
    stopifnot(length(x_today) == 15)
    x_today_mat <- matrix(x_today, nrow = 15, ncol = 1)
    x_fd <- smooth.basis(bins, x_today_mat,
                         fdPar(model$basis_x, int2Lfd(2), model$lambda_x))$fd
  }
  
  beta0_vec <- as.vector(eval.fd(bins, model$beta0_fd))
  x_vec <- as.vector(eval.fd(bins, x_fd))
  
  as.vector(beta0_vec + model$beta_matrix %*% x_vec)
}

#' Fit and predict in one call (for rolling comparison)
#' @param Y_train Training matrix (n_days x 15)
#' @param x_today Vector of 15 values
#' @param nbasis_beta Basis for beta surface
#' @param lambda_beta Roughness penalty
fit_predict_fofr <- function(Y_train, x_today, nbasis_beta = 20, lambda_beta = 1e-2) {
  
  model <- fit_fofr_model(
    day_mat = Y_train,
    nbasis_beta = nbasis_beta,
    lambda_beta = lambda_beta
  )
  
  forecast_fofr(model, x_today)
}