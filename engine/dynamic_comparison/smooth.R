# =============================================================================
# smooth.R - Unified Data Smoothing
# =============================================================================

library(fda)

#' Smooth daily volume matrix using B-splines
#' @param day_mat Matrix (n_days x n_bins)
#' @param nbasis Number of basis functions (default: 20)
#' @param norder Spline order (default: 6)
#' @param lambda Roughness penalty (default: 1e-2)
#' @return List with smoothed_mat, fd_obj, params
smooth_data <- function(day_mat, nbasis = 20, norder = 6, lambda = 1e-2) {
  
  stopifnot(is.matrix(day_mat))
  
  # Remove days with NA
  day_mat <- day_mat[complete.cases(day_mat), , drop = FALSE]
  n_days <- nrow(day_mat)
  n_bins <- ncol(day_mat)
  
  stopifnot(n_days >= 2, n_bins >= 4)
  
  # Adjust nbasis if needed
  if (nbasis > n_bins - 2) nbasis <- n_bins - 2
  if (norder > nbasis) norder <- nbasis - 1
  
  # Create basis and smooth
  u_grid <- seq(0, 1, length.out = n_bins)
  basis <- create.bspline.basis(c(0, 1), nbasis, norder)
  fd_par <- fdPar(basis, int2Lfd(2), lambda)
  
  smooth_result <- smooth.basis(u_grid, t(day_mat), fd_par)
  smoothed_mat <- t(eval.fd(u_grid, smooth_result$fd))
  
  list(
    smoothed_mat = smoothed_mat,
    fd_obj = smooth_result$fd,
    params = list(nbasis = nbasis, norder = norder, lambda = lambda)
  )
}