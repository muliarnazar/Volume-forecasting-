# Deseasoning functions
deseason_static <- function(vol_mat, scale = TRUE, use.median = FALSE) {
  stopifnot(is.matrix(vol_mat))
  mu_vec <- if (use.median) apply(vol_mat, 2, median, na.rm = TRUE) else colMeans(vol_mat, na.rm = TRUE)
  resid_mat <- if (scale) sweep(vol_mat, 2, mu_vec, "/") else sweep(vol_mat, 2, mu_vec, "-")
  list(residuals = resid_mat, mu = mu_vec)
}

deseason_rolling <- function(vol_mat, win = 60, scale = TRUE) {
  stopifnot(is.matrix(vol_mat))
  nD <- nrow(vol_mat)
  nBin <- ncol(vol_mat)
  
  resid_mat <- matrix(NA_real_, nD, nBin)
  mu_roll   <- matrix(NA_real_, nD, nBin)
  
  for (t in seq_len(nD)) {
    if (t > win) {
      mu_t <- colMeans(vol_mat[(t - win):(t - 1), , drop = FALSE], na.rm = TRUE)
      mu_roll[t, ] <- mu_t
      resid_mat[t, ] <- if (scale) vol_mat[t, ] / mu_t else vol_mat[t, ] - mu_t
    }
  }
  
  list(residuals = resid_mat, mu_roll = mu_roll, window = win)
}