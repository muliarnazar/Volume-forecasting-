# Smoothing functions
smooth_volume_fd_bs <- function(vol_mat, nBasis = floor(ncol(vol_mat) / 2), nOrder = 6, lambda = 1e-4) {
  B <- ncol(vol_mat)
  u_grid <- seq(0, 1, length.out = B)
  basis <- create.bspline.basis(rangeval = c(0, 1), nbasis = nBasis, norder = nOrder)
  
  Lfd_obj <- int2Lfd(2)
  fd_par <- fdPar(basis, Lfd_obj, lambda)
  
  clean_data <- t(vol_mat)
  clean_data[!is.finite(clean_data)] <- median(clean_data, na.rm = TRUE)
  
  sm <- smooth.basis(argvals = u_grid, y = clean_data, fdParobj = fd_par)
  attr(sm$fd, "n_bins") <- B
  sm$fd
}

# Smoothing before FPCA - auto
smooth_volume_fd_gcv <- function(vol_mat, nOrder = 6) {
  B <- ncol(vol_mat)
  u_grid <- seq(0, 1, length.out = B)
  clean_data <- t(vol_mat)
  
  nBasis_grid <- seq(max(4, floor(B/4)), min(B-1, 20), by = 2)
  lambda_grid <- 10^seq(-8, 0, by = 0.5)
  
  # Find best parameters
  best_gcv <- Inf
  best_params <- list(nBasis = nBasis_grid[1], lambda = lambda_grid[1])
  
  for(nB in nBasis_grid) {
    basis <- create.bspline.basis(c(0, 1), nB, min(nOrder, nB))
    for(lam in lambda_grid) {
      Lfd_obj <- int2Lfd(2)
      sm <- smooth.basis(u_grid, clean_data, fdPar(basis, Lfd_obj, lam))
      gcv <- mean(sm$gcv)
      if(gcv < best_gcv) {
        best_gcv <- gcv
        best_params <- list(nBasis = nB, lambda = lam, fd = sm$fd)
      }
    }
  }
  
  fd <- best_params$fd
  attr(fd, "n_bins") <- B
  attr(fd, "opt_nBasis") <- best_params$nBasis
  attr(fd, "opt_lambda") <- best_params$lambda
  attr(fd, "opt_gcv") <- best_gcv
  
  return(fd)
}