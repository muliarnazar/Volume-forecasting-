# FPCA functions
run_fpca_refund <- function(fd_obj, grid, pve = 0.95) {
  Ymat <- t(eval.fd(grid, fd_obj))
  result <- refund::fpca.sc(Y = Ymat, argvals = grid, pve = pve, var = TRUE)
  result$varprop <- result$evalues / sum(result$evalues)
  result$varprop <- result$evalues / sum(result$evalues)
  return(result)
}