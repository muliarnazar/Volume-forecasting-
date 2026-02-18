var1_fit_predict <- function(day_mat, train_prop = 0.8, ridge = 0) {
  stopifnot(is.matrix(day_mat))
  day_mat <- day_mat[stats::complete.cases(day_mat), , drop = FALSE]
  n <- nrow(day_mat); p <- ncol(day_mat)
  if (n < 3L) stop("Need ≥ 3 complete days")

  # Build lag-1 pairs, then split pairs
  X <- day_mat[1:(n - 1), , drop = FALSE]
  Y <- day_mat[2:n,       , drop = FALSE]
  P <- n - 1L
  P_tr <- max(1L, min(P - 1L, floor(train_prop * P)))
  idx_tr <- 1:P_tr
  idx_te <- (P_tr + 1L):P
  if (length(idx_te) < 1L) stop("No test pairs")

  Xtr <- X[idx_tr, , drop = FALSE];  Ytr <- Y[idx_tr, , drop = FALSE]
  Xte <- X[idx_te, , drop = FALSE];  Yte <- Y[idx_te, , drop = FALSE]

  # Center
  xbar <- colMeans(Xtr); ybar <- colMeans(Ytr)
  Xc <- sweep(Xtr, 2, xbar, "-")
  Yc <- sweep(Ytr, 2, ybar, "-")

  # Estimate A (QR or ridge)
  if (ridge > 0) {
    XtX <- crossprod(Xc) + diag(ridge, p)
    A <- solve(XtX, crossprod(Xc, Yc))
  } else {
    A <- qr.solve(Xc, Yc)
  }

  # Intercept & pretty beta
  cvec <- as.vector(ybar - t(A) %*% xbar)
  A_us <- t(A)
  bin_labels <- sprintf("%.2f", seq(9, 16, length.out = p))
  dimnames(A_us) <- list(u = paste0("u=", bin_labels),
                         s = paste0("s=", bin_labels))

  # Predict OOS
  Yhat <- sweep(Xte %*% A, 2, cvec, "+")

  # ----- FPCR-style metrics -----
  delta_t <- 0.5
  ITSE_list <- rowSums((Yte - Yhat)^2) * delta_t
  R2_list <- sapply(seq_len(nrow(Yte)), function(i) {
    df <- tibble(truth = as.numeric(Yte[i, ]),
                 estimate = as.numeric(Yhat[i, ]))
    yardstick::rsq(df, truth = truth, estimate = estimate)[[".estimate"]]
  })
  median_ITSE <- median(ITSE_list, na.rm = TRUE)
  median_R2   <- median(R2_list,   na.rm = TRUE)

  list(
    method        = "VAR(1)",
    beta_matrix   = A_us,
    intercept     = cvec,
    Y_pred_test   = Yhat,
    Y_test        = Yte,
    median_ITSE   = median_ITSE,
    median_R2     = median_R2,
    itse_by_day   = ITSE_list,
    r2_by_day     = R2_list,
    n_train       = P_tr,
    n_test        = P - P_tr,
    train_prop    = train_prop
  )
}
