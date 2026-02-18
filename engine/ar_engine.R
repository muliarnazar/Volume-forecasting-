ar1_bin_fit_predict <- function(day_mat, train_prop = 0.8, ridge = 0) {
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

  # Per-bin AR(1)
  xbar <- colMeans(Xtr); ybar <- colMeans(Ytr)
  xc <- sweep(Xtr, 2, xbar, "-")
  yc <- sweep(Ytr, 2, ybar, "-")
  Sxx <- colSums(xc^2) + ridge
  Sxy <- colSums(xc * yc)
  phi <- ifelse(Sxx > 0, Sxy / Sxx, 0)
  cvec <- ybar - phi * xbar

  # Predict OOS per bin
  Yhat <- sweep(Xte, 2, phi, "*")
  Yhat <- sweep(Yhat, 2, cvec, "+")

  # Pretty diagonal beta with phi
  B <- diag(phi, p, p)
  bin_labels <- sprintf("%.2f", seq(9, 16, length.out = p))
  dimnames(B) <- list(u = paste0("u=", bin_labels),
                      s = paste0("s=", bin_labels))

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
    method        = "AR(1) per bin",
    beta_matrix   = B,
    intercept     = cvec,
    Y_pred_test   = Yhat,
    Y_test        = Yte,
    median_ITSE   = median_ITSE,
    median_R2     = median_R2,
    itse_by_day   = ITSE_list,
    r2_by_day     = R2_list,
    n_train       = P_tr,
    n_test        = P - P_tr,
    train_prop    = train_prop,
    phi           = phi
  )
}
