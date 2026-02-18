# Core FPCR fitting function
fit_fpcr_model <- function(fpca_obj, pve = 0.90, lag = 1, ridge = 0) {
  
  mu <- fpca_obj$mu
  phi <- fpca_obj$efunctions
  scores <- fpca_obj$scores
  varprop <- fpca_obj$varprop
  
  cumvar <- cumsum(varprop)
  K <- which(cumvar >= pve)[1]
  if (is.na(K)) K <- ncol(phi)
  
  phiK <- phi[, 1:K, drop = FALSE]
  scoresK <- scores[, 1:K, drop = FALSE]
  
  Fmat <- sweep(scoresK %*% t(phiK), 2, mu, FUN = "+")
  
  n_day <- nrow(Fmat)
  if (n_day <= lag)
    stop("Need at least lag+1 days of data")
  
  Y <- Fmat[(lag + 1):n_day, , drop = FALSE]
  X <- Fmat[1:(n_day - lag), , drop = FALSE]
  
  # Multivariate ridge/OLS
  XtX <- crossprod(X)
  if (ridge > 0) XtX <- XtX + ridge * diag(ncol(X))
  Bhat <- solve(XtX, crossprod(X, Y))
  
  dimnames(Bhat) <- list(
    u = format(seq(9, 16, by = 0.5), nsmall = 2),
    s = format(seq(9, 16, by = 0.5), nsmall = 2)
  )
  
  list(
    beta_matrix = Bhat,
    K_used = K,
    pve_target = pve,
    ridge = ridge,
    mu = mu,
    phi_K = phiK
  )
}

# Forecast function for FPCR
forecast_fpcr <- function(model, x_data, fpca_full) {
  # x_data is a row vector (1 day of data)
  # Project onto principal components
  x_centered <- x_data - fpca_full$mu
  scores_x <- x_centered %*% model$phi_K
  
  # Reconstruct and predict
  x_reconstructed <- sweep(scores_x %*% t(model$phi_K), 2, fpca_full$mu, FUN = "+")
  y_pred <- x_reconstructed %*% model$beta_matrix
  
  as.vector(y_pred)
}

# Evaluate FPCR parameters on train/test split
evaluate_fpcr_params <- function(day_mat, train_prop, pve, ridge) {
  
  n_days <- nrow(day_mat)
  n_train <- floor(train_prop * n_days)
  
  # Run FPCA on training data only
  train_mat <- day_mat[1:n_train, ]
  fd_train <- smooth_volume_fd_bs(train_mat, nBasis = 10, nOrder = 6, lambda = 1e-4)
  grid <- seq(0, 1, length.out = 15)
  fpca_train <- run_fpca_refund(fd_train, grid, pve = 0.99)  # Use high PVE for FPCA
  
  # Fit FPCR model on training data
  model <- fit_fpcr_model(fpca_train, pve = pve, lag = 1, ridge = ridge)
  
  # Evaluate on test data
  test_mat <- day_mat[(n_train + 1):n_days, ]
  n_test <- nrow(test_mat)
  
  ITSE_list <- numeric(n_test - 1)
  R2_list <- numeric(n_test - 1)
  
  for (i in 1:(n_test - 1)) {
    x_test <- test_mat[i, ]
    y_true <- test_mat[i + 1, ]
    
    # Forecast
    y_pred <- forecast_fpcr(model, x_test, fpca_train)
    
    # Calculate ITSE
    squared_errors <- (y_true - y_pred)^2
    delta_t <- 0.5
    ITSE_list[i] <- sum(squared_errors) * delta_t
    
    # Calculate R²
    df <- tibble(
      truth = y_true,
      estimate = y_pred
    )

    R2_list[i] <- tryCatch(
        yardstick::rsq(df, truth = truth, estimate = estimate)[[".estimate"]],
        error = function(e) NA_real_
    )
  }
  
  list(
    median_ITSE = median(ITSE_list, na.rm = TRUE),
    median_R2 = median(R2_list, na.rm = TRUE)
  )
}

# Grid search for FPCR
tune_fpcr_grid <- function(day_mat,
                          train_prop = 0.8,
                          pve_grid = seq(0.7, 0.99, by = 0.05),
                          ridge_grid = c(0, 1e-6, 1e-4, 1e-2),
                          verbose = TRUE) {
  
  grid <- expand.grid(
    pve = pve_grid,
    ridge = ridge_grid,
    KEEP.OUT.ATTRS = FALSE
  )
  
  results <- purrr::pmap_dfr(grid, function(pve, ridge) {
    eval_result <- tryCatch({
      evaluate_fpcr_params(day_mat, train_prop, pve, ridge)
    }, error = function(e) list(median_ITSE = NA_real_, median_R2 = NA_real_))
    
    if (verbose && !is.na(eval_result$median_ITSE)) {
      message(sprintf("pve=%.2f, ridge=%.0e → ITSE=%.4f, R²=%.4f",
                      pve, ridge, eval_result$median_ITSE, eval_result$median_R2))
    }
    
    tibble(
      pve = pve,
      ridge = ridge,
      median_ITSE = eval_result$median_ITSE,
      median_R2 = eval_result$median_R2
    )
  })
  
  # Select best parameters (minimum ITSE)
  best <- results %>%
    filter(!is.na(median_ITSE)) %>%
    arrange(median_ITSE) %>%
    slice(1)
  
  if (nrow(best) == 0) {
    stop("No parameter combination produced valid results")
  }
  
  best
}

# Main wrapper function with train/test split
fit_fpcr_bins <- function(fpca_obj,
                         day_mat = NULL,
                         train_prop = 0.8,
                         pve = 0.90,
                         lag = 1,
                         ridge = 0,
                         auto_tune = FALSE,
                         verbose = FALSE) {
  
  if (auto_tune && !is.null(day_mat)) {
    # Run optimization
    best_params <- tune_fpcr_grid(
      day_mat = day_mat,
      train_prop = train_prop,
      verbose = verbose
    )
    
    pve <- best_params$pve
    ridge <- best_params$ridge
    median_ITSE <- best_params$median_ITSE
    median_R2 <- best_params$median_R2
    
    # Refit on training data only with best parameters
    n_train <- floor(train_prop * nrow(day_mat))
    train_mat <- day_mat[1:n_train, ]
    fd_train <- smooth_volume_fd_bs(train_mat, nBasis = 10, nOrder = 6, lambda = 1e-4)
    grid <- seq(0, 1, length.out = 15)
    fpca_train <- run_fpca_refund(fd_train, grid, pve = 0.99)
    
    model <- fit_fpcr_model(fpca_train, pve = pve, lag = lag, ridge = ridge)
    
    # Add performance metrics
    model$median_ITSE <- median_ITSE
    model$median_R2 <- median_R2
    model$train_prop <- train_prop
    model$n_train <- n_train
    model$n_test <- nrow(day_mat) - n_train
    
  } else {
    # Standard fitting without optimization
    model <- fit_fpcr_model(fpca_obj, pve = pve, lag = lag, ridge = ridge)
    
    # Calculate in-sample R² for display
    mu <- fpca_obj$mu
    phi <- fpca_obj$efunctions
    scores <- fpca_obj$scores
    varprop <- fpca_obj$varprop
    
    cumvar <- cumsum(varprop)
    K <- which(cumvar >= pve)[1]
    if (is.na(K)) K <- ncol(phi)
    
    phiK <- phi[, 1:K, drop = FALSE]
    scoresK <- scores[, 1:K, drop = FALSE]
    Fmat <- sweep(scoresK %*% t(phiK), 2, mu, FUN = "+")
    
    n_day <- nrow(Fmat)
    Y <- Fmat[(lag + 1):n_day, , drop = FALSE]
    X <- Fmat[1:(n_day - lag), , drop = FALSE]
    
    Yhat <- X %*% model$beta_matrix
    RSS <- colSums((Y - Yhat)^2)
    TSS <- colSums((Y - colMeans(Y))^2)
    R2_u <- 1 - RSS / TSS
    R2 <- mean(R2_u, na.rm = TRUE)
    
    model$R2_bins <- R2_u
    model$R2_mean <- R2
  }
  
  model
}

# Update optimize_fpcr_bins to use new logic
optimize_fpcr_bins <- function(fpca_obj, day_mat = NULL, train_prop = 0.8) {
  if (is.null(day_mat)) {
    # Fallback to old method if no day_mat provided
    grid <- expand.grid(
      pve = seq(0.7, 0.99, by = 0.05),
      ridge = c(0, 1e-6, 1e-4, 1e-2)
    )
    
    results <- mapply(function(pve, ridge) {
      tryCatch({
        res <- fit_fpcr_bins(fpca_obj, pve = pve, ridge = ridge)
        res$R2_mean
      }, error = function(e) 0)
    }, grid$pve, grid$ridge)
    
    best_idx <- which.max(results)
    list(pve = grid$pve[best_idx], ridge = grid$ridge[best_idx], R2 = results[best_idx])
  } else {
    # Use new train/test split method
    best <- tune_fpcr_grid(day_mat, train_prop, verbose = FALSE)
    list(pve = best$pve, ridge = best$ridge, 
         ITSE = best$median_ITSE, R2 = best$median_R2)
  }
}