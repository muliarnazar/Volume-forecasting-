# Core FOFR fitting function (keep as is)
fit_fofr_model <- function(day_mat,
                          nbasis_x = 10,
                          norder = 6,
                          lambda_x = 1e-4,
                          nbasis_beta = 20,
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
  
  # 3. Set up β-basis
  beta_basis <- create.bspline.basis(rng, nbasis_beta, norder)
  b0_par <- fdPar(beta_basis, int2Lfd(2), 1e-8)
  zero_coef <- matrix(0, nbasis_beta, nbasis_beta)
  bsurf <- bifd(zero_coef, beta_basis, beta_basis)
  b1_par <- bifdPar(bsurf, 2, 2, lambda_beta, lambda_beta)
  
  # 4. Fit functional linear model
  fit <- linmod(X_fd, Y_fd, list(b0_par, b1_par))
  
  # 5. Extract and return model components
  beta0_fd <- fit$beta0estfd
  beta1_bifd <- fit$beta1estbifd
  
  list(
    beta0_fd = beta0_fd,
    beta1_bifd = beta1_bifd,
    beta_matrix = eval.bifd(bins, bins, beta1_bifd),
    basis_x = basis_x,
    bins = bins,
    lambda_x = lambda_x,
    norder = norder
  )
}

# Forecast function (unchanged)
forecast_fofr <- function(model, x_data) {
  # Convert input to functional data if needed
  if (is.matrix(x_data)) {
    x_fd <- smooth.basis(model$bins, t(x_data),
                        fdPar(model$basis_x, int2Lfd(2), model$lambda_x))$fd
  } else if (inherits(x_data, "fd")) {
    x_fd <- x_data
  } else {
    stop("x_data must be a matrix or functional data object")
  }
  
  β0vec <- as.vector(eval.fd(model$bins, model$beta0_fd))
  Δs <- 1
  
  pred_fun <- function(x_fd_i) {
    x_vec <- as.vector(eval.fd(model$bins, x_fd_i))
    β0vec + (model$beta_matrix %*% x_vec) * Δs
  }
  
  n_rep <- dim(x_fd$coefs)[2]
  if (n_rep > 1) {
    Y_pred <- sapply(1:n_rep, function(i) pred_fun(x_fd[i]))
  } else {
    Y_pred <- pred_fun(x_fd)
  }
  
  t(Y_pred)
}

evaluate_fofr_params <- function(train_mat, test_mat, 
                                nbasis_x, norder, lambda_x, 
                                nbasis_beta, lambda_beta) {
  
  bins <- 1:15
  
  # Fit model on training data
  model <- fit_fofr_model(
    day_mat = train_mat,
    nbasis_x = nbasis_x,
    norder = norder,
    lambda_x = lambda_x,
    nbasis_beta = nbasis_beta,
    lambda_beta = lambda_beta
  )
  
  # Evaluate on test data
  n_test <- nrow(test_mat)
  ITSE_list <- numeric(n_test - 1)
  R2_list <- numeric(n_test - 1)
  
  for (i in 1:(n_test - 1)) {
    # Use day i to predict day i+1
    x_test <- test_mat[i, , drop = FALSE]
    y_true <- test_mat[i + 1, ]
    
    # Forecast
    y_pred <- as.vector(forecast_fofr(model, x_test))
    
    # Calculate ITSE
    squared_errors <- (y_true - y_pred)^2
    delta_t <- 0.5  # 30-minute bins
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
  
  # Return both median ITSE and median R²
  list(
    median_ITSE = median(ITSE_list, na.rm = TRUE),
    median_R2 =median(R2_list, na.rm = TRUE)
  )
}


# Grid search with train/test split
# Grid search with train/test split
tune_fofr_grid <- function(day_mat,
                          train_prop = 0.8,
                          nbasis_x_grid = c(10, 15, 20, 25),
                          lambda_x_grid = 10^c(-4, -3, -2, -1),
                          nbasis_beta_grid = c(10, 15, 20, 25),
                          lambda_beta_grid = 10^c(-4, -3, -2, -1),
                          norder = 6,
                          verbose = TRUE) {
  
  stopifnot(is.matrix(day_mat), ncol(day_mat) == 15)
  
  # Split data
  n_days <- nrow(day_mat)
  n_train <- floor(train_prop * n_days)
  train_mat <- day_mat[1:n_train, ]
  test_mat <- day_mat[(n_train + 1):n_days, ]
  
  # Check we have enough test data
  if (nrow(test_mat) < 2) {
    stop("Not enough test data for evaluation")
  }
  
  # Create parameter grid
  grid <- expand.grid(
    nbasis_x = nbasis_x_grid,
    lambda_x = lambda_x_grid,
    nbasis_beta = nbasis_beta_grid,
    lambda_beta = lambda_beta_grid,
    KEEP.OUT.ATTRS = FALSE
  )
  
  # Evaluate each parameter combination
  results <- purrr::pmap_dfr(grid, function(nbasis_x, lambda_x, nbasis_beta, lambda_beta) {
    eval_result <- tryCatch({
      evaluate_fofr_params(
        train_mat, test_mat,
        nbasis_x, norder, lambda_x,
        nbasis_beta, lambda_beta
      )
    }, error = function(e) list(median_ITSE = NA_real_, median_R2 = NA_real_))
    
    if (verbose && !is.na(eval_result$median_R2)) {
      message(sprintf("nbasis_x=%2d, lambda_x=%.0e, nbasis_beta=%2d, lambda_beta=%.0e → R²=%.4f, ITSE=%.4f",
                      nbasis_x, lambda_x, nbasis_beta, lambda_beta, 
                      eval_result$median_R2, eval_result$median_ITSE))
    }
    
    tibble(
      nbasis_x = nbasis_x,
      lambda_x = lambda_x,
      nbasis_beta = nbasis_beta,
      lambda_beta = lambda_beta,
      median_ITSE = eval_result$median_ITSE,
      median_R2 = eval_result$median_R2
    )
  })
  
  # Select best parameters (maximum R²)
  best <- results %>%
    filter(!is.na(median_R2)) %>%
    arrange(desc(median_R2)) %>%  # This sorts descending (highest R² first)
    slice(1)
  
  if (nrow(best) == 0) {
    stop("No parameter combination produced valid results")
  }
  
  best
}


# Main function that combines everything
fit_fofr_fRegress <- function(day_mat,
                             train_prop =0.8,
                             nbasis_x = NULL,
                             norder = 6,
                             lambda_x = NULL,
                             nbasis_beta = NULL,
                             lambda_beta = NULL,
                             auto_tune = TRUE,
                             verbose = FALSE) {
  
  bins <- 1:15
  
  # Split data first
  n_days <- nrow(day_mat)
  n_train <- floor(train_prop * n_days)
  train_mat <- day_mat[1:n_train, ]
  test_mat <- day_mat[(n_train + 1):n_days, ]
  
  if (auto_tune) {
    # Run grid search to find best parameters
    best_params <- tune_fofr_grid(
      day_mat = day_mat,
      train_prop = train_prop,
      norder = norder,
      verbose = verbose
    )
    
    # Use best parameters
    nbasis_x <- best_params$nbasis_x
    lambda_x <- best_params$lambda_x
    nbasis_beta <- best_params$nbasis_beta
    lambda_beta <- best_params$lambda_beta
    median_ITSE <- best_params$median_ITSE
    median_R2 <- best_params$median_R2
  } else {
    # Manual parameters - still calculate out-of-sample metrics
    eval_result <- evaluate_fofr_params(
      train_mat, test_mat,
      nbasis_x, norder, lambda_x,
      nbasis_beta, lambda_beta
    )
    median_ITSE <- eval_result$median_ITSE
    median_R2 <- eval_result$median_R2
  }
  
  # Fit final model on TRAINING data only
  final_model <- fit_fofr_model(
    day_mat = train_mat,
    nbasis_x = nbasis_x,
    norder = norder,
    lambda_x = lambda_x,
    nbasis_beta = nbasis_beta,
    lambda_beta = lambda_beta
  )
  
  # Format beta matrix for display
  Bmat <- final_model$beta_matrix
  dimnames(Bmat) <- list(
    u = format(seq(9, 16, by = 0.5), nsmall = 2),
    s = format(seq(9, 16, by = 0.5), nsmall = 2)
  )
  
  list(
    method = "fRegress",
    beta0_fd = final_model$beta0_fd,
    beta1_bifd = final_model$beta1_bifd,
    beta_matrix = Bmat,
    median_ITSE = median_ITSE,
    median_R2 = median_R2,
    nbasis_x = nbasis_x,
    lambda_x = lambda_x,
    nbasis_beta = nbasis_beta,
    lambda_beta = lambda_beta,
    train_prop = train_prop,
    n_train = n_train,
    n_test = nrow(test_mat)
  )
}