# engine/multilag_fofr.R
# Multi-lag Functional-on-Functional Regression Implementation

library(fda)
library(yardstick)

# Main fitting function (unchanged, working correctly)
fit_multilag_fofr <- function(day_mat, lag = 2,
                              nbasis_x = 10, norder = 6, lambda_x = 1e-4,
                              nbasis_beta = 15, lambda_beta = 1e-2) {
  
  stopifnot(is.matrix(day_mat), ncol(day_mat) == 15)
  n_days <- nrow(day_mat)
  
  if (n_days <= 2*lag) stop("Need at least 2*lag+1 days")
  
  n_samples <- n_days - 2*lag + 1
  n_bins_stacked <- 15 * lag
  
  
  X_stacked <- matrix(NA, n_samples, n_bins_stacked)
  Y_stacked <- matrix(NA, n_samples, n_bins_stacked)
  
  for (i in 1:n_samples) {
    # Stack 'lag' input days
    X_days <- day_mat[i:(i+lag-1), ]
    X_stacked[i, ] <- as.vector(t(X_days))
    
    # Stack 'lag' output days  
    Y_days <- day_mat[(i+lag):(i+2*lag-1), ]
    Y_stacked[i, ] <- as.vector(t(Y_days))
  }
  
  # Smooth stacked data
  bins_stacked <- 1:n_bins_stacked
  rng <- c(1, n_bins_stacked)
  
  # Adjust basis size for stacked data - NO DOUBLE SCALING
  nbasis_x_stacked <- min(nbasis_x * lag, n_bins_stacked - 2)
  nbasis_beta_stacked <- min(nbasis_beta * lag, n_bins_stacked - 2)
  
  basis_x <- create.bspline.basis(rng, nbasis_x_stacked, norder)
  fd_par_x <- fdPar(basis_x, int2Lfd(2), lambda_x)
  
  X_smooth <- smooth.basis(bins_stacked, t(X_stacked), fd_par_x)$fd
  Y_smooth <- smooth.basis(bins_stacked, t(Y_stacked), fd_par_x)$fd
  
  # Set up beta basis for stacked FOFR
  beta_basis <- create.bspline.basis(rng, nbasis_beta_stacked, norder)
  b0_par <- fdPar(beta_basis, int2Lfd(2), 1e-8)
  zero_coef <- matrix(0, nbasis_beta_stacked, nbasis_beta_stacked)
  bsurf <- bifd(zero_coef, beta_basis, beta_basis)
  b1_par <- bifdPar(bsurf, 2, 2, lambda_beta, lambda_beta)
  
  # Fit linear model
  fit <- linmod(X_smooth, Y_smooth, list(b0_par, b1_par))
  
  # Extract beta matrix
  beta_matrix <- eval.bifd(bins_stacked, bins_stacked, fit$beta1estbifd)
  
  list(
    beta0_fd = fit$beta0estfd,
    beta1_bifd = fit$beta1estbifd,
    beta_matrix = beta_matrix,
    basis_x = basis_x,
    bins_stacked = bins_stacked,
    lambda_x = lambda_x,
    lambda_beta = lambda_beta,
    lag = lag,
    norder = norder,
    nbasis_x = nbasis_x,  # Store original value
    nbasis_beta = nbasis_beta,  # Store original value
    nbasis_x_stacked = nbasis_x_stacked,
    nbasis_beta_stacked = nbasis_beta_stacked
  )
}

# Forecast function (unchanged)
forecast_multilag <- function(model, x_days) {
  lag <- model$lag
  
  if (is.matrix(x_days) && nrow(x_days) != lag) {
    stop("Need exactly ", lag, " days of input data")
  }
  
  # Stack input days
  x_stacked <- as.vector(t(x_days))
  
  # Get beta coefficients
  β0vec <- as.vector(eval.fd(model$bins_stacked, model$beta0_fd))
  
  # Predict stacked output
  y_stacked <- β0vec + model$beta_matrix %*% x_stacked
  
  # Unstack to get separate days
  y_matrix <- matrix(y_stacked, nrow = lag, ncol = 15, byrow = TRUE)
  
  y_matrix
}

# CORRECTED tuning function - fixes double scaling bug
# CORRECTED tuning function - now also checks a specific parameter set
tune_multilag_params <- function(day_mat, lag = 2, verbose = FALSE, return_model = FALSE,
                                 check_params = list(nbasis_x = 20, lambda_x = 1e-2,
                                                     nbasis_beta = 20, lambda_beta = 1e-2)) {
  n <- nrow(day_mat)
  n_bins_stacked <- 15 * lag

  min_samples_needed <- 2 * lag + 5
  if (n < min_samples_needed) {
    stop("Need at least ", min_samples_needed, " days for lag=", lag)
  }

  # Base grid (per-day basis counts; fit() will scale by lag internally)
  grid <- expand.grid(
    nbasis_x   = c(10, 15, 20, 25),
    lambda_x   = 10^c(-4, -3, -2, -1),
    nbasis_beta= c(10, 15, 20, 25),
    lambda_beta= 10^c(-4, -3, -2, -1)
  )

  # Filter against stacked dimension
  grid <- grid[grid$nbasis_x * lag < n_bins_stacked - 1 &
                 grid$nbasis_beta * lag < n_bins_stacked - 1, ]

  # ---- Ensure the user-requested "check" parameters are in the grid ----
  if (!is.null(check_params)) {
    cp <- as.data.frame(check_params, stringsAsFactors = FALSE)
    names(cp) <- c("nbasis_x","lambda_x","nbasis_beta","lambda_beta")

    # If filtered out above, relax just for this row (we'll still guard in fit)
    need_to_add <- !any(
      grid$nbasis_x   == cp$nbasis_x &
      grid$lambda_x   == cp$lambda_x &
      grid$nbasis_beta== cp$nbasis_beta &
      grid$lambda_beta== cp$lambda_beta
    )

    if (need_to_add) {
      # Only add if it is feasibly within stacked dimension
      if (cp$nbasis_x * lag < n_bins_stacked - 1 &&
          cp$nbasis_beta * lag < n_bins_stacked - 1) {
        grid <- rbind(grid, cp)
      } else if (verbose) {
        message(sprintf(
          "Warning: check_params (Kx=%d,Kβ=%d) exceed stacked dimension (<= %d). Skipping inclusion.",
          cp$nbasis_x, cp$nbasis_beta, n_bins_stacked - 2))
      }
    }
  }
  # ----------------------------------------------------------------------

  if (nrow(grid) == 0) {
    grid <- data.frame(
      nbasis_x = min(8, floor((n_bins_stacked - 2) / lag)),
      lambda_x = 1e-3,
      nbasis_beta = min(10, floor((n_bins_stacked - 2) / lag)),
      lambda_beta = 1e-1
    )
  }

  best_r2 <- -Inf
  best_params <- NULL
  best_model <- NULL
  check_r2 <- NA_real_

  if (verbose) {
    cat("Tuning multi-lag FOFR with lag =", lag, "\n")
    cat("Testing", nrow(grid), "parameter combinations\n")
  }

  # Train/validation split
  n_train <- floor(0.75 * n)
  if (n_train <= 2 * lag + 2) stop("Not enough training data for validation with lag=", lag)

  # Helper to evaluate a parameter row; returns median validation R^2 (or NA)
  eval_params <- function(params) {
    out <- NA_real_
    model <- NULL
    try({
      model <- fit_multilag_fofr(
        day_mat[1:n_train, ],
        lag         = lag,
        nbasis_x    = params$nbasis_x,
        lambda_x    = params$lambda_x,
        nbasis_beta = params$nbasis_beta,
        lambda_beta = params$lambda_beta
      )
      test_r2 <- numeric()
      test_start <- n_train - lag + 1
      test_end   <- min(n - lag, n_train + 10)

      for (j in test_start:test_end) {
        if (j + lag - 1 > n - lag) break
        x_test <- day_mat[j:(j + lag - 1), ]
        y_pred <- forecast_multilag(model, x_test)
        y_true <- day_mat[j + lag, ]
        r2 <- yardstick::rsq_vec(y_true, y_pred[1, ])
        test_r2 <- c(test_r2, r2)
      }
      if (length(test_r2) > 0) out <- median(test_r2, na.rm = TRUE)
    }, silent = TRUE)
    list(r2 = out, model = model)
  }

  # Iterate grid
  for (i in 1:nrow(grid)) {
    params <- grid[i, ]
    res <- eval_params(params)

    if (verbose && !is.na(res$r2)) {
      message(sprintf("nbasis_x=%d, lambda_x=%.0e, nbasis_beta=%d, lambda_beta=%.0e → R²=%.4f",
                      params$nbasis_x, params$lambda_x,
                      params$nbasis_beta, params$lambda_beta, res$r2))
    }

    # Track special check_params result
    if (!is.null(check_params)) {
      if (params$nbasis_x   == check_params$nbasis_x &&
          params$lambda_x   == check_params$lambda_x &&
          params$nbasis_beta== check_params$nbasis_beta &&
          params$lambda_beta== check_params$lambda_beta) {
        check_r2 <- res$r2
      }
    }

    if (!is.na(res$r2) && res$r2 > best_r2) {
      best_r2    <- res$r2
      best_params <- list(
        nbasis_x    = params$nbasis_x,
        lambda_x    = params$lambda_x,
        nbasis_beta = params$nbasis_beta,
        lambda_beta = params$lambda_beta
      )
      best_model <- res$model
    }
  }

  if (is.null(best_params)) {
    warning("No valid parameters found, using fallback")
    best_params <- list(
      nbasis_x = 8, lambda_x = 1e-3,
      nbasis_beta = 10, lambda_beta = 1e-1
    )
  }

  if (verbose) {
    cat("\nBest parameters found:\n")
    cat("  nbasis_x:", best_params$nbasis_x, "\n")
    cat("  lambda_x:", best_params$lambda_x, "\n")
    cat("  nbasis_beta:", best_params$nbasis_beta, "\n")
    cat("  lambda_beta:", best_params$lambda_beta, "\n")
    cat("  Best median R²:", round(best_r2, 4), "\n")

    if (!is.null(check_params) && !is.na(check_r2)) {
      cat("\nRequested check (Kx=", check_params$nbasis_x,
          ", λx=", check_params$lambda_x,
          ", Kβ=", check_params$nbasis_beta,
          ", λβ=", check_params$lambda_beta, "): ",
          "median R² = ", round(check_r2, 4), "\n", sep = "")
    } else if (!is.null(check_params)) {
      cat("\nRequested check parameters were evaluated but produced no valid R² (likely fit failure).\n")
    }
  }

  # Package return
  res <- best_params
  res$best_r2 <- best_r2
  if (!is.null(check_params)) res$check_r2 <- check_r2

  if (return_model && !is.null(best_model)) {
    res$model <- best_model
    res$r2    <- best_r2
  }
  res
}


# Enhanced rolling forecast with beta matrix extraction
roll_multilag_fofr <- function(day_mat, lag = 2, window = 20, 
                               tune_frac = 0.2, verbose = FALSE,
                               return_tuning_model = TRUE) {
  
  n <- nrow(day_mat)
  n_tune <- floor(tune_frac * n)
  
  # Phase 1: Tune hyperparameters and get tuning model
  if (verbose) message("Phase 1: Tuning on first ", n_tune, " days with lag=", lag)
  
  best <- tune_multilag_params(day_mat[1:n_tune, ], 
                               lag = lag, 
                               verbose = verbose, 
                               return_model = return_tuning_model)
  
  # Store tuning model and beta matrix
  tuning_model <- NULL
  tuning_beta_matrix <- NULL
  
  if (return_tuning_model && !is.null(best$model)) {
    tuning_model <- best$model
    tuning_beta_matrix <- best$model$beta_matrix
    
    if (verbose) {
      message("\nTuning beta matrix dimensions: ", 
              nrow(tuning_beta_matrix), " x ", ncol(tuning_beta_matrix))
    }
  }
  
  # Phase 2: Rolling forecasts
  if (verbose) message("\nPhase 2: Rolling forecasts on remaining data")
  
  start <- n_tune + 1
  end <- n - lag
  
  if (start < window + lag) {
    start <- window + lag
  }
  
  n_forecasts <- end - start + 1
  if (n_forecasts < 1) stop("Not enough data for rolling with lag=", lag)
  
  # Storage
  preds <- matrix(NA, n, 15)
  itse_by_horizon <- matrix(NA, n, lag)
  r2_by_horizon <- matrix(NA, n, lag)
  
  if (verbose) pb <- txtProgressBar(0, n_forecasts, style = 3)
  
  for (i in 1:n_forecasts) {
    tau <- start + i - 1
    
    # Use 'window' days ending at tau-lag
    train_end <- tau - lag
    train_start <- max(1, train_end - window + 1)
    train_mat <- day_mat[train_start:(train_end + lag - 1), ]
    
    if (nrow(train_mat) < 2 * lag + 1) next
    
    tryCatch({
      # Fit model with tuned parameters
      model <- fit_multilag_fofr(
        train_mat,
        lag = lag,
        nbasis_x = best$nbasis_x,
        lambda_x = best$lambda_x,
        nbasis_beta = best$nbasis_beta,
        lambda_beta = best$lambda_beta
      )
      
      # Get input: last 'lag' days before prediction
      x_input <- day_mat[(tau - lag + 1):tau, ]
      
      # Predict next 'lag' days
      y_pred_matrix <- forecast_multilag(model, x_input)
      
      # Store predictions and calculate metrics
      for (h in 1:lag) {
        pred_day <- tau + h
        if (pred_day <= n) {
          y_true <- day_mat[pred_day, ]
          y_pred <- y_pred_matrix[h, ]
          
          preds[pred_day, ] <- y_pred
          itse_by_horizon[pred_day, h] <- sum((y_true - y_pred)^2) * 0.5
          r2_by_horizon[pred_day, h] <- yardstick::rsq_vec(y_true, y_pred)
        }
      }
    }, error = function(e) {
      if (verbose) warning("Error at tau=", tau, ": ", e$message)
    })
    
    if (verbose) setTxtProgressBar(pb, i)
  }
  
  if (verbose) close(pb)
  
  # Calculate summary statistics
  horizon_summary <- data.frame(
    Horizon = 1:lag,
    Median_ITSE = apply(itse_by_horizon, 2, median, na.rm = TRUE),
    Median_R2 = apply(r2_by_horizon, 2, median, na.rm = TRUE),
    Mean_ITSE = apply(itse_by_horizon, 2, mean, na.rm = TRUE),
    Mean_R2 = apply(r2_by_horizon, 2, mean, na.rm = TRUE)
  )
  
  # Overall metrics
  overall_itse <- median(as.vector(itse_by_horizon), na.rm = TRUE)
  overall_r2 <- median(as.vector(r2_by_horizon), na.rm = TRUE)
  
  if (verbose) {
    cat("\n\nHorizon Summary:\n")
    print(horizon_summary)
    cat("\nOverall median ITSE:", round(overall_itse, 4))
    cat("\nOverall median R²:", round(overall_r2, 4), "\n")
  }
  
  list(
    preds = preds,
    itse_by_horizon = itse_by_horizon,
    r2_by_horizon = r2_by_horizon,
    horizon_summary = horizon_summary,
    overall_itse = overall_itse,
    overall_r2 = overall_r2,
    params = best[names(best) != "model"],  # Exclude model from params
    settings = list(lag = lag, window = window, tune_frac = tune_frac),
    tuning_model = tuning_model,
    tuning_beta_matrix = tuning_beta_matrix
  )
}

# Helper function to extract and format beta matrix
extract_beta_matrix <- function(model_or_result, lag = NULL) {
  # Handle different input types
  if (!is.null(model_or_result$tuning_beta_matrix)) {
    # From roll_multilag_fofr result
    beta_mat <- model_or_result$tuning_beta_matrix
    lag <- model_or_result$settings$lag
  } else if (!is.null(model_or_result$beta_matrix)) {
    # From fit_multilag_fofr model
    beta_mat <- model_or_result$beta_matrix
    lag <- model_or_result$lag
  } else {
    stop("No beta matrix found in input object")
  }
  
  # Create dimension names
  n_bins <- 15
  
  # Create labels for rows and columns
  make_labels <- function(lag_val, n_bins) {
    labels <- character(lag_val * n_bins)
    for (d in 1:lag_val) {
      for (b in 1:n_bins) {
        idx <- (d - 1) * n_bins + b
        labels[idx] <- paste0("D", d, "_B", b)
      }
    }
    labels
  }
  
  row_labels <- make_labels(lag, n_bins)
  col_labels <- make_labels(lag, n_bins)
  
  # Add dimension names
  dimnames(beta_mat) <- list(
    Output = row_labels,
    Input = col_labels
  )
  
  beta_mat
}

# Function to create beta matrix heatmap data for Shiny
prepare_beta_heatmap <- function(beta_matrix, lag = 2) {
  # Convert to data frame for plotting
  n <- nrow(beta_matrix)
  
  df <- expand.grid(
    Input = 1:n,
    Output = 1:n
  )
  df$Value <- as.vector(beta_matrix)
  
  # Add day and bin information
  df$Input_Day <- ((df$Input - 1) %/% 15) + 1
  df$Input_Bin <- ((df$Input - 1) %% 15) + 1
  df$Output_Day <- ((df$Output - 1) %/% 15) + 1
  df$Output_Bin <- ((df$Output - 1) %% 15) + 1
  
  df
}