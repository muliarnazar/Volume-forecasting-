# =============================================================================
# rolling.R - Rolling Evaluation with Periodic Re-tuning
# =============================================================================
# Uses rsample::rolling_origin for proper time-series CV
# All models use same window for fair comparison
# =============================================================================

library(rsample)

# =============================================================================
# TUNING FUNCTIONS (Internal CV using rsample)
# =============================================================================

#' Tune VAR alpha using rolling-origin CV
#' @param Y_window Training window matrix
#' @param alpha_grid Alpha values to try
#' @param inner_window Size of inner training window for CV
#' @return List: best_alpha, cv_r2
tune_var_alpha <- function(Y_window, 
                           alpha_grid = c(0, 0.5, 1),
                           inner_window = 30) {
  
  n <- nrow(Y_window)
  
  if (n < inner_window + 5) {
    return(list(best_alpha = 0, cv_r2 = NA))
  }
  
  # Create rolling origin splits
  # initial = inner training size, assess = 1 day prediction, skip = 0
  df <- data.frame(idx = 1:n)
  
  splits <- rolling_origin(
    df,
    initial = inner_window,
    assess = 1,
    cumulative = FALSE,  # Sliding window
    skip = 0
  )
  
  # Evaluate each alpha
  results <- lapply(alpha_grid, function(alpha) {
    
    r2_vals <- sapply(1:nrow(splits), function(i) {
      split <- splits$splits[[i]]
      train_idx <- analysis(split)$idx
      test_idx <- assessment(split)$idx
      
      Y_train <- Y_window[train_idx, , drop = FALSE]
      test_day <- test_idx[1]
      
      if (test_day < 2) return(NA)
      
      x_today <- Y_window[test_day - 1, ]
      y_true <- Y_window[test_day, ]
      
      y_pred <- tryCatch(
        fit_predict_var(Y_train, x_today, alpha = alpha),
        error = function(e) rep(NA, ncol(Y_window))
      )
      
      calc_r2(y_true, y_pred)
    })
    
    data.frame(alpha = alpha, mean_r2 = mean(r2_vals, na.rm = TRUE))
  })
  
  all_results <- do.call(rbind, results)
  best_idx <- which.max(all_results$mean_r2)
  
  list(
    best_alpha = all_results$alpha[best_idx],
    cv_r2 = all_results$mean_r2[best_idx],
    all_results = all_results
  )
}


#' Tune FOFR parameters using rolling-origin CV
#' @param Y_window Training window matrix
#' @param nbasis_grid nbasis_beta values to try (will be capped at 13 for 15 bins)
#' @param lambda_grid lambda_beta values to try
#' @param inner_window Size of inner training window for CV
#' @return List: best_nbasis, best_lambda, cv_r2
tune_fofr_params <- function(Y_window,
                              nbasis_grid = c(15, 20, 25),
                              lambda_grid = c(1e-4, 1e-3, 1e-2, 1e-1),
                              inner_window = 30) {
  
  n <- nrow(Y_window)
  p <- ncol(Y_window)
  
  # Safe default (matches fit_fofr default)
  safe_nbasis <- 20
  safe_lambda <- 1e-2
  
  # Note: fofr.R internally caps nbasis_beta at 13 for 15 bins
  # We pass the requested values; fit_fofr handles the capping
  
  if (n < inner_window + 5) {
    return(list(best_nbasis = safe_nbasis, best_lambda = safe_lambda, cv_r2 = NA))
  }
  
  df <- data.frame(idx = 1:n)
  
  splits <- tryCatch(
    rolling_origin(df, initial = inner_window, assess = 1, cumulative = FALSE, skip = 0),
    error = function(e) NULL
  )
  
  if (is.null(splits) || nrow(splits) == 0) {
    return(list(best_nbasis = safe_nbasis, best_lambda = safe_lambda, cv_r2 = NA))
  }
  
  param_grid <- expand.grid(nbasis = nbasis_grid, lambda = lambda_grid)
  
  results <- lapply(1:nrow(param_grid), function(pg) {
    nb <- param_grid$nbasis[pg]
    lb <- param_grid$lambda[pg]
    
    r2_vals <- sapply(1:nrow(splits), function(i) {
      split <- splits$splits[[i]]
      train_idx <- analysis(split)$idx
      test_idx <- assessment(split)$idx
      
      Y_train <- Y_window[train_idx, , drop = FALSE]
      test_day <- test_idx[1]
      
      if (test_day < 2) return(NA)
      
      x_today <- Y_window[test_day - 1, ]
      y_true <- Y_window[test_day, ]
      
      y_pred <- tryCatch(
        fit_predict_fofr(Y_train, x_today, nbasis_beta = nb, lambda_beta = lb),
        error = function(e) rep(NA, p)
      )
      
      calc_r2(y_true, y_pred)
    })
    
    data.frame(nbasis = nb, lambda = lb, mean_r2 = mean(r2_vals, na.rm = TRUE))
  })
  
  all_results <- do.call(rbind, results)
  
  # Handle case where all results are NA or NaN
  valid_mask <- !is.na(all_results$mean_r2) & is.finite(all_results$mean_r2)
  
  if (!any(valid_mask)) {
    return(list(best_nbasis = safe_nbasis, best_lambda = safe_lambda, cv_r2 = NA))
  }
  
  best_idx <- which(valid_mask)[which.max(all_results$mean_r2[valid_mask])]
  
  list(
    best_nbasis = all_results$nbasis[best_idx],
    best_lambda = all_results$lambda[best_idx],
    cv_r2 = all_results$mean_r2[best_idx],
    all_results = all_results
  )
}


# =============================================================================
# MAIN ROLLING EVALUATION
# =============================================================================

#' Run rolling comparison of AR, VAR, FOFR
#' @param Y_smoothed Smoothed data matrix (n_days x n_bins)
#' @param window Sliding window size for fitting
#' @param use_cv Whether to use CV for tuning (TRUE) or fixed params (FALSE)
#' @param inner_window Inner window for tuning CV (only used if use_cv=TRUE)
#' @param retune_every Re-tune every N days (only used if use_cv=TRUE)
#' @param verbose Print progress
#' @return List with predictions, metrics, tuning history
run_rolling_comparison <- function(Y_smoothed,
                                    window = 50,
                                    use_cv = FALSE,
                                    inner_window = 30,
                                    retune_every = 20,
                                    verbose = TRUE) {
  
  n <- nrow(Y_smoothed)
  p <- ncol(Y_smoothed)
  
  # Validation
  if (use_cv && window < inner_window + 5) {
    stop("window must be at least inner_window + 5 when using CV")
  }
  
  start_day <- window + 1
  if (start_day >= n) stop("Not enough data for window size")
  
  n_preds <- n - start_day + 1
  
  # Storage
  pred_ar <- matrix(NA, n_preds, p)
  pred_var <- matrix(NA, n_preds, p)
  pred_fofr <- matrix(NA, n_preds, p)
  Y_true <- matrix(NA, n_preds, p)
  
  # Tuning history
  tuning_history <- list()
  
  # Current best params (defaults from user's research)
  current_var_alpha <- 0
  current_fofr_nbasis <- 20
  current_fofr_lambda <- 1e-2
  
  if (verbose) {
    message(sprintf("Rolling evaluation: days %d to %d (%d predictions)",
                    start_day, n, n_preds))
    if (use_cv) {
      message(sprintf("Window: %d, Inner window: %d, Re-tune every: %d days",
                      window, inner_window, retune_every))
    } else {
      message(sprintf("Window: %d, CV tuning: OFF (using fixed params)", window))
      message(sprintf("Fixed params: VAR alpha=%.1f, FOFR nbasis=%d, lambda=%.0e",
                      current_var_alpha, current_fofr_nbasis, current_fofr_lambda))
    }
    pb <- txtProgressBar(0, n_preds, style = 3)
  }
  
  for (i in 1:n_preds) {
    day <- start_day + i - 1
    
    # Training window: sliding window of size 'window'
    train_start <- day - window
    train_end <- day - 1
    Y_train <- Y_smoothed[train_start:train_end, , drop = FALSE]
    
    # Input for prediction: yesterday
    x_today <- Y_smoothed[day - 1, ]
    # True value: today
    y_true <- Y_smoothed[day, ]
    
    # Re-tune if CV is enabled and it's time to retune
    if (use_cv && (i - 1) %% retune_every == 0) {
      if (verbose) message(sprintf("\n  Re-tuning at day %d...", day))
      
      # Tune VAR
      var_tune <- tune_var_alpha(Y_train, inner_window = inner_window)
      current_var_alpha <- var_tune$best_alpha
      if (is.null(current_var_alpha) || length(current_var_alpha) == 0) {
        current_var_alpha <- 0  # Default to ridge
      }
      
      # Tune FOFR
      fofr_tune <- tune_fofr_params(Y_train, inner_window = inner_window)
      current_fofr_nbasis <- fofr_tune$best_nbasis
      current_fofr_lambda <- fofr_tune$best_lambda
      
      # Validate FOFR params - use defaults if tuning failed
      if (is.null(current_fofr_nbasis) || length(current_fofr_nbasis) == 0 || 
          is.na(current_fofr_nbasis)) {
        current_fofr_nbasis <- 20  # Default from user's research
      }
      if (is.null(current_fofr_lambda) || length(current_fofr_lambda) == 0 || 
          is.na(current_fofr_lambda)) {
        current_fofr_lambda <- 1e-2  # Default
      }
      
      tuning_history[[length(tuning_history) + 1]] <- list(
        day = day,
        var_alpha = current_var_alpha,
        var_cv_r2 = var_tune$cv_r2,
        fofr_nbasis = current_fofr_nbasis,
        fofr_lambda = current_fofr_lambda,
        fofr_cv_r2 = fofr_tune$cv_r2
      )
      
      if (verbose) {
        message(sprintf("    VAR: alpha=%.1f (CV R²=%.3f)",
                        current_var_alpha, var_tune$cv_r2))
        message(sprintf("    FOFR: nbasis=%d, lambda=%.0e (CV R²=%.3f)",
                        current_fofr_nbasis, current_fofr_lambda, fofr_tune$cv_r2))
      }
    }
    
    # Fit on full training window, predict
    
    # AR (no tuning)
    pred_ar[i, ] <- tryCatch(
      fit_predict_ar(Y_train, x_today),
      error = function(e) {
        cat("\n  AR ERROR at day", day, ":", e$message, "\n")
        rep(NA, p)
      }
    )
    
    # VAR with tuned alpha
    pred_var[i, ] <- tryCatch(
      fit_predict_var(Y_train, x_today, alpha = current_var_alpha),
      error = function(e) {
        cat("\n  VAR ERROR at day", day, ":", e$message, "\n")
        rep(NA, p)
      }
    )
    
    # FOFR with tuned params
    pred_fofr[i, ] <- tryCatch(
      fit_predict_fofr(Y_train, x_today,
                       nbasis_beta = current_fofr_nbasis,
                       lambda_beta = current_fofr_lambda),
      error = function(e) {
        cat("\n  FOFR ERROR at day", day, ":", e$message, "\n")
        rep(NA, p)
      }
    )
    
    Y_true[i, ] <- y_true
    
    if (verbose) setTxtProgressBar(pb, i)
  }
  
  if (verbose) close(pb)
  
  # Calculate metrics
  metrics_ar <- calc_metrics_by_day(Y_true, pred_ar)
  metrics_var <- calc_metrics_by_day(Y_true, pred_var)
  metrics_fofr <- calc_metrics_by_day(Y_true, pred_fofr)
  
  # Add actual day index
  metrics_ar$actual_day <- start_day:n
  metrics_var$actual_day <- start_day:n
  metrics_fofr$actual_day <- start_day:n
  
  # Ljung-Box tests
  lb_ar <- ljung_box_test(Y_true - pred_ar)
  lb_var <- ljung_box_test(Y_true - pred_var)
  lb_fofr <- ljung_box_test(Y_true - pred_fofr)
  
  # DM tests
  dm_tests <- dm_pairwise(list(
    AR = metrics_ar$itse,
    VAR = metrics_var$itse,
    FOFR = metrics_fofr$itse
  ))
  
  # Summary table
  summary_table <- data.frame(
    Model = c("AR", "VAR", "FOFR"),
    R2_median = c(median(metrics_ar$r2, na.rm = TRUE),
                  median(metrics_var$r2, na.rm = TRUE),
                  median(metrics_fofr$r2, na.rm = TRUE)),
    R2_mean = c(mean(metrics_ar$r2, na.rm = TRUE),
                mean(metrics_var$r2, na.rm = TRUE),
                mean(metrics_fofr$r2, na.rm = TRUE)),
    ITSE_median = c(median(metrics_ar$itse, na.rm = TRUE),
                    median(metrics_var$itse, na.rm = TRUE),
                    median(metrics_fofr$itse, na.rm = TRUE)),
    RMSE_median = c(median(metrics_ar$rmse, na.rm = TRUE),
                    median(metrics_var$rmse, na.rm = TRUE),
                    median(metrics_fofr$rmse, na.rm = TRUE)),
    MAE_median = c(median(metrics_ar$mae, na.rm = TRUE),
                   median(metrics_var$mae, na.rm = TRUE),
                   median(metrics_fofr$mae, na.rm = TRUE)),
    LjungBox_p = c(lb_ar$p_value, lb_var$p_value, lb_fofr$p_value)
  )
  
  # Best day percentage
  all_itse <- cbind(metrics_ar$itse, metrics_var$itse, metrics_fofr$itse)
  best_idx <- apply(all_itse, 1, which.min)
  summary_table$Best_day_pct <- sapply(1:3, function(m) {
    round(mean(best_idx == m, na.rm = TRUE) * 100, 1)
  })
  
  # Convert tuning history to data frame
  tuning_df <- if (length(tuning_history) > 0) {
    do.call(rbind, lapply(tuning_history, as.data.frame))
  } else {
    NULL
  }
  
  list(
    # Predictions
    Y_true = Y_true,
    predictions = list(AR = pred_ar, VAR = pred_var, FOFR = pred_fofr),
    
    # Metrics by day
    metrics = list(AR = metrics_ar, VAR = metrics_var, FOFR = metrics_fofr),
    
    # Summary
    summary_table = summary_table,
    dm_tests = dm_tests,
    
    # Tuning history
    tuning_history = tuning_df,
    
    # Settings
    settings = list(
      window = window,
      inner_window = inner_window,
      retune_every = retune_every,
      start_day = start_day,
      n_predictions = n_preds,
      eval_days = start_day:n
    )
  )
}