# Rolling FOFR with fixed-size sliding window
roll_fofr <- function(day_mat,
                      window = 15,
                      tune_frac = 0.2,
                      verbose = FALSE) {
  
  n <- nrow(day_mat)
  n_tune <- floor(tune_frac * n)
  
  if (verbose) message("Tuning on first ", n_tune, " days...")
  
  best <- tune_fofr_grid(
    day_mat[1:n_tune, ],
    train_prop = 0.8,
    verbose = verbose
  )
  
  start <- n_tune + window
  end <- n - 1
  n_forecasts <- end - start + 1
  
  if (n_forecasts < 1) stop("Not enough data")
  
  # Storage
  preds <- matrix(NA, n, 15)
  itse <- rep(NA, n)
  r2 <- rep(NA, n)
  
  if (verbose) pb <- txtProgressBar(0, n_forecasts, style = 3)
  
  for (i in 1:n_forecasts) {
    tau <- start + i - 1
    train_idx <- (tau - window + 1):tau
    
    # Fit with tuned params
    model <- fit_fofr_model(
      day_mat[train_idx, ],
      nbasis_x = best$nbasis_x,
      norder = 6,
      lambda_x = best$lambda_x,
      nbasis_beta = best$nbasis_beta,
      lambda_beta = best$lambda_beta
    )
    

    y_hat <- as.vector(forecast_fofr(model, day_mat[tau, , drop = FALSE]))
    y_true <- day_mat[tau + 1, ]
    preds[tau + 1, ] <- y_hat
    
    # Metrics
    itse[tau + 1] <- sum((y_true - y_hat)^2) * 0.5
    r2[tau + 1] <- yardstick::rsq_vec(y_true, y_hat)
    
    if (verbose) setTxtProgressBar(pb, i)
  }
  
  if (verbose) close(pb)
  
  list(
    preds = preds,
    itse = itse,
    r2 = r2,
    median_itse = median(itse, na.rm = TRUE),
    median_r2 = median(r2, na.rm = TRUE),
    params = best,
    settings = list(window = window, tune_frac = tune_frac, n_forecasts = n_forecasts)
  )
}

# Plot rolling metrics
plot_rolling <- function(result, type = "both") {
  valid_idx <- which(!is.na(result$itse))
  
  if (type %in% c("itse", "both")) {
    plot(valid_idx, result$itse[valid_idx], 
         type = "l", col = "blue", lwd = 2,
         xlab = "Day", ylab = "ITSE",
         main = paste("Rolling ITSE (Median:", round(result$median_itse, 3), ")"))
    abline(h = result$median_itse, lty = 2, col = "red")
  }
  
  if (type == "both") par(mfrow = c(2, 1))
  
  if (type %in% c("r2", "both")) {
    plot(valid_idx, result$r2[valid_idx],
         type = "l", col = "darkgreen", lwd = 2,
         xlab = "Day", ylab = "R²",
         main = paste("Rolling R² (Median:", round(result$median_r2, 3), ")"))
    abline(h = result$median_r2, lty = 2, col = "red")
  }
  
  if (type == "both") par(mfrow = c(1, 1))
}

# Show last few predictions
show_recent <- function(result, day_mat, n = 5) {
  valid <- which(!is.na(result$itse))
  last_days <- tail(valid, n)
  
  for (day in last_days) {
    matplot(cbind(day_mat[day, ], result$preds[day, ]),
            type = "l", lwd = 2, lty = c(1, 2),
            col = c("black", "blue"),
            xlab = "Bin", ylab = "Volume",
            main = paste("Day", day, "| ITSE:", round(result$itse[day], 3),
                        "| R²:", round(result$r2[day], 3)))
    legend("topright", c("Actual", "Predicted"), 
           lty = c(1, 2), col = c("black", "blue"))
  }
}