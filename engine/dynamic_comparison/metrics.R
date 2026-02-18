# =============================================================================
# metrics.R - Evaluation Metrics
# =============================================================================

library(yardstick)
library(forecast)
library(tibble)

#' R² using yardstick (correlation-based, always 0-1)
calc_r2 <- function(y_true, y_pred) {
  # Only use pairs where both are finite
  ok <- is.finite(y_true) & is.finite(y_pred)
  
  # Need at least 2 valid pairs
  if (sum(ok) < 2) return(NA_real_)
  
  df <- tibble(
    truth = y_true[ok],
    estimate = y_pred[ok]
  )
  
  tryCatch(
    yardstick::rsq(df, truth = truth, estimate = estimate)[[".estimate"]],
    error = function(e) NA_real_
  )
}

#' ITSE
calc_itse <- function(y_true, y_pred, delta_t = 0.5) {
  ok <- is.finite(y_true) & is.finite(y_pred)
  if (sum(ok) < 1) return(NA_real_)
  sum((y_true[ok] - y_pred[ok])^2) * delta_t
}

#' RMSE
calc_rmse <- function(y_true, y_pred) {
  ok <- is.finite(y_true) & is.finite(y_pred)
  if (sum(ok) < 1) return(NA_real_)
  sqrt(mean((y_true[ok] - y_pred[ok])^2))
}

#' MAE
calc_mae <- function(y_true, y_pred) {
  ok <- is.finite(y_true) & is.finite(y_pred)
  if (sum(ok) < 1) return(NA_real_)
  mean(abs(y_true[ok] - y_pred[ok]))
}

#' Metrics for each day
calc_metrics_by_day <- function(Y_true, Y_pred, delta_t = 0.5) {
  n <- nrow(Y_true)
  data.frame(
    day = 1:n,
    r2 = sapply(1:n, function(i) calc_r2(Y_true[i,], Y_pred[i,])),
    itse = sapply(1:n, function(i) calc_itse(Y_true[i,], Y_pred[i,], delta_t)),
    rmse = sapply(1:n, function(i) calc_rmse(Y_true[i,], Y_pred[i,])),
    mae = sapply(1:n, function(i) calc_mae(Y_true[i,], Y_pred[i,]))
  )
}

#' Ljung-Box test
ljung_box_test <- function(residuals, lag = 10) {
  if (is.matrix(residuals)) residuals <- rowMeans(residuals, na.rm = TRUE)
  residuals <- residuals[is.finite(residuals)]
  if (length(residuals) < lag + 5) return(list(statistic = NA, p_value = NA))
  
  test <- Box.test(residuals, lag = lag, type = "Ljung-Box")
  list(statistic = as.numeric(test$statistic), p_value = test$p.value)
}

#' Diebold-Mariano test
dm_test <- function(e1, e2) {
  valid <- is.finite(e1) & is.finite(e2)
  if (sum(valid) < 10) return(list(statistic = NA, p_value = NA))
  
  test <- forecast::dm.test(e1[valid], e2[valid], h = 1, alternative = "two.sided")
  list(statistic = as.numeric(test$statistic), p_value = test$p.value)
}

#' Pairwise DM tests
dm_pairwise <- function(error_list) {
  models <- names(error_list)
  n <- length(models)
  p_mat <- matrix(NA, n, n, dimnames = list(models, models))
  
  for (i in 1:n) {
    for (j in 1:n) {
      if (i != j) p_mat[i,j] <- dm_test(error_list[[i]], error_list[[j]])$p_value
    }
  }
  p_mat
}