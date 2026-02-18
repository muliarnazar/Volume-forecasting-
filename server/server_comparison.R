# =============================================================================
# server_comparison.R - Server Logic for Dynamic Model Comparison
# =============================================================================

# Add these to your server function

# Reactive: Run comparison
comparison_results <- eventReactive(input$run_comparison, {
  
  cat("\n========== RUN COMPARISON CLICKED ==========\n")
  
  # Check if season_out exists
  if (is.null(season_out())) {
    cat("ERROR: season_out() is NULL. Did you run the main analysis first?\n")
    return(NULL)
  }
  
  cat("Step 1: Getting data from season_out()...\n")
  mat <- season_out()$residuals
  cat("  - Raw matrix dimensions:", nrow(mat), "x", ncol(mat), "\n")
  
  mat <- mat[complete.cases(mat), , drop = FALSE]
  cat("  - After removing NAs:", nrow(mat), "x", ncol(mat), "\n")
  
  # Validation
  cat("\nStep 2: Validating inputs...\n")
  cat("  - comp_window:", input$comp_window, "\n")
  cat("  - comp_use_cv:", input$comp_use_cv, "\n")
  if (input$comp_use_cv) {
    cat("  - comp_inner_window:", input$comp_inner_window, "\n")
    cat("  - comp_retune:", input$comp_retune, "\n")
  }
  
  if (nrow(mat) < input$comp_window + 10) {
    cat("ERROR: Not enough data. Need", input$comp_window + 10, "days, have", nrow(mat), "\n")
    return(NULL)
  }
  
  if (ncol(mat) != 15) {
    cat("ERROR: Need 15 bins, have", ncol(mat), "\n")
    return(NULL)
  }
  
  if (input$comp_use_cv && input$comp_window <= input$comp_inner_window + 5) {
    cat("ERROR: Window must be > inner_window + 5 when CV is enabled\n")
    return(NULL)
  }
  
  cat("  - Validation passed!\n")
  
  # Smooth data
  cat("\nStep 3: Smoothing data...\n")
  smoothed <- tryCatch({
    # Try to use smooth_data from dynamic_comparison/smooth.R
    if (exists("smooth_data")) {
      smooth_data(mat)$smoothed_mat
    } else {
      # Fallback: use fda directly
      cat("  - Using fallback smoothing (fda)...\n")
      library(fda)
      n_bins <- ncol(mat)
      u_grid <- seq(0, 1, length.out = n_bins)
      nbasis <- min(20, n_bins - 2)
      norder <- min(6, nbasis - 1)
      basis <- create.bspline.basis(c(0, 1), nbasis, norder)
      fd_par <- fdPar(basis, int2Lfd(2), lambda = 1e-2)
      smooth_result <- smooth.basis(u_grid, t(mat), fd_par)
      t(eval.fd(u_grid, smooth_result$fd))
    }
  }, error = function(e) {
    cat("ERROR in smoothing:", e$message, "\n")
    return(NULL)
  })
  
  if (is.null(smoothed)) return(NULL)
  cat("  - Smoothed matrix:", nrow(smoothed), "x", ncol(smoothed), "\n")
  
  # Run comparison
  cat("\nStep 4: Running rolling comparison...\n")
  cat("  - CV Tuning:", ifelse(input$comp_use_cv, "ON", "OFF"), "\n")
  if (!input$comp_use_cv) {
    cat("  - Using fixed params: VAR alpha=0, FOFR nbasis=20, lambda=1e-2\n")
  }
  cat("  - This may take a few minutes...\n")
  
  result <- tryCatch({
    run_rolling_comparison(
      smoothed,
      window = input$comp_window,
      use_cv = input$comp_use_cv,
      inner_window = if (input$comp_use_cv) input$comp_inner_window else 30,
      retune_every = if (input$comp_use_cv) input$comp_retune else 9999,
      verbose = TRUE
    )
  }, error = function(e) {
    cat("ERROR in run_rolling_comparison:", e$message, "\n")
    cat("Traceback:\n")
    traceback()
    return(NULL)
  })
  
  if (is.null(result)) return(NULL)
  
  cat("\n========== COMPARISON COMPLETE ==========\n")
  cat("Predictions:", result$settings$n_predictions, "\n")
  cat("Summary:\n")
  print(result$summary_table)
  
  result
})

# Settings summary
output$comp_settings_summary <- renderText({
  req(season_out())
  n_days <- sum(complete.cases(season_out()$residuals))
  
  if (input$comp_use_cv) {
    paste0(
      "Data: ", n_days, " days\n",
      "Window: ", input$comp_window, " days\n",
      "CV Tuning: ON\n",
      "Inner window: ", input$comp_inner_window, " days\n",
      "Re-tune every: ", input$comp_retune, " days\n",
      "Start day: ", input$comp_window + 1, "\n",
      "Est. predictions: ", max(0, n_days - input$comp_window), "\n",
      "Est. tuning rounds: ", ceiling(max(0, n_days - input$comp_window) / input$comp_retune)
    )
  } else {
    paste0(
      "Data: ", n_days, " days\n",
      "Window: ", input$comp_window, " days\n",
      "CV Tuning: OFF (fixed params)\n",
      "Start day: ", input$comp_window + 1, "\n",
      "Est. predictions: ", max(0, n_days - input$comp_window)
    )
  }
})

# Summary table
output$comp_summary_table <- renderDT({
  req(comparison_results())
  
  tbl <- comparison_results()$summary_table
  
  datatable(tbl, 
            options = list(dom = 't', pageLength = 5),
            rownames = FALSE) %>%
    formatRound(columns = 2:7, digits = 4) %>%
    formatRound(columns = 8, digits = 1)
})

# DM test table
output$comp_dm_table <- renderDT({
  req(comparison_results())
  
  dm <- comparison_results()$dm_tests
  dm_df <- as.data.frame(dm)
  dm_df <- cbind(Model = rownames(dm_df), dm_df)
  
  datatable(dm_df,
            options = list(dom = 't'),
            rownames = FALSE) %>%
    formatRound(columns = 2:4, digits = 4)
})

# DM test table
output$comp_dm_table <- renderDT({
  req(comparison_results())
  
  dm <- comparison_results()$dm_tests
  dm_df <- as.data.frame(dm)
  dm_df <- cbind(Model = rownames(dm_df), dm_df)
  
  datatable(dm_df,
            options = list(dom = 't'),
            rownames = FALSE) %>%
    formatRound(columns = 2:4, digits = 4)
})

# Tuning history
output$comp_tuning_history <- renderDT({
  req(comparison_results())
  
  history <- comparison_results()$tuning_history
  
  if (is.null(history) || nrow(history) == 0) {
    return(datatable(data.frame(Message = "No tuning history available")))
  }
  
  datatable(history,
            options = list(dom = 't', pageLength = 15),
            rownames = FALSE) %>%
    formatRound(columns = c("var_cv_r2", "fofr_cv_r2"), digits = 4) %>%
    formatSignif(columns = "fofr_lambda", digits = 2)
})

# Day slider - update range
observe({
  req(comparison_results())
  n_preds <- comparison_results()$settings$n_predictions
  
  updateSliderInput(session, "comp_day_slider",
                    min = 1, max = n_preds, value = 1)
})

# Day metrics display
output$comp_day_metrics <- renderText({
  req(comparison_results(), input$comp_day_slider)
  
  res <- comparison_results()
  i <- input$comp_day_slider
  actual_day <- res$settings$eval_days[i]
  
  paste0(
    "Day ", actual_day, " (pred #", i, ")\n\n",
    "R²:\n",
    "  AR:   ", round(res$metrics$AR$r2[i], 4), "\n",
    "  VAR:  ", round(res$metrics$VAR$r2[i], 4), "\n",
    "  FOFR: ", round(res$metrics$FOFR$r2[i], 4), "\n\n",
    "ITSE:\n",
    "  AR:   ", round(res$metrics$AR$itse[i], 4), "\n",
    "  VAR:  ", round(res$metrics$VAR$itse[i], 4), "\n",
    "  FOFR: ", round(res$metrics$FOFR$itse[i], 4)
  )
})

# Day plot - actual vs predicted
output$comp_day_plot <- renderPlot({
  req(comparison_results(), input$comp_day_slider)
  
  res <- comparison_results()
  i <- input$comp_day_slider
  actual_day <- res$settings$eval_days[i]
  
  y_true <- res$Y_true[i, ]
  y_ar <- res$predictions$AR[i, ]
  y_var <- res$predictions$VAR[i, ]
  y_fofr <- res$predictions$FOFR[i, ]
  
  bins <- 1:15
  bin_labels <- format(seq(9, 16, by = 0.5), nsmall = 1)
  
  ylim <- range(c(y_true, y_ar, y_var, y_fofr), na.rm = TRUE)
  
  par(mar = c(4, 4, 3, 1))
  plot(bins, y_true, type = "o", pch = 19, lwd = 2, col = "black",
       xlab = "Time Bin", ylab = "Volume", 
       main = paste("Day", actual_day, "- Actual vs Predicted"),
       xaxt = "n", ylim = ylim)
  axis(1, at = bins, labels = bin_labels, las = 2)
  
  lines(bins, y_ar, type = "o", pch = 1, lwd = 2, col = "red", lty = 2)
  lines(bins, y_var, type = "o", pch = 2, lwd = 2, col = "blue", lty = 2)
  lines(bins, y_fofr, type = "o", pch = 5, lwd = 2, col = "darkgreen", lty = 2)
  
  legend("topright", 
         legend = c("Actual", "AR", "VAR", "FOFR"),
         col = c("black", "red", "blue", "darkgreen"),
         pch = c(19, 1, 2, 5),
         lty = c(1, 2, 2, 2),
         lwd = 2)
})

# R² rolling plot
output$comp_r2_plot <- renderPlot({
  req(comparison_results())
  
  res <- comparison_results()
  days <- res$settings$eval_days
  
  par(mar = c(4, 4, 3, 1))
  plot(days, res$metrics$AR$r2, type = "l", lwd = 2, col = "red",
       xlab = "Day", ylab = "R²", main = "Rolling R² by Model",
       ylim = c(min(0, min(c(res$metrics$AR$r2, res$metrics$VAR$r2, res$metrics$FOFR$r2), na.rm = TRUE)),
                1))
  lines(days, res$metrics$VAR$r2, lwd = 2, col = "blue")
  lines(days, res$metrics$FOFR$r2, lwd = 2, col = "darkgreen")
  
  # Median lines
  abline(h = median(res$metrics$AR$r2, na.rm = TRUE), col = "red", lty = 2)
  abline(h = median(res$metrics$VAR$r2, na.rm = TRUE), col = "blue", lty = 2)
  abline(h = median(res$metrics$FOFR$r2, na.rm = TRUE), col = "darkgreen", lty = 2)
  
  legend("bottomright", 
         legend = c("AR", "VAR", "FOFR"),
         col = c("red", "blue", "darkgreen"),
         lwd = 2)
})

# ITSE rolling plot
output$comp_itse_plot <- renderPlot({
  req(comparison_results())
  
  res <- comparison_results()
  days <- res$settings$eval_days
  
  par(mar = c(4, 4, 3, 1))
  plot(days, res$metrics$AR$itse, type = "l", lwd = 2, col = "red",
       xlab = "Day", ylab = "ITSE", main = "Rolling ITSE by Model")
  lines(days, res$metrics$VAR$itse, lwd = 2, col = "blue")
  lines(days, res$metrics$FOFR$itse, lwd = 2, col = "darkgreen")
  
  legend("topright",
         legend = c("AR", "VAR", "FOFR"),
         col = c("red", "blue", "darkgreen"),
         lwd = 2)
})

# Performance by bin
output$comp_bin_plot <- renderPlot({
  req(comparison_results())
  
  res <- comparison_results()
  
  # Calculate R² by bin for each model
  r2_by_bin <- sapply(1:15, function(j) {
    c(
      AR = calc_r2(res$Y_true[, j], res$predictions$AR[, j]),
      VAR = calc_r2(res$Y_true[, j], res$predictions$VAR[, j]),
      FOFR = calc_r2(res$Y_true[, j], res$predictions$FOFR[, j])
    )
  })
  
  bin_labels <- format(seq(9, 16, by = 0.5), nsmall = 1)
  
  par(mar = c(4, 4, 3, 1))
  barplot(r2_by_bin, beside = TRUE, 
          names.arg = bin_labels,
          col = c("red", "blue", "darkgreen"),
          xlab = "Time Bin", ylab = "R²",
          main = "R² by Time Bin",
          las = 2)
  
  legend("topright",
         legend = c("AR", "VAR", "FOFR"),
         fill = c("red", "blue", "darkgreen"))
})