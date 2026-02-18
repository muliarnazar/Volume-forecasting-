# All output definitions

# Data summary output
output$data_summary <- renderPrint({
  raw <- data_raw()
  seasoned <- season_out()$residuals
  
  cat("=== Intraday Volume Data Summary ===\n\n")
  
  cat("Raw Volume Matrix:\n")
  cat("- Days:", nrow(raw), "\n")
  cat("- Bins per day:", ncol(raw), "\n")
  cat("- Mean:", format(mean(raw, na.rm = TRUE), scientific = TRUE, digits = 4), "\n")
  cat("- SD:", format(sd(raw, na.rm = TRUE), scientific = TRUE, digits = 4), "\n")
  cat("- Min:", format(min(raw, na.rm = TRUE), scientific = TRUE, digits = 4), "\n")
  cat("- Max:", format(max(raw, na.rm = TRUE), scientific = TRUE, digits = 4), "\n")
  cat("- CV (SD / Mean):", round(sd(raw, na.rm = TRUE)/mean(raw, na.rm = TRUE), 4), "\n\n")
  
  if(!input$manual_smooth && !is.null(smooth_fd())) {
    fd <- smooth_fd()
    cat("\n=== Smoothing Optimization (GCV) ===\n")
    cat("- Optimal nBasis:", attr(fd, "opt_nBasis"), "\n")
    cat("- Optimal lambda:", format(attr(fd, "opt_lambda"), scientific = TRUE), "\n")
    cat("- Optimal GCV:", format(attr(fd, "opt_gcv"), digits = 6), "\n")
  }
  
  if(!input$manual_fofr && !is.null(fofr_out())) {
  fofr <- fofr_out()
  cat("\n=== FOFR Optimization ===\n")
  cat("- Optimal nbasis_x:", fofr$nbasis_x, "\n")
  cat("- Optimal lambda_x:", format(fofr$lambda_x, scientific = TRUE), "\n")
  cat("- Optimal nbasis_beta:", fofr$nbasis_beta, "\n")
  cat("- Optimal lambda_beta:", format(fofr$lambda_beta, scientific = TRUE), "\n")
  cat("- Median out-of-sample ITSE:", round(fofr$median_ITSE, 4), "\n")
  cat("- Median out-of-sample R²:", round(fofr$median_R2, 4), "\n")
}

if(!input$manual_fpcr && !is.null(fpcr_bins_out())) {
  res <- fpcr_bins_out()
  if (!is.null(res$median_ITSE)) {
    cat("\n=== FPCR-bins Optimization ===\n")
    cat("- Optimal PVE:", round(res$pve_target * 100), "%\n")
    cat("- Optimal ridge:", format(res$ridge, scientific = TRUE), "\n")
    cat("- Median out-of-sample ITSE:", round(res$median_ITSE, 4), "\n")
    cat("- Median out-of-sample R²:", round(res$median_R2, 4), "\n")
  } else {
    best <- optimize_fpcr_bins(fpca_out())
    cat("\n=== FPCR-bins Optimization ===\n")
    cat("- Optimal PVE:", round(best$pve * 100), "%\n")
    cat("- Optimal ridge:", format(best$ridge, scientific = TRUE), "\n")
    cat("- In-sample R²:", round(best$R2, 4), "\n")
  }
}
  
  cat("\nDeseasoned Volume Matrix:\n")
  cat("- Mean:", format(mean(seasoned, na.rm = TRUE), scientific = TRUE, digits = 4), "\n")
  cat("- SD:", format(sd(seasoned, na.rm = TRUE), scientific = TRUE, digits = 4), "\n")
  cat("- Min:", format(min(seasoned, na.rm = TRUE), scientific = TRUE, digits = 4), "\n")
  cat("- Max:", format(max(seasoned, na.rm = TRUE), scientific = TRUE, digits = 4), "\n")
  
  mean_seasoned <- mean(seasoned, na.rm = TRUE)
  cv_seasoned <- if (abs(mean_seasoned) < 1e-6) NA else round(sd(seasoned, na.rm = TRUE)/abs(mean_seasoned), 4)
  cat("- CV (SD / Mean):", ifelse(is.na(cv_seasoned), "undefined (mean ~ 0)", cv_seasoned), "\n")
})

# Data tables
output$raw_matrix <- renderDT({
  mat <- data_raw()
  datatable(as.data.frame(round(mat, 6)), options = list(pageLength = 5), rownames = TRUE)
})

output$seasoned_matrix <- renderDT({
  mat <- season_out()$residuals
  datatable(as.data.frame(round(mat, 6)), options = list(pageLength = 5), rownames = TRUE)
})

# Seasonality plot
output$seasonality_plot <- renderPlot({
  season_data <- season_out()
  mu_data <- if ("mu" %in% names(season_data)) season_data$mu else colMeans(season_data$mu_roll, na.rm = TRUE)
  if (all(is.finite(mu_data))) {
    plot(1:length(mu_data), mu_data, type = "l", lwd = 2,
         xlab = "Time Bin", ylab = "Mean Volume",
         main = "Seasonal Pattern")
  } else {
    plot(1, type = "n", main = "No valid seasonal data")
  }
})

# FPCA plots
output$eigenfunctions_plot <- renderPlot({
  fpca <- fpca_out()
  if (is.null(fpca$efunctions) || ncol(fpca$efunctions) == 0) {
    plot(1, type = "n", main = "No eigenfunctions available")
    return()
  }
  
  n_plot <- min(4, ncol(fpca$efunctions))
  grid <- seq(0, 1, length.out = nrow(fpca$efunctions))
  par(mfrow = c(2, 2))
  for (i in 1:n_plot) {
    plot(grid, fpca$efunctions[, i], type = "l", lwd = 2,
         xlab = "Time (scaled)", ylab = "Value",
         main = paste0("PC", i, " (", round(fpca$varprop[i] * 100, 1), "%)"),
         col = i + 1)
    abline(h = 0, lty = 2, col = "gray")
  }
  par(mfrow = c(1, 1))
})

output$scores_plot <- renderPlot({
  fpca <- fpca_out()
  n_plot <- ncol(fpca$scores)  # Show ALL PCs
  n_cols <- ceiling(sqrt(n_plot))
  n_rows <- ceiling(n_plot / n_cols)
  
  par(mfrow = c(n_rows, n_cols), mar = c(4, 4, 2, 1))
  for (i in 1:n_plot) {
    plot(fpca$scores[, i], type = "l",
         xlab = "Day", ylab = "Score",
         main = paste0("PC", i, " (", round(fpca$varprop[i] * 100, 1), "%)"),
         col = i + 1)
    abline(h = 0, lty = 2, col = "gray")
  }
  par(mfrow = c(1, 1))
})

# FOFR outputs
output$beta_plot <- renderPlot({
  Bmat <- fofr_out()$beta_matrix
  if (is.null(Bmat)) return()
  
  zmax <- max(abs(Bmat), na.rm = TRUE)  
  
  colmap <- colorspace::divergingx_hcl(
    400,
    palette = "RdBu", 
    rev = TRUE
  )
  
  fields::image.plot(
    1:15, 1:15, Bmat,
    zlim = c(-zmax, zmax),  # force symmetric scaling
    col  = colmap,
    xlab = "Past-day bin  s",
    ylab = "Current-day bin  u",
    main = expression(hat(beta)[u,s]),
    axes = FALSE
  )
  
  axis(1, at = 1:15, labels = colnames(Bmat), las = 2)
  axis(2, at = 1:15, labels = rownames(Bmat), las = 2)
  box()

  for (x in 1:15) {
    for (y in 1:15) {
      text(x, y, 
           labels = format(round(Bmat[x, y], 2), nsmall = 2),
           col = "black",
           cex = 1.1, font=2)  # Slightly smaller text
    }
  }
})

output$fofr_rsq <- renderPrint({
  fofr <- fofr_out()
  if (is.null(fofr) || is.null(fofr$median_ITSE)) {
    cat("FOFR performance: Not available")
  } else {
    cat("FOFR Method: fRegress\n")
    cat("Median out-of-sample ITSE:", round(fofr$median_ITSE, 4), "\n")
    cat("Median out-of-sample R²:", round(fofr$median_R2, 4), "\n")
    cat("Train/test split:", paste0(fofr$train_prop * 100, "/", (1 - fofr$train_prop) * 100), "\n")
    cat("Training days:", fofr$n_train, "\n")
    cat("Test days:", fofr$n_test, "\n")
    cat("\nParameters:\n")
    cat("- nbasis_x:", fofr$nbasis_x, "\n")
    cat("- lambda_x:", format(fofr$lambda_x, scientific = TRUE), "\n")
    cat("- nbasis_beta:", fofr$nbasis_beta, "\n")
    cat("- lambda_beta:", format(fofr$lambda_beta, scientific = TRUE), "\n")
  }
})

output$beta_matrix <- renderDT({
  fofr <- fofr_out()
  
  if (!is.null(fofr$beta_matrix)) {
    df <- as.data.frame(round(fofr$beta_matrix, 4))
    time_labels <- paste0(round(seq(0, 1, length.out = ncol(df)) * 100), "%")
    colnames(df) <- paste0("s=", time_labels)
    rownames(df) <- paste0("u=", time_labels)
    
    datatable(df, options = list(pageLength = 10, dom = "t"), rownames = TRUE)
  } else if (!is.null(fofr$beta_surface)) {
    grid <- seq(0, 1, length.out = 10)
    beta_mat <- eval.bifd(grid, grid, fofr$beta_surface)
    df <- as.data.frame(round(beta_mat, 4))
    time_labels <- paste0(round(grid * 100), "%")
    colnames(df) <- paste0("s=", time_labels)
    rownames(df) <- paste0("u=", time_labels)
    
    datatable(df, options = list(pageLength = 10, dom = "t"), rownames = TRUE)
  } else {
    return(data.frame(Message = "No beta matrix available"))
  }
})

output$fofr_beta_table <- renderDT({
  fofr <- fofr_out()
  req(fofr$beta_matrix)
  
  df <- as.data.frame(round(fofr$beta_matrix, 4))
  datatable(df,
            options = list(pageLength = 15, dom = "ft"),
            rownames = TRUE)
})

# FPCR outputs
output$fpcr_bins_heat <- renderPlot({
  res <- fpcr_bins_out()
  fields::image.plot(1:15, 1:15, res$beta_matrix,
        xlab = "Yesterday bin  s",
        ylab = "Today bin  u",
        main = expression(hat(beta)[u,s]~"(FPCR)"),
        axes = FALSE,
        col  = hcl.colors(100, "RdBu", rev = TRUE))
  axis(1, at = 1:15, labels = colnames(res$beta_matrix), las = 2)
  axis(2, at = 1:15, labels = rownames(res$beta_matrix), las = 2)
  box()
})

output$fpcr_bins_rsq <- renderPrint({
  res <- fpcr_bins_out()
  cat("FPCR-bins (reconstructed volumes)\n")
  cat("PCs kept:", res$K_used,
      sprintf("(%.0f%% PVE)", res$pve_target*100), "\n")
  
  if (!is.null(res$median_ITSE)) {
    # Out-of-sample results
    cat("Median out-of-sample ITSE:", round(res$median_ITSE, 4), "\n")
    cat("Median out-of-sample R²:", round(res$median_R2, 4), "\n")
    cat("Train/test split:", paste0(res$train_prop * 100, "/", (1 - res$train_prop) * 100), "\n")
    cat("Training days:", res$n_train, "\n")
    cat("Test days:", res$n_test, "\n")
  } else {
    # In-sample results
    cat("Average in-sample R²:", round(res$R2_mean, 4), "\n")
    cat("R² by bin (u):\n")
    print(round(res$R2_bins, 4))
  }
})

output$fpcr_bins_mat <- renderDT({
  df <- as.data.frame(round(fpcr_bins_out()$beta_matrix, 6))
  datatable(df,
            options = list(pageLength = 8, dom = "ft"), rownames = TRUE)
})

# ========== VAR(1) OUTPUTS ==========

output$var_beta_heat <- renderPlot({
  req(var_out())                     # don't draw until VAR ran
  var_res <- var_out()
  Bmat <- var_res$beta_matrix
  validate(need(!is.null(Bmat), "No VAR coefficients to display"))

  nb <- ncol(Bmat)
  zmax <- max(abs(Bmat), na.rm = TRUE)

  fields::image.plot(
    1:nb, 1:nb, Bmat,
    zlim = c(-zmax, zmax),
    col  = colorspace::divergingx_hcl(400, "RdBu", rev = TRUE),
    xlab = "Past-day bin (s)",
    ylab = "Current-day bin (u)",
    main = "VAR(1) Coefficient Matrix (β)",
    axes = FALSE
  )
  axis(1, at = 1:nb, labels = colnames(Bmat), las = 2, cex.axis = 0.8)
  axis(2, at = 1:nb, labels = rownames(Bmat), las = 2, cex.axis = 0.8)
  box()

  # Overlay numbers (keep small to avoid clutter)
  for (x in 1:nb) for (y in 1:nb) {
    text(x, y, labels = format(round(Bmat[y, x], 2), nsmall = 2), cex = 0.6)
  }
})

output$var_performance <- renderPrint({
  req(var_out())
  v <- var_out()

  cat("=== VAR(1) Performance ===\n\n")
  cat("Model: Y_t = c + A·Y_{t-1} + ε_t\n\n")

  cat("Out-of-sample Performance:\n")
  cat("- Median ITSE:", round(v$median_ITSE, 4), "\n")
  cat("- Median R²:",   round(v$median_R2,   4), "\n\n")

  cat("Data Split (lag-1 pairs):\n")
  cat("- Training pairs:", v$n_train, "\n")
  cat("- Test pairs:",     v$n_test,  "\n")
  cat("- Train proportion:", paste0(v$train_prop * 100, "%\n\n"))

  cat("Intercept vector (first 5 bins):\n")
  print(round(head(v$intercept, 5), 4))
})

output$var_beta_table <- renderDT({
  req(var_out())
  B <- var_out()$beta_matrix
  validate(need(!is.null(B), "No VAR coefficients to display"))

  df <- as.data.frame(round(B, 4))
  DT::datatable(
    df,
    options = list(pageLength = 15, dom = "ft", scrollX = TRUE),
    rownames = TRUE
  ) %>% DT::formatRound(columns = 1:ncol(df), digits = 4)
})
output$ar_beta_heat <- renderPlot({
  req(ar_out())
  res <- ar_out()
  Bmat <- res$beta_matrix
  nb <- ncol(Bmat); zmax <- max(abs(Bmat), na.rm = TRUE)
  fields::image.plot(
    1:nb, 1:nb, Bmat,
    zlim = c(-zmax, zmax),
    col  = colorspace::divergingx_hcl(400, "RdBu", rev = TRUE),
    xlab = "Past-day bin (s)",
    ylab = "Current-day bin (u)",
    main = "AR(1) per-bin Coefficient Matrix (φ on diagonal)",
    axes = FALSE
  )
  axis(1, at = 1:nb, labels = colnames(Bmat), las = 2, cex.axis = 0.8)
  axis(2, at = 1:nb, labels = rownames(Bmat), las = 2, cex.axis = 0.8)
  box()
  for (x in 1:nb) for (y in 1:nb) text(x, y, labels = sprintf("%.2f", Bmat[y, x]), cex = 0.6)
})

output$ar_performance <- renderPrint({
  req(ar_out())
  v <- ar_out()
  cat("=== AR(1) per-bin Performance ===\n\n")
  cat("Model: Y_t(u) = c(u) + φ(u)·Y_{t-1}(u) + ε_t(u)\n\n")
  cat("Out-of-sample:\n")
  cat("- Median ITSE:", round(v$median_ITSE, 4), "\n")
  cat("- Median R²:",   round(v$median_R2,   4), "\n\n")
  cat("Data Split (lag-1 pairs):\n")
  cat("- Training pairs:", v$n_train, "\n")
  cat("- Test pairs:",     v$n_test,  "\n")
  cat("- Train proportion:", paste0(v$train_prop * 100, "%\n\n"))
  cat("First 5 φ(u):\n")
  print(round(head(v$phi, 5), 4))
})

output$ar_beta_table <- renderDT({
  req(ar_out())
  df <- as.data.frame(round(ar_out()$beta_matrix, 4))
  DT::datatable(df, options = list(pageLength = 15, dom = "ft", scrollX = TRUE),
                rownames = TRUE) %>% DT::formatRound(1:ncol(df), 4)
})
