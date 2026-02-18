# Server logic - reactive functions
server <- function(input, output, session) {
  
  # Data reactive
  data_raw <- reactive({
    req(input$csv)
    df <- read.csv(input$csv$datapath, header = FALSE,
                   col.names = c("datetime", "volume"))
    mat <- make_day_matrix(df)
    
    if (input$use_log) {
      mat <- log(mat + 1e-10)
    }
    validate(
      need(ncol(mat) >= 5, "Need ≥ 5 time bins per day"),
      need(nrow(mat) >= 2, "Need ≥ 2 days for analysis"),
      need(any(is.finite(mat)), "No finite values in data")
    )
    mat
  })
  
  # Optimal parameters reactive
  optimal_params <- reactive({
    req(season_out())
    mat <- season_out()$residuals
    mat <- mat[complete.cases(mat), , drop = FALSE]
    fd_gcv <- smooth_volume_fd_gcv(mat, nOrder = input$norder)
    list(
      nBasis = attr(fd_gcv, "opt_nBasis"),
      lambda = log10(attr(fd_gcv, "opt_lambda")),
      gcv = attr(fd_gcv, "opt_gcv")
    )
  })
  
  # Observers
  observeEvent(input$manual_smooth, {
    if(input$manual_smooth) {
      opt <- optimal_params()
      if(!is.null(opt)) {
        updateNumericInput(session, "nbasis", value = opt$nBasis)
        updateNumericInput(session, "lambda", value = round(opt$lambda, 2))
      }
    }
  })
  
  observeEvent(input$manual_fofr, {
  if(input$manual_fofr) {
    req(season_out())
    best <- tune_fofr_grid(season_out()$residuals, verbose = FALSE)
    if(nrow(best) > 0) {
      updateNumericInput(session, "fofr_nbasis_x", value = best$nbasis_x)
      updateNumericInput(session, "fofr_lambda_x", value = round(log10(best$lambda_x), 2))
      updateNumericInput(session, "fofr_nbasis_beta", value = best$nbasis_beta)
      updateNumericInput(session, "fofr_lambda_beta", value = round(log10(best$lambda_beta), 2))
    }
  }
  })
  
  observeEvent(input$manual_fpcr, {
  if(input$manual_fpcr) {
    req(fpca_out(), season_out())
    best <- optimize_fpcr_bins(fpca_out(), season_out()$residuals, 0.8)
    updateNumericInput(session, "fpcr_pve", value = round(best$pve * 100))
    updateNumericInput(session, "fpcr_ridge", value = round(log10(max(best$ridge, 1e-10)), 2))
  }
  })
  # Season out reactive
  season_out <- eventReactive(input$run, {
    mat <- data_raw()
    if (!input$enable_deseason) {
      return(list(residuals = mat, mu = rep(1, ncol(mat))))
    }
    
    scale <- input$season_scale == "divide"
    if (input$season_mode == "static") {
      deseason_static(mat, scale = scale, use.median = input$season_center == "median")
    } else {
      deseason_rolling(mat, win = input$rolling_win, scale = scale)
    }
  })
  
  # Smooth FD reactive
  smooth_fd <- eventReactive(input$run, {
    mat <- season_out()$residuals
    mat <- mat[complete.cases(mat), , drop = FALSE]
    validate(need(nrow(mat) >= 2, "Not enough complete cases after deseasoning"))
    
    if(input$manual_smooth) {
      smooth_volume_fd_bs(mat, 
                          nBasis = input$nbasis, 
                          nOrder = input$norder, 
                          lambda = 10^input$lambda)
    } else {
      smooth_volume_fd_gcv(mat, nOrder = input$norder)
    }
  })
  
  # FPCA reactive
  fpca_out <- eventReactive(input$run, {
    fd_obj <- smooth_fd()
    grid <- seq(0, 1, length.out = attr(fd_obj, "n_bins"))
    run_fpca_refund(fd_obj, grid, pve = input$pve / 100)
  })
  
  # FPCR bins reactive
  
  # FPCR bins reactive
  fpcr_bins_out <- eventReactive(input$run, {
    fpca <- fpca_out()
    day_mat <- season_out()$residuals
    
    validate(need(!is.null(fpca$scores), "FPCA failed – check data"))
    
    if(input$manual_fpcr) {
      fit_fpcr_bins(
        fpca_obj = fpca,
        day_mat = day_mat,
        train_prop = 0.8,
        pve = input$fpcr_pve / 100,
        ridge = 10^input$fpcr_ridge,
        auto_tune = FALSE
      )
    } else {
      fit_fpcr_bins(
        fpca_obj = fpca,
        day_mat = day_mat,
        train_prop = 0.8,
        auto_tune = TRUE,
        verbose = TRUE
      )
    }
  })
  
  # FOFR reactive
# FOFR reactive
fofr_out <- eventReactive(input$run, {
  day_mat <- season_out()$residuals
  validate(
    need(is.matrix(day_mat), "day_mat must be a matrix"),
    need(ncol(day_mat) == 15, "Need 15 bins"),
    need(nrow(day_mat) >= 10, "Need ≥10 days for train/test split")
  )

  if (input$manual_fofr) {
    # Manual parameters
    fit_fofr_fRegress(
      day_mat = day_mat,
      train_prop = 0.8,
      nbasis_x = input$fofr_nbasis_x,
      norder = input$fofr_norder,
      lambda_x = 10^input$fofr_lambda_x,
      nbasis_beta = input$fofr_nbasis_beta,
      lambda_beta = 10^input$fofr_lambda_beta,
      auto_tune = FALSE,
      verbose = FALSE
    )
  } else {
    # Auto-tune parameters
    fit_fofr_fRegress(
      day_mat = day_mat,
      train_prop = 0.8,
      norder = input$fofr_norder,
      auto_tune = TRUE,
      verbose = TRUE
    )
  }})
multilag_rolling <- eventReactive(input$run_roll, {
  req(input$roll_mode == "multilag", season_out())
  mat <- season_out()$residuals
  mat <- mat[complete.cases(mat), ]
  
  validate(
    need(nrow(mat) >= 50, "Need at least 50 days for multi-lag rolling analysis"),
    need(ncol(mat) == 15, "Need exactly 15 bins"),
    need(input$multilag_lag >= 2, "Lag must be at least 2"),
    need(input$multilag_lag <= 5, "Lag should not exceed 5")
  )
  
  withProgress(message = paste('Running multi-lag rolling forecast (lag =', input$multilag_lag, ')...'), {
    roll_multilag_fofr(mat, 
                      lag = input$multilag_lag,
                      window = input$roll_window,
                      tune_frac = input$roll_tune / 100,
                      verbose = TRUE,
                      return_tuning_model = TRUE)  # ← ADD THIS LINE!
  })
})

# Updated main rolling reactive to handle both modes
rolling <- eventReactive(input$run_roll, {
  req(season_out())
  mat <- season_out()$residuals
  mat <- mat[complete.cases(mat), ]
  
  validate(
    need(nrow(mat) >= 50, "Need at least 50 days for rolling analysis"),
    need(ncol(mat) == 15, "Need exactly 15 bins")
  )
  
  if (input$roll_mode == "single") {
    withProgress(message = 'Running single-lag rolling forecast...', {
      roll_fofr(mat, 
                window = input$roll_window,
                tune_frac = input$roll_tune / 100,
                verbose = TRUE)
    })
  } else {
    multilag_rolling()
  }
})

# Updated roll plot output
output$roll_plot <- renderPlot({
  req(rolling())
  
  if (input$roll_mode == "single") {
    plot_rolling(rolling(), type = "both")
  } else {
    # Multi-lag plot
    res <- rolling()
    
    # Plot performance by horizon
    par(mfrow = c(2, 1), mar = c(4, 4, 2, 1))
    
    # ITSE by horizon
    horizons <- 1:ncol(res$itse_by_horizon)
    itse_medians <- apply(res$itse_by_horizon, 2, median, na.rm = TRUE)
    
    barplot(itse_medians, names.arg = paste("H", horizons), 
            col = "lightblue", main = "Median ITSE by Horizon",
            ylab = "ITSE", xlab = "Forecast Horizon")
    
    # R2 by horizon  
    r2_medians <- apply(res$r2_by_horizon, 2, median, na.rm = TRUE)
    
    barplot(r2_medians, names.arg = paste("H", horizons),
            col = "lightgreen", main = "Median R² by Horizon", 
            ylab = "R²", xlab = "Forecast Horizon")
    
    par(mfrow = c(1, 1))
  }
})

# Updated roll summary - now only for single-lag mode
output$roll_summary <- renderDT({
  req(input$roll_mode == "single", rolling())
  res <- rolling()
  
  summary_df <- data.frame(
    Metric = c("Median ITSE", "Median R²", "Forecasts", "Window", 
               "nbasis_x", "lambda_x", "nbasis_beta", "lambda_beta"),
    Value = c(
      round(res$median_itse, 4),
      round(res$median_r2, 4),
      res$settings$n_forecasts,
      res$settings$window,
      res$params$nbasis_x,
      format(res$params$lambda_x, scientific = TRUE),
      res$params$nbasis_beta,
      format(res$params$lambda_beta, scientific = TRUE)
    )
  )
  
  datatable(summary_df, options = list(dom = 't'), rownames = FALSE)
})

# NEW: Multi-lag specific outputs
output$multilag_horizon_summary <- renderDT({
  req(input$roll_mode == "multilag", rolling())
  
  summary_df <- rolling()$horizon_summary
  datatable(summary_df, 
            options = list(dom = 't', pageLength = 10),
            rownames = FALSE) %>%
    formatRound(columns = 2:5, digits = 4)
})

output$multilag_overall <- renderText({
  req(input$roll_mode == "multilag", rolling())
  res <- rolling()
  
  paste0(
    "Overall Performance (all horizons):\n",
    "- Median ITSE: ", round(res$overall_itse, 4), "\n",
    "- Median R²: ", round(res$overall_r2, 4), "\n\n",
    "Parameters:\n",
    "- Lag: ", res$settings$lag, " days\n",
    "- Window: ", res$settings$window, " days\n",
    "- nbasis_x: ", res$params$nbasis_x, "\n",
    "- lambda_x: ", format(res$params$lambda_x, scientific = TRUE), "\n",
    "- nbasis_beta: ", res$params$nbasis_beta, "\n", 
    "- lambda_beta: ", format(res$params$lambda_beta, scientific = TRUE)
  )
})

# NEW: Beta matrix from tuning phase
# REPLACE your entire tune_beta_matrix reactive with this:
tune_beta_matrix <- reactive({  # Changed to reactive, not eventReactive
  req(multilag_rolling())
  
  result <- multilag_rolling()
  
  # Simply extract the already-computed beta matrix
  if (!is.null(result$tuning_beta_matrix)) {
    beta_mat <- result$tuning_beta_matrix
    lag <- result$settings$lag
    
    # Add dimension names for better display
    n_bins <- 15
    time_labels <- character(lag * n_bins)
    
    for (d in 1:lag) {
      for (b in 1:n_bins) {
        idx <- (d - 1) * n_bins + b
        time_labels[idx] <- paste0("D", d, "_B", b)
      }
    }
    
    dimnames(beta_mat) <- list(
      Output = time_labels,
      Input = time_labels
    )
    
    return(beta_mat)
  } else {
    return(NULL)
  }
})

# NEW: Beta matrix modal dialog
observeEvent(input$show_tune_beta, {
  req(multilag_rolling())  # Ensure data exists
  beta_mat <- tune_beta_matrix()
  
  if (!is.null(beta_mat)) {
    showModal(modalDialog(
      title = paste("Tuning Beta Matrix (Lag =", multilag_rolling()$settings$lag, ")"),
      size = "l",
      
      fluidRow(
        column(12,
          p(paste("Beta matrix (", nrow(beta_mat), "×", ncol(beta_mat), 
                 ") from tuning phase (first", 
                 multilag_rolling()$settings$tune_frac * 100, "% of data).")),
          p("Rows = Output bins (future days), Columns = Input bins (lagged days)"),
          
          # Heatmap
          plotOutput("tune_beta_heatmap", height = "500px"),
          
          br(),
          
          # Data table (show subset)
          h5("Beta Matrix Values (corner subset):"),
          DTOutput("tune_beta_table")
        )
      ),
      
      easyClose = TRUE,
      footer = modalButton("Close")
    ))
  } else {
    showNotification("Beta matrix not available. Run multi-lag rolling forecast first.", 
                    type = "error")
  }
})

# NEW: Beta matrix heatmap
output$tune_beta_heatmap <- renderPlot({
  beta_mat <- tune_beta_matrix()
  req(beta_mat)
  
  # Create heatmap
  zmax <- max(abs(beta_mat), na.rm = TRUE)
  
  fields::image.plot(
    1:ncol(beta_mat), 1:nrow(beta_mat), t(beta_mat),
    zlim = c(-zmax, zmax),
    col = colorspace::divergingx_hcl(100, "RdBu", rev = TRUE),
    xlab = paste("Input Bins (", input$multilag_lag, " days stacked)"),
    ylab = paste("Output Bins (", input$multilag_lag, " days stacked)"), 
    main = "Beta Matrix from Tuning Phase",
    axes = FALSE
  )
  
  # Add some axis labels (subset to avoid clutter)
  n_bins <- nrow(beta_mat)
  tick_positions <- seq(1, n_bins, by = max(1, floor(n_bins/10)))
  axis(1, at = tick_positions, labels = colnames(beta_mat)[tick_positions], las = 2, cex.axis = 0.7)
  axis(2, at = tick_positions, labels = rownames(beta_mat)[tick_positions], las = 2, cex.axis = 0.7)
  box()
})

# NEW: Beta matrix table (show subset)
output$tune_beta_table <- renderDT({
  beta_mat <- tune_beta_matrix()
  req(beta_mat)
  
  # Show only subset for display (first 20x20 or so)
  n_show <- min(20, nrow(beta_mat))
  subset_mat <- beta_mat[1:n_show, 1:n_show]
  
  df <- as.data.frame(round(subset_mat, 4))
  
  datatable(df,
            options = list(pageLength = 10, dom = 'ft', scrollX = TRUE),
            rownames = TRUE) %>%
    formatRound(columns = 1:ncol(df), digits = 4)
})





####_____________VAR Part______
var_out <- eventReactive(input$run, {
  var1_fit_predict(season_out()$residuals, train_prop = 0.8)
})
####_______AR Part______
ar_out <- eventReactive(input$run, {
  ar1_bin_fit_predict(season_out()$residuals, train_prop = 0.8, ridge = 1e-8)
})


source("server/outputs.R", local = TRUE)
source("server/server_comparison.R", local=TRUE)
}