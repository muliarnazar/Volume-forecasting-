# UI Definition
ui <- fluidPage(
  titlePanel("Intraday Volume Functional Data Analysis"),
  sidebarLayout(
    sidebarPanel(width = 3,
                 fileInput("csv", "Upload CSV (datetime, volume)", accept = ".csv"),
                 hr(),
                 h4("Data Transform"),
                 checkboxInput("use_log", "Use log(volume)", value = FALSE),
                 hr(),
                 h4("Deseasoning"),
                 checkboxInput("enable_deseason", "Enable deseasoning", value = TRUE),
                 conditionalPanel(
                   condition = "input.enable_deseason == true",
                   radioButtons("season_mode", "Mode", choices = c("static", "rolling")),
                   conditionalPanel(
                     condition = "input.season_mode == 'rolling'",
                     numericInput("rolling_win", "Rolling window (days)", 60, min = 10, max = 200)
                   ),
                   pickerInput("season_scale", "Scale or subtract?", choices = c("divide", "subtract")),
                   pickerInput("season_center", "Bin centre", choices = c("mean", "median"))
                 ),
                 hr(),
                 h4("Smoothing"),
                 checkboxInput("manual_smooth", "Manual FPCA parameters", value = FALSE),
                 numericInput("norder", "Spline order", 6, min = 4, max = 10),
                 conditionalPanel(
                   condition = "input.manual_smooth == true",
                   numericInput("nbasis", "Number of basis functions", 8, min = 4, max = 20),
                   numericInput("lambda", "Smoothing parameter (log10)", -4, min = -10, max = 2)
                 ),
                 hr(),
                 h4("FPCA"),
                 numericInput("pve", "Variance explained (%)", 95, min = 50, max = 99),
                 hr(),
                 h4("FOFR"),
                 checkboxInput("manual_fofr", "Manual FOFR parameters", value = FALSE),
                 numericInput("fofr_norder", "Spline order", 6, min = 4, max = 10),
                 conditionalPanel(
                   condition = "input.manual_fofr == true",
                   numericInput("fofr_nbasis_x", "Basis X", 10, min = 6, max = 40),
                   numericInput("fofr_lambda_x", "Lambda X (log10)", -4, min = -10, max = 2),
                   numericInput("fofr_nbasis_beta", "Basis Beta", 15, min = 6, max = 40),
                   numericInput("fofr_lambda_beta", "Lambda Beta (log10)", 0, min = -6, max = 6)
                 ),
                 hr(),
                 h4("FPCR-bins"),
                 checkboxInput("manual_fpcr", "Manual FPCR parameters", value = FALSE),
                 conditionalPanel(
                   condition = "input.manual_fpcr == true",
                   numericInput("fpcr_pve", "PVE (%)", 90, min = 50, max = 99),
                   numericInput("fpcr_ridge", "Ridge (log10)", -4, min = -9, max = 2)
                 ),
                 actionButton("run", "Run Analysis"),
    ),
    mainPanel(
      tabsetPanel(
        tabPanel("Summary",
                 verbatimTextOutput("data_summary"),
                 br(),
                 h4("Raw Data Matrix"),
                 DTOutput("raw_matrix"),
                 br(),
                 h4("Deseasoned Data Matrix"),
                 DTOutput("seasoned_matrix")
        ),
        tabPanel("Seasonality",
                 plotOutput("seasonality_plot", height = "300px")),
        tabPanel("FPCA",
                 plotOutput("eigenfunctions_plot", height = "400px"),
                 plotOutput("scores_plot", height = "400px")),
        tabPanel("FOFR",
                 plotOutput("beta_plot", height = "400px"),
                 verbatimTextOutput("fofr_rsq"),
                 DTOutput("beta_matrix"),
                 DTOutput("fofr_beta_table")),
        tabPanel("VAR(1)",
          h4("Vector Autoregression (1 lag)"),
          p("Classical VAR(1) model: Y_t = c + A·Y_{t-1} + ε_t"),
          
          plotOutput("var_beta_heat", height = "400px"),
          br(),
          
          verbatimTextOutput("var_performance"),
          br(),
          
          h5("Beta Coefficient Matrix"),
          DTOutput("var_beta_table")
        ),
        tabPanel("AR(1) per bin",
              plotOutput("ar_beta_heat", height = "400px"),
              br(),
              verbatimTextOutput("ar_performance"),
              br(),
              h5("Phi (diagonal β)"),
              DTOutput("ar_beta_table")
        ),
      
        tabPanel("FPCR-bins",
                 plotOutput("fpcr_bins_heat", height = "400px"),
                 verbatimTextOutput("fpcr_bins_rsq"),
                 DTOutput("fpcr_bins_mat")),
        tabPanel("Rolling",
  sidebarPanel(width = 3,
    # Add mode selection
    radioButtons("roll_mode", "Rolling Mode:", 
                choices = list("Single-lag" = "single", "Multi-lag" = "multilag"),
                selected = "single"),
    
    # Common parameters
    numericInput("roll_window", "Window (days)", 15, min = 10, max = 30),
    numericInput("roll_tune", "Tune %", 20, min = 10, max = 40),
    
    # Multi-lag specific parameters
    conditionalPanel(
      condition = "input.roll_mode == 'multilag'",
      numericInput("multilag_lag", "Lag (days to stack)", 2, min = 2, max = 5),
      helpText("Lag=2 means use 2 days to predict next 2 days")
    ),
    
    actionButton("run_roll", "Run Rolling"),
    
    # Add button to show tuning beta matrix
    conditionalPanel(
      condition = "input.roll_mode == 'multilag'",
      br(),
      actionButton("show_tune_beta", "Show Tuning Beta Matrix")
    )
  ),
  mainPanel(
    # Results plots
    plotOutput("roll_plot", height = "500px"),
    br(),
    
    # Conditional outputs based on mode
    conditionalPanel(
      condition = "input.roll_mode == 'single'",
      DTOutput("roll_summary")
    ),
    
    conditionalPanel(
      condition = "input.roll_mode == 'multilag'",
      h4("Horizon Summary"),
      DTOutput("multilag_horizon_summary"),
      br(),
      h4("Overall Performance"),
      verbatimTextOutput("multilag_overall")
    ),
    
    # Beta matrix from tuning (modal dialog)
    tags$div(id = "tune_beta_modal")
  )
),
comparison_ui
      )  
    ) 
  )  
)  

