# =============================================================================
# ui_comparison.R - UI for Dynamic Model Comparison Tab
# =============================================================================

comparison_ui <- tabPanel("Model Comparison",
  sidebarLayout(
    sidebarPanel(width = 3,
      h4("Rolling Evaluation Settings"),
      
      numericInput("comp_window", "Window Size (days)", 
                   value = 50, min = 40, max = 100, step = 5),
      helpText("Training window for fitting models."),
      
      checkboxInput("comp_use_cv", "Enable CV Tuning", value = FALSE),
      helpText("If OFF: use fixed params (faster). If ON: tune VAR/FOFR params."),
      
      conditionalPanel(
        condition = "input.comp_use_cv == true",
        numericInput("comp_inner_window", "Inner Window (days)", 
                     value = 30, min = 20, max = 50, step = 5),
        helpText("Inner window for tuning CV. Must be < Window."),
        
        numericInput("comp_retune", "Re-tune Every (days)", 
                     value = 20, min = 10, max = 50, step = 5),
        helpText("How often to re-optimize VAR and FOFR parameters.")
      ),
      
      hr(),
      
      actionButton("run_comparison", "Run Comparison", 
                   class = "btn-primary btn-block"),
      
      hr(),
      
      h5("Current Settings:"),
      verbatimTextOutput("comp_settings_summary")
    ),
    
    mainPanel(
      # Summary Table
      h4("Model Comparison Summary"),
      DTOutput("comp_summary_table"),
      
      br(),
      
      # DM Tests
      h4("Diebold-Mariano Test (p-values)"),
      DTOutput("comp_dm_table"),
      helpText("Tests if forecast accuracy differs significantly between models. p < 0.05 = significant difference."),
      
      br(),
      
      # Tuning History
      h4("Parameter Tuning History"),
      DTOutput("comp_tuning_history"),
      
      hr(),
      
      # Day Slider Visualization
      h4("Day-by-Day Forecast Comparison"),
      
      fluidRow(
        column(8,
          sliderInput("comp_day_slider", "Select Day:",
                      min = 1, max = 100, value = 1, step = 1,
                      animate = animationOptions(interval = 500))
        ),
        column(4,
          verbatimTextOutput("comp_day_metrics")
        )
      ),
      
      plotOutput("comp_day_plot", height = "400px"),
      
      hr(),
      
      # Rolling Metrics Plots
      h4("Rolling Performance"),
      
      fluidRow(
        column(6, plotOutput("comp_r2_plot", height = "300px")),
        column(6, plotOutput("comp_itse_plot", height = "300px"))
      ),
      
      hr(),
      
      # Metrics by Bin
      h4("Performance by Time Bin"),
      plotOutput("comp_bin_plot", height = "300px")
    )
  )
)