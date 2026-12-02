# app.R
library(shiny)
library(bslib)
library(dplyr)
library(ggplot2)
library(plotly)
library(DT)
library(mmrm)
library(emmeans)

source("R/mod_mmrm_analysis.R")
source("R/mod_tipping_point.R")

trial_data <- readRDS("data/trial_data.rds")

# Modern, clean clinical theme
app_theme <- bs_theme(
  version = 5,
  bootswatch = "flatly",
  primary = "#0d6efd",
  font_scale = 0.95
)

ui <- page_sidebar(
  theme = app_theme,
  title = "ICH E9(R1) Clinical Estimand & Sensitivity Simulator",
  
  sidebar = sidebar(
    width = 320,
    title = "Control Panel",
    conditionalPanel(
      condition = "input.main_tabs == 'Primary Estimand'",
      selectInput(
        "strategy", 
        "ICE Handling Strategy:",
        choices = c(
          "Treatment-Policy (Include all observed data)" = "treatment_policy",
          "While-on-Treatment (Censor post-ICE)" = "while_on_treatment"
        )
      ),
      sliderInput("conf_level", "Confidence Level:", min = 0.80, max = 0.99, value = 0.95, step = 0.01)
    ),
    conditionalPanel(
      condition = "input.main_tabs == 'Tipping Point Sensitivity'",
      helpText("Evaluates robustness by systematically worsening outcomes for Active Drug dropouts."),
      actionButton("run_tp_btn", "Run Tipping Point Scan", class = "btn-primary w-100")
    ),
    hr(),
    div(
      style = "font-size: 0.85rem; color: #6c757d; line-height: 1.4;",
      tags$b("ICH E9(R1) Framework:"),
      tags$ul(
        style = "padding-left: 1.2rem; margin-top: 0.4rem;",
        tags$li("Primary: Assess strategy impact on LS means."),
        tags$li("Sensitivity: Test departure from Missing At Random (MNAR).")
      )
    )
  ),
  
  navset_card_tab(
    id = "main_tabs",
    nav_panel(
      "Primary Estimand",
      layout_columns(
        col_widths = c(7, 5),
        card(
          full_screen = TRUE,
          card_header(textOutput("traj_card_title")),
          card_body(
            padding = "10px",
            plotlyOutput("traj_plot", height = "420px")
          )
        ),
        card(
          card_header(textOutput("contrast_card_title")),
          card_body(
            padding = "15px",
            uiOutput("metrics_cards"),
            div(style = "margin-top: 15px;", DTOutput("contrast_table"))
          )
        )
      )
    ),
    nav_panel(
      "Tipping Point Sensitivity",
      layout_columns(
        col_widths = c(7, 5),
        card(
          card_header("Tipping Point Curve: Effect Estimate vs. Dropout Penalty (δ)"),
          card_body(
            plotlyOutput("tipping_plot", height = "420px")
          )
        ),
        card(
          card_header("Sensitivity Scan Summary"),
          card_body(
            uiOutput("tipping_metric"),
            div(style = "margin-top: 15px;", DTOutput("tipping_table"))
          )
        )
      )
    )
  )
)

server <- function(input, output, session) {
  
  # --- TAB 1: Primary Estimand Logic ---
  model_results <- reactive({
    fit_estimand_model(
      trial_data, 
      strategy = input$strategy, 
      conf_level = input$conf_level
    )
  })
  
  pct_label <- reactive({ round(input$conf_level * 100) })
  
  output$traj_card_title <- renderText({
    sprintf("Longitudinal Trajectory: MMRM LS Means (%d%% CI)", pct_label())
  })
  
  output$contrast_card_title <- renderText({
    sprintf("Week 24 Treatment Effect (%d%% CI)", pct_label())
  })
  
  # Formatted KPI Metric Cards (replaces mismatched verbatim output)
  output$metrics_cards <- renderUI({
    res <- model_results()$contrast_week24
    pct <- pct_label()
    
    div(
      class = "row g-2 mb-2",
      div(
        class = "col-6",
        div(
          class = "p-3 border rounded bg-light text-center",
          div(style = "font-size: 0.75rem; text-transform: uppercase; color: #6c757d; font-weight: 600;", "Difference"),
          div(style = "font-size: 1.35rem; font-weight: 700; color: #0d6efd;", sprintf("%.2f", res$estimate)),
          div(style = "font-size: 0.75rem; color: #6c757d;", sprintf("SE: %.2f", res$SE))
        )
      ),
      div(
        class = "col-6",
        div(
          class = "p-3 border rounded bg-light text-center",
          div(style = "font-size: 0.75rem; text-transform: uppercase; color: #6c757d; font-weight: 600;", sprintf("%d%% CI", pct)),
          div(style = "font-size: 1.1rem; font-weight: 700; color: #198754; margin-top: 3px;", sprintf("[%.2f, %.2f]", res$lower.CL, res$upper.CL)),
          div(style = "font-size: 0.75rem; color: #6c757d;", sprintf("p: %s (df: %.1f)", format.pval(res$p.value, digits = 3), res$df))
        )
      )
    )
  })
  
  # Polished Trajectory Plot
  output$traj_plot <- renderPlotly({
    res <- model_results()
    lsmeans <- res$lsmeans_all
    
    visit_labels <- c("1" = "W4", "2" = "W8", "3" = "W12", "4" = "W16", "5" = "W24")
    lsmeans$Visit <- factor(visit_labels[as.character(lsmeans$AVISIT_F)], levels = c("W4", "W8", "W12", "W16", "W24"))
    
    p <- ggplot(lsmeans, aes(x = Visit, y = emmean, color = ARM, group = ARM)) +
      geom_line(linewidth = 0.9) +
      geom_point(size = 2.8) +
      geom_errorbar(aes(ymin = lower.CL, ymax = upper.CL), width = 0.18, alpha = 0.7, linewidth = 0.6) +
      scale_color_manual(values = c("Active Drug" = "#0d6efd", "Placebo" = "#dc3545")) +
      labs(
        x = "Scheduled Visit", 
        y = "LS Mean Change from Baseline (CHG)", 
        color = ""
      ) +
      theme_minimal(base_size = 12) +
      theme(
        axis.title.x = element_text(margin = margin(t = 10), face = "bold", size = 11),
        axis.title.y = element_text(margin = margin(r = 10), face = "bold", size = 11),
        legend.position = "bottom",
        legend.margin = margin(t = 5),
        panel.grid.minor = element_blank()
      )
    
    ggplotly(p) %>%
      layout(
        legend = list(orientation = "h", x = 0.3, y = -0.2),
        margin = list(l = 60, r = 20, t = 20, b = 60)
      )
  })
  
  # Styled DT Table
  output$contrast_table <- renderDT({
    res <- model_results()$contrast_week24
    pct <- pct_label()
    
    out_df <- data.frame(
      Comparison = as.character(res$contrast),
      Estimate   = sprintf("%.3f", res$estimate),
      SE         = sprintf("%.3f", res$SE),
      `Lower CI` = sprintf("%.3f", res$lower.CL),
      `Upper CI` = sprintf("%.3f", res$upper.CL),
      `p-value`  = format.pval(res$p.value, digits = 4),
      check.names = FALSE
    )
    
    colnames(out_df)[4] <- sprintf("Lower %d%%", pct)
    colnames(out_df)[5] <- sprintf("Upper %d%%", pct)
    
    datatable(
      out_df, 
      options = list(
        dom = 't', 
        paging = FALSE, 
        ordering = FALSE,
        columnDefs = list(list(className = 'dt-center', targets = "_all"))
      ), 
      rownames = FALSE
    )
  })
  
  # --- TAB 2: Tipping Point Sensitivity Logic ---
  tipping_data <- eventReactive(input$run_tp_btn, {
    showNotification("Running tipping point sensitivity scan...", type = "message", duration = 3)
    run_tipping_point(trial_data, delta_range = seq(0, 5, by = 0.5))
  }, ignoreNULL = FALSE)
  
  output$tipping_metric <- renderUI({
    df <- tipping_data()
    req(nrow(df) > 0)
    
    tip_row <- df %>% filter(!significant) %>% slice(1)
    if (nrow(tip_row) > 0) {
      div(
        class = "alert alert-warning p-2 text-center",
        tags$b(sprintf("Tipping Point reached at δ = %.1f", tip_row$delta)),
        tags$p(style = "margin: 0; font-size: 0.85rem;", sprintf("Treatment difference becomes %.2f (p = %.4f).", tip_row$estimate, tip_row$p_value))
      )
    } else {
      div(
        class = "alert alert-success p-2 text-center",
        tags$b("Highly Robust (No Tipping Point)"),
        tags$p(style = "margin: 0; font-size: 0.85rem;", "Treatment effect remained statistically significant across all tested δ values (0 to 5).")
      )
    }
  })
  
  output$tipping_plot <- renderPlotly({
    df <- tipping_data()
    req(nrow(df) > 0)
    
    p <- ggplot(df, aes(x = delta, y = estimate)) +
      geom_line(color = "#0d6efd", linewidth = 1) +
      geom_point(aes(color = significant), size = 2.8) +
      geom_ribbon(aes(ymin = lower_cl, ymax = upper_cl), alpha = 0.15, fill = "#0d6efd") +
      geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
      scale_color_manual(values = c("TRUE" = "#198754", "FALSE" = "#dc3545"), labels = c("Significant (p < 0.05)", "Non-significant")) +
      labs(
        x = "Delta Penalty on Dropouts (δ)",
        y = "Difference (Active - Placebo)",
        color = ""
      ) +
      theme_minimal(base_size = 12) +
      theme(
        axis.title.x = element_text(margin = margin(t = 10), face = "bold", size = 11),
        axis.title.y = element_text(margin = margin(r = 10), face = "bold", size = 11),
        legend.position = "bottom"
      )
    
    ggplotly(p) %>%
      layout(
        legend = list(orientation = "h", x = 0.25, y = -0.2),
        margin = list(l = 60, r = 20, t = 20, b = 60)
      )
  })
  
  output$tipping_table <- renderDT({
    df <- tipping_data()
    req(nrow(df) > 0)
    
    tbl <- df %>%
      mutate(
        `Delta (δ)` = delta,
        Estimate = sprintf("%.2f", estimate),
        `95% CI` = sprintf("[%.2f, %.2f]", lower_cl, upper_cl),
        `p-value` = format.pval(p_value, digits = 3),
        Significant = if_else(significant, "Yes", "No")
      ) %>%
      select(`Delta (δ)`, Estimate, `95% CI`, `p-value`, Significant)
    
    datatable(
      tbl, 
      options = list(
        pageLength = 6, 
        dom = 'tp',
        columnDefs = list(list(className = 'dt-center', targets = "_all"))
      ), 
      rownames = FALSE
    )
  })
}

shinyApp(ui, server)