# 1. Libraries
library(shiny)
library(ggplot2)
library(dplyr)
library(readr)
library(sf)
library(tidyverse)
library(brms)        
library(shinycssloaders)
library(zoo)       
library(lubridate)
library(shinyBS)
library(plotly)

# 2. Load Model
# Ensure bhm.rds is in the same folder
if (file.exists("bhm.rds")) {
  bhm_results <- readRDS("bhm.rds")
  bhm_model <- bhm_results[["2020_to_2022"]]
  
  re_list <- ranef(bhm_model, summary = TRUE)
  re_county <- ranef(bhm_model)$county
  re_year   <- ranef(bhm_model)$year
  
  county_re_2020_22 <- tibble(
    county   = dimnames(re_county)[[1]],
    b_county = as.numeric(re_county[, "Estimate", "Intercept"])
  )
  
  year_re_2020_22 <- tibble(
    year   = dimnames(re_year)[[1]],
    b_year = as.numeric(re_year[, "Estimate", "Intercept"])
  )
  
  best_county  <- county_re_2020_22 %>% slice_max(b_county, n = 1)
  worst_county <- county_re_2020_22 %>% slice_min(b_county, n = 1)
  
  best_year  <- year_re_2020_22 %>% slice_max(b_year, n = 1)
  worst_year <- year_re_2020_22 %>% slice_min(b_year, n = 1)
  
  county_levels <- levels(bhm_model$data$county)
  
  best_county_name  <- best_county$county[1]
  worst_county_name <- worst_county$county[1]
  
  best_year_value   <- as.integer(best_year$year[1])
  worst_year_value  <- as.integer(worst_year$year[1])
} else {
  # Fallback for UI testing if model missing
  county_levels <- c("BACON", "LAURENS")
  best_county_name <- "LAURENS"
  worst_county_name <- "BACON"
  best_year_value <- 2020
  worst_year_value <- 2021
}

# 3. Define  Weather Summary Function
generate_weather_summary_fast <- function(weather_full, target_date, user_year, unit_type = "us") {
  
  weather_full <- weather_full %>%
    mutate(date = as.Date(date))
  
  if (unit_type == "us") {weather_full <- weather_full %>%
    mutate(tmx = (tmx - 32) * 5/9,  
           tmn = (tmn - 32) * 5/9,
           rainfall = rainfall * 25.4)
  }
  
  weather_full <- weather_full %>%
    mutate(ave = (tmx + tmn) / 2,
           date = as.Date(date),
           year = lubridate::year(date),
           ref_date = as.Date(paste0(user_year, "-", target_date)))
  
  
  all_weeks <- tibble(i = 2:7) %>%
    mutate(start_offset = lubridate::days(i * 7 - 1))
  
  weather_expanded <- weather_full %>%
    crossing(all_weeks) %>%
    mutate(start_date = ref_date - start_offset,
           end_date = ref_date)
  
  weather_filtered <- weather_expanded %>%
    filter(date >= start_date & date <= end_date)
  
  if (nrow(weather_filtered) == 0) {
    return(NULL)
  }
  
  weather_filtered <- weather_filtered %>%
    group_by(i) %>%
    arrange(date, .by_group = TRUE) %>%
    mutate(roll1 = rollsum(rainfall, 1, fill = NA, align = "right"),
           roll2 = rollsum(rainfall, 2, fill = NA, align = "right"),
           roll3 = rollsum(rainfall, 3, fill = NA, align = "right"),
           roll4 = rollsum(rainfall, 4, fill = NA, align = "right")) %>%
    summarise(MaxT = mean(tmx, na.rm = TRUE),
              MinT = mean(tmn, na.rm = TRUE),
              AveT = mean(ave, na.rm = TRUE),
              Rainfall = sum(rainfall, na.rm = TRUE),
              d1d = sum(roll1 <= 0.25, na.rm = TRUE),
              d2d = sum(roll2 <= 0.25, na.rm = TRUE),
              d3d = sum(roll3 <= 0.25, na.rm = TRUE),
              d4d = sum(roll4 <= 0.25, na.rm = TRUE),
              .groups = "drop")
  
  final <- weather_filtered %>%
    pivot_wider(names_from = i,
                values_from = c(MaxT, MinT, AveT, Rainfall, d1d, d2d, d3d, d4d),
                names_glue = "{.value}.{i}wk")
  
  return(final)
}


# 4. UI
ui <- fluidPage(
  
  titlePanel(title = div(
    style = "display: flex; align-items: center; gap: 10px;",
    span("🥜 Aflatoxin Risk (PGT20, %) Prediction", style = "font-weight: bold; font-size: 24px;")
  )),
  tags$head(
    tags$title("PGT20 Aflatoxin Risk Predictor"),
    tags$style(HTML(".btn-predict { background-color: #0021A5; color: white; border-color: #0021A5; font-weight: bold; margin-top: 10px; } .well { background-color: #f8f9fa; padding: 15px; border-radius: 8px; margin-top: 20px; box-shadow: 0px 0px 5px #ccc; } .shiny-output-error-validation { color: red; } "))
  ),
  
  # Ensure you have peanuticon.jpg in www folder or working directory
  # tags$img(src = "peanuticon.jpg", style = "position: absolute; top: 10px; right: 20px; width: 80px; height: auto;"),
  
  tabsetPanel(
    tabPanel("About the Tool",
             mainPanel(
               tags$div(class = "well",
                        tags$h3("What is PGT20?", style = "color: #0021A5;"),
                        tags$p(tags$b("PGT20"), " refers to the predicted percentage of peanut loads expected to exceed ",
                               tags$b("20 parts per billion (ppb)"), " of aflatoxin, the U.S. regulatory limit."),
                        
                        tags$h3("How It Works", style = "color: #0021A5;"),
                        tags$p("This tool uses a validated ",
                               tags$b("Bayesian Hierarchical Model"),
                               " trained on weather and contamination data from Georgia (2016 - 2023)."),
                        tags$ul(
                          tags$li("It summarizes daily weather data from 2 to 7 weeks before your selected harvest date."),
                          tags$li("Applies spatial and yearly random effects based on historical patterns."),
                          tags$li("Simulates risk under two scenarios:"),
                          tags$ul(
                            tags$li(tags$b("Lower Risk:"), " typical lower-risk year and location."),
                            tags$li(tags$b("Higher Risk:"), " worst-case historical combination of county and year.")
                          )
                        ),
                        
                        tags$h3("How to Use the Tool", style = "color: #0021A5;"),
                        tags$ol(
                          tags$li("Download the example CSV if unsure about the file format (See ", tags$b("Weather Data Help"), " Tap)."),
                          tags$li("Upload your own daily weather file."),
                          tags$li("Enter the target harvest year and harvest date."),
                          tags$li("Click ", tags$b("Run Prediction"), " to generate:")
                        ),
                        tags$ul(
                          tags$li("Mean predicted aflatoxin risk (PGT20)"),
                          tags$li("95% credible interval (CI)"),
                          tags$li("Full prediction range (Min - Max from 4000 draws)"),
                          tags$li("Daily risk trend in the 15 days before harvest")
                        ),
                        # tags$img(src = "workflow.png", width = "100%", style = "margin-top: 20px; border-radius: 8px;"),
                        
                        tags$hr(),
                        tags$h4("Need Help or Found a Bug?", style = "color: #C00000;"),
                        tags$p("Please reach out to ", 
                               tags$a(href = "mailto:brymz@ufl.edu", "Zack Brym (brymz@ufl.edu)", target = "_blank"),
                               " for any issues, feedback, or support."),
                        tags$small("Tool maintained by the UF agroecology lab")))), 
    
    tabPanel("Upload & Predict",
             sidebarLayout(
               sidebarPanel(
                 h4("Upload Your Weather Data", style = "color: #0021A5; font-weight: bold;"),
                 fileInput("weather_file", label = tagList("Upload CSV", tags$span(icon("info-circle"), id = "file_help", style = "color: #007BFF; cursor: pointer;")), accept = ".csv"),
                 uiOutput("date_range_ui"),
                 selectInput("unit_type", "Select Units:", choices = c("US (Fahrenheit, inches)" = "us", "Metric (Celsius, mm)" = "metric"), selected = "us"),
                 actionButton("predict", "Run Prediction", class = "btn-predict"),
                 br(), br(),
                 textOutput("note_text"),
                 tags$hr(),
                 tags$h3("How to Interpret the Output", style = "color: #0021A5;"),
                 tags$ul(
                   tags$li(tags$b("95% CI:"), " Most likely range of outcomes."),
                   tags$li(tags$b("Range (Min - Max):"), " Rare outcomes seen across 4000 simulations (around 0.025% probability)."),
                   tags$li(tags$b("Mean:"), " Central tendency of the prediction distribution.")
                 ),
                 uiOutput("pgt20_category_box")
               ),
               mainPanel(
                 tabsetPanel(
                   tabPanel("Risk Trend Over Selected Date Range",
                            withSpinner(plotlyOutput("daily_pgt20_plot", height = "450px"), type = 5, color = "#0021A5", size = 1.2)
                   ),
                   tabPanel("Weather Comparison",
                            withSpinner(plotOutput("weather_comparison_plot", height = "450px"), type = 5, color = "#FA4616", size = 1.2)
                   ),
                   tabPanel("Variable Trends", 
                            withSpinner(plotOutput("variable_trends_plot"), type = 5, color = "#0021A5", size = 1.2)),
                   
                   tabPanel("Prediction Summary",
                            withSpinner(plotOutput("prediction_plot", height = "400px"), type = 5, color = "#FA4616", size = 1.2)
                   )
                 )
               )
             )
    ),
    
    tabPanel("Weather Data Help",
             mainPanel(
               h3("Need Historical Weather Data?", style = "color: #FA4616;"),
               tags$p("Use the UGA Weather Network to retrieve daily data. Manual copy-paste to a CSV is required."),
               tags$ol(style = "font-size:16px;",
                       tags$li("Go to ", tags$a(href = "https://georgiaweather.net", "georgiaweather.net", target = "_blank")),
                       tags$li("Choose a station closest to your field"),
                       tags$li("Click ", tags$strong("Past Data"), " in the sidebar"),
                       tags$li("Select the ", tags$strong("Historical"), " tab and set a 64+ day range"),
                       tags$li("Copy the data into Excel and save it as", tags$strong(".csv File"))
               ),
               tags$hr(),
               h5("Need an example?"),
               downloadButton("download_example", "Download Example Weather Data", class = "btn btn-info"),
               tags$hr(),
               # tags$img(src = "weatherdownload.png", width = "50%", style = "margin-top: 20px; border: 1px solid #ccc; border-radius: 8px;"),
               tags$hr(),
               tags$br(),
               tags$p(tags$strong("Required Columns in CSV:"), " date (YYYY-MM-DD), daily maximum temperature, daily minimum temperature, daily rainfall"),
               tags$p("Units: Fahrenheit/inches for US, or Celsius/mm for Metric")
             )
    )
  )
)

server <- function(input, output, session) {
  
  bsTooltip(id = "file_help",
            title = "Must have columns: date, tmx, tmn, rainfall.",
            placement = "right",
            trigger = "hover")
  
  user_weather <- reactive({
    req(input$weather_file)
    
    # 1. SMART HEADER DETECTION (Header Sniffer)
    # Skips metadata rows to find the real header containing Temp/Rain keywords
    first_lines <- readLines(input$weather_file$datapath, n = 5)
    skip_rows <- 0
    
    for (i in 1:length(first_lines)) {
      line_lower <- tolower(first_lines[i])
      # Check if line contains keywords for Temp AND Rain
      if (grepl("max|min|temp|tmx", line_lower) && grepl("rain|precip|prcp", line_lower)) {
        skip_rows <- i - 1
        break
      }
    }
    
    # 2. READ FILE
    # Read as characters to safely handle types
    raw_data <- suppressMessages(read_csv(input$weather_file$datapath, 
                                          skip = skip_rows, 
                                          show_col_types = FALSE, 
                                          col_types = cols(.default = "c")))
    
    # 3. COLUMN MAPPING (STRICT ORDER - FIX AS REQUESTED)
    # 1: Date, 2: MaxT, 3: MinT, 4: Rain
    # If users follow instructions, this order is guaranteed.
    
    if (ncol(raw_data) < 4) {
      showNotification("Error: File must have at least 4 columns (Date, Max, Min, Rain).", type = "error")
      return(NULL)
    }
    
    date_idx <- 1
    tmx_idx  <- 2
    tmn_idx  <- 3
    rain_idx <- 4
    
    # 4. CONSTRUCT CLEAN DATAFRAME
    clean_data <- tibble(
      raw_date = raw_data[[date_idx]],
      tmx = as.numeric(raw_data[[tmx_idx]]),
      tmn = as.numeric(raw_data[[tmn_idx]]),
      rainfall = as.numeric(raw_data[[rain_idx]])
    )
    
    # 5. ROBUST DATE PARSING
    # Remove Timezone abbreviations
    clean_data$raw_date <- str_remove(clean_data$raw_date, "\\s+[A-Z]{3}$")
    
    # Try multiple formats
    parsed_dates <- lubridate::parse_date_time(
      clean_data$raw_date,
      orders = c("ymd", "mdy", "dmy", "ymd HMS", "mdy HMS", "d-b-y", "d-B-y", "mdy IM p"),
      quiet = TRUE
    )
    
    clean_data$date <- as.Date(parsed_dates)
    
    # Filter valid rows
    clean_data <- clean_data %>% 
      filter(!is.na(date)) %>%
      select(date, tmx, tmn, rainfall)
    
    if (nrow(clean_data) == 0) {
      showNotification("Error: Date parsing failed. Check file format.", type = "error")
      return(NULL)
    }
    
    return(clean_data)
  })
  
  output$pgt20_category_box <- renderUI({
    tags$div(
      style = "border: 2px solid #0021A5; padding: 15px; border-radius: 10px; background-color: #f8f9fa; margin-top: 20px;",
      tags$h4("Interpreting PGT20 Values", style = "color: #0021A5; font-weight: bold;"),
      tags$ul(
        tags$li(tags$b("Low Risk (< 8.9 %): "), "Contamination unlikely. Proceed with harvest schedule."),
        tags$li(tags$b("Moderate Risk (8.9 - 17.4 %): "), "Elevated concern. Consider scouting and weather monitoring."),
        tags$li(tags$b("High Risk (> 17.4 %): "), "Potential aflatoxin outbreak. Consider early harvest, irrigation, or segregation strategies.")
      ),
      tags$p(style = "font-size: 12px; margin-top: 10px; color: #6c757d;",
             "These thresholds are based on historical observations and model behavior.")
    )
  })
  
  
  
  output$date_range_ui <- renderUI({
    req(user_weather())
    date_range <- range(user_weather()$date, na.rm = TRUE)
    max_days <- 30
    
    dateRangeInput("custom_date_range", "Select Date Range:",
                   start = date_range[2] - min(max_days, as.numeric(diff(date_range))),
                   end = date_range[2],
                   min = date_range[1],
                   max = date_range[2])
  })
  
  weather_summary <- eventReactive(input$predict, {
    
    req(user_weather())
    harvest_full_date <- input$custom_date_range[2]
    user_year <- lubridate::year(harvest_full_date)
    earliest_needed_date <- harvest_full_date - 49
    
    if (min(user_weather()$date, na.rm = TRUE) > earliest_needed_date) {
      showNotification("Your data must include at least 7 weeks before the end date.", type = "error")
      return(NULL)
    }
    
    generate_weather_summary_fast(
      weather_full = user_weather(),
      target_date = format(harvest_full_date, "%m-%d"),
      user_year = user_year,
      unit_type = input$unit_type
    )
  })
  
  
  
  # first tap #
  daily_transition <- eventReactive(input$predict, {
    req(user_weather(), input$custom_date_range)
    date_seq <- seq(input$custom_date_range[1], input$custom_date_range[2], by = "day")
    results <- list()
    
    withProgress(message = "Predicting aflatoxin risk...", value = 0, {
      for (i in seq_along(date_seq)) {
        target_date <- date_seq[i]
        weather_summary_i <- generate_weather_summary_fast(
          weather_full = user_weather(),
          target_date  = format(target_date, "%m-%d"),
          user_year    = lubridate::year(target_date),
          unit_type    = input$unit_type
        )
        
        if (!is.null(weather_summary_i)) {
          lower_data <- weather_summary_i %>%
            mutate(
              county = factor(best_county_name,  levels = county_levels),
              year   = best_year_value
            )
          
          worst_data <- weather_summary_i %>%
            mutate(
              county = factor(worst_county_name, levels = county_levels),
              year   = worst_year_value
            )
          
          if (exists("bhm_model")) {
            preds_lower <- posterior_epred(bhm_model, newdata = lower_data, allow_new_levels = FALSE)
            preds_worst <- posterior_epred(bhm_model, newdata = worst_data, allow_new_levels = FALSE)
          } else {
            # Dummy prediction for UI testing
            preds_lower <- rnorm(4000, 5, 2)
            preds_worst <- rnorm(4000, 25, 5)
          }
          
          df_lower <- tibble(
            Date     = target_date,
            Scenario = "Higher Risk",
            PGT20    = as.vector(preds_lower)
          )
          
          df_worst <- tibble(
            Date     = target_date,
            Scenario = "Lower Risk",
            PGT20    = as.vector(preds_worst)
          )
          
          # append at end of list, no gaps
          results[[length(results) + 1]] <- bind_rows(df_lower, df_worst)
        }
        
        incProgress(1 / length(date_seq))
      }
    })
    
    # If nothing to bind, return an empty tibble instead of error
    if (length(results) == 0) {
      return(tibble(
        Date     = as.Date(character()),
        Scenario = character(),
        Mean     = numeric(),
        Lower    = numeric(),
        Upper    = numeric()
      ))
    }
    
    full_draws <- bind_rows(results) %>%
      mutate(PGT20 = pmin(pmax(PGT20, 0), 100))
    
    full_draws %>%
      group_by(Date, Scenario) %>%
      summarise(
        Mean  = mean(PGT20),
        Lower = quantile(PGT20, 0.025),
        Upper = quantile(PGT20, 0.975),
        .groups = "drop"
      )
  })
  
  # --- NATIVE PLOTLY IMPLEMENTATION TO FIX CRASH ---
  output$daily_pgt20_plot <- renderPlotly({
    preds <- daily_transition()
    
    validate(
      need(
        nrow(preds) > 0,
        "No valid predictions for the selected date range. 
Make sure your weather file includes at least 7 weeks before the end date."
      )
    )
    
    # 1. Prepare Data & Tooltip
    preds_long <- preds %>%
      mutate(
        Scenario = factor(Scenario, levels = c("Lower Risk", "Higher Risk"),
                          labels = c("Lower Risk", "Higher Risk")),
        tooltip_text = paste0(
          "Date: ", Date, "\n",
          "Scenario: ", Scenario, "\n",
          "Mean: ", round(pmin(pmax(Mean, 0), 100), 1), "%\n",
          "95% CI: ", round(Lower, 1), "-", round(Upper, 1), "%"
        )
      )
    
    # 2. Define Colors
    risk_colors <- c("Lower Risk" = "#0021A5", "Higher Risk" = "#FA4616")
    
    # 3. Build Native Plotly Graph
    p <- plot_ly(data = preds_long, x = ~Date, colors = risk_colors) %>%
      group_by(Scenario) %>%
      
      # Add Ribbons
      add_ribbons(ymin = ~Lower, ymax = ~Upper,
                  color = ~Scenario,
                  line = list(color = 'transparent'),
                  opacity = 0.2,
                  hoverinfo = "skip",
                  showlegend = FALSE) %>%
      
      # Add Lines and Points
      add_trace(y = ~Mean, 
                color = ~Scenario,
                type = 'scatter', 
                mode = 'lines+markers',
                text = ~tooltip_text,
                hoverinfo = "text",
                line = list(width = 3),
                marker = list(size = 6)) %>%
      
      # Layout
      layout(
        title = list(
          text = paste0("PGT20 Risk Trend Over Selected Period",
                        "<br><sup>Selected Range: ", input$custom_date_range[1],
                        " to ", input$custom_date_range[2], "</sup>"),
          y = 0.95
        ),
        xaxis = list(title = "Date"),
        yaxis = list(title = "Predicted PGT20 (%) (± 95% CI)", range = c(-1, 110)),
        legend = list(title = list(text = "Risk Scenario"), 
                      orientation = "h", x = 0.5, xanchor = "center", y = 1.1),
        hovermode = "closest"
      )
    
    p
  })
  
  # second tap#
  output$weather_comparison_plot <- renderPlot({
    req(user_weather(), input$custom_date_range)
    
    user_end <- input$custom_date_range[2]
    
    user_df <- user_weather() %>%
      mutate(date = as.Date(date),
             year = lubridate::year(date)) %>%
      filter(year == lubridate::year(input$custom_date_range[2])) %>%  
      mutate(tmx = if (input$unit_type == "us") (tmx - 32) * 5/9 else tmx,
             tmn = if (input$unit_type == "us") (tmn - 32) * 5/9  else tmn,
             rainfall = if (input$unit_type == "us") rainfall * 25.4 else rainfall,
             totalrain = cumsum(rainfall),
             source = "User")
    
    worst_end <- as.Date("2019-11-30")  
    
    # Check if worst case file exists
    if(file.exists("laurens.ga.2019.csv")) {
      worst_df <- read_csv("laurens.ga.2019.csv", skip = 1, show_col_types = FALSE) %>%
        rename(date = 1, tmx = 2, tmn = 3, rainfall = 4) %>%
        mutate(tmx = (tmx - 32) * 5/9,  
               tmn = (tmn - 32) * 5/9,
               rainfall = rainfall * 25.4,
               totalrain = cumsum(rainfall), 
               md = format(as.Date(date, format = "%m/%d/%Y"), "%m-%d"),  
               source = "Worst Case") %>%
        filter(!is.na(tmx) & !is.na(tmn)) %>%
        mutate(year = lubridate::year(user_end), 
               date = as.Date(paste0(year, "-", md))) %>%
        select(date, tmx, tmn, rainfall,totalrain, source)
      
      p1 <- ggplot() +
        geom_ribbon(data = worst_df, aes(x = date, ymin= tmn, ymax = tmx, fill = "Worst Case"), alpha = 0.5)+
        geom_line(data = worst_df, aes(x = date,y = tmx, group = source), color = "black",  linetype = "dashed") +
        geom_line(data = worst_df, aes(x = date,y = tmn, group = source), color = "black", linetype = "dashed") +
        geom_ribbon(data = user_df, aes(x = date, ymin= tmn, ymax = tmx, fill = "Your Data"), alpha = 0.7)+
        geom_line(data = user_df, aes(x = date,y = tmx, group = source), color = "#de2d26",  linetype = "solid") +
        geom_line(data = user_df, aes(x = date,y = tmn, group = source), color = "#de2d26", linetype = "solid") +
        scale_fill_manual(name = "Temperature Range", 
                          values = c("Worst Case" = "gray80", "Your Data" = "#fee0d2")) +
        
        labs(x = "", y = "Temperature (°C)") +
        theme_bw()+
        theme(axis.title.x = element_blank(),
              legend.position = "top",
              axis.title.y = element_text(family = "Arial", size = 12),
              axis.text.x = element_text(family = "Arial", size = 12, vjust = 0.3),
              axis.text.y = element_text(family = "Arial", size = 12),
              strip.placement='outside',
              strip.text = element_text(family = "Arial", size = 12),
              plot.title = element_text(family = "Arial",size=12)) +
        scale_y_continuous(limits=c(-5, 45))
      
      
      p2 <- ggplot() +
        
        geom_area(data = user_df, aes(x = date, y = totalrain, fill = "Your Data"), color = "#de2d26", 
                  position = "dodge", alpha = 0.5) +
        geom_area(data = worst_df, aes(x = date, y = totalrain, fill = "Worst Case"), color = "black",  linetype = "dashed",
                  position = "dodge", alpha = 0.5) +
        
        scale_fill_manual(name = "Total Rainfall Range", 
                          values = c("Worst Case" = "gray80", "Your Data" = "#fee0d2")) +
        labs(x = "", y = "Rainfall (mm)") +
        theme_bw()+
        theme(axis.title.x = element_blank(),
              legend.position = "top",
              axis.title.y = element_text(family = "Arial", size = 12),
              axis.text.x = element_text(family = "Arial", size = 12, vjust = 0.3),
              axis.text.y = element_text(family = "Arial", size = 12),
              strip.placement='outside',
              strip.text = element_text(family = "Arial", size = 12),
              plot.title = element_text(family = "Arial",size=12))
      
      patchwork::wrap_plots(p1, p2, ncol = 1)
    } else {
      # Fallback if no comparison file
      ggplot(user_df, aes(x=date)) + 
        geom_line(aes(y=tmx, color="Max T")) +
        geom_line(aes(y=tmn, color="Min T")) +
        labs(title="User Data (Comparison file missing)", y="Temp C")
    }
  })
  
  ###################################################################################
  
  output$variable_trends_plot <- renderPlot({
    req(user_weather(), input$custom_date_range)
    date_seq <- seq(input$custom_date_range[1], input$custom_date_range[2], by = "day")
    
    weather_trends <- map_dfr(date_seq, function(target_date) {
      weather_summary_i <- generate_weather_summary_fast(
        weather_full = user_weather(),
        target_date = format(target_date, "%m-%d"),
        user_year = lubridate::year(target_date),
        unit_type = input$unit_type
      )
      
      if (is.null(weather_summary_i)) {
        return(tibble(Date = target_date, Ave.3wk = NA, d4d.3wk = NA))
      }
      
      tibble(
        Date = target_date,
        `Ave.3wk` = weather_summary_i$AveT.3wk,
        `d4d.3wk` = weather_summary_i$d4d.3wk
      )
    })
    
    weather_trends_long <- weather_trends %>%
      pivot_longer(cols = c(`Ave.3wk`, `d4d.3wk`), names_to = "Variable", values_to = "Value")
    
    facet_labels <- c(
      `Ave.3wk` = "Average temperature over 3 weeks (°C)",
      `d4d.3wk` = "Cumulative dry days over 3 weeks")
    
    ggplot(weather_trends_long, aes(x = Date, y = Value, color = Variable)) +
      geom_line(size = 1) +
      geom_point(size = 2) +
      facet_wrap(~Variable, scales = "free_y", ncol = 1, labeller = labeller(Variable = facet_labels)) +
      labs(
        title = "Weather Variables Trends Before Harvest",
        x = "Date",
        y = NULL
      ) +
      theme_minimal() +
      scale_color_brewer(palette="Set1") +
      theme(legend.position = "none")
  })
  
  #################################################################################
  # Third tap#
  
  predictions <- eventReactive(input$predict, {
    req(weather_summary())
    
    lower_data <- weather_summary() %>%
      mutate(
        county = factor(best_county_name,  levels = county_levels),
        year   = best_year_value
      )
    
    worst_data <- weather_summary() %>%
      mutate(
        county = factor(worst_county_name, levels = county_levels),
        year   = worst_year_value
      )
    
    if (exists("bhm_model")) {
      preds_lower <- posterior_epred(bhm_model, newdata = lower_data, allow_new_levels = FALSE)
      preds_worst <- posterior_epred(bhm_model, newdata = worst_data, allow_new_levels = FALSE)
    } else {
      # Dummy for testing
      preds_lower <- rnorm(4000, 5, 2)
      preds_worst <- rnorm(4000, 25, 5)
    }
    
    if (anyNA(c(preds_lower, preds_worst)) ||
        length(preds_lower) == 0 || length(preds_worst) == 0) {
      showNotification("Error: Prediction returned invalid or missing values.", type = "error")
      return(NULL)
    }
    
    tibble(
      PGT20    = c(as.vector(preds_lower), as.vector(preds_worst)),
      Scenario = rep(c("Higher Risk", "Lower Risk"),
                     each = ncol(preds_lower) * nrow(preds_lower))
    ) %>%
      mutate(PGT20 = pmin(pmax(PGT20, 0), 100))
  })
  
  
  output$prediction_plot <- renderPlot({
    req(predictions())
    preds <- predictions()
    
    summary_df <- preds %>%
      group_by(Scenario) %>%
      summarise(Mean = mean(PGT20), Lower = quantile(PGT20, 0.025),
                Upper = quantile(PGT20, 0.975), Min = min(PGT20), Max = max(PGT20)) %>%
      mutate(Mean = pmin(pmax(Mean, 0), 100), Lower = pmin(pmax(Lower, 0), 100),
             Upper = pmin(pmax(Upper, 0), 100), Min = pmin(pmax(Min, 0), 100), Max = pmin(pmax(Max, 0), 100))
    
    ggplot(preds, aes(x = Scenario, y = PGT20, fill = Scenario)) +
      geom_boxplot(color = "gray30", alpha = 0.6, width = 0.4, outlier.shape = 16, outlier.size = 1) +
      stat_summary(fun = mean, geom = "point", shape = 21, size = 3, fill = "white", color = "black") +
      #geom_jitter(width = 0.2, alpha = 0.08, size = 0.6, color = "black") +
      geom_text(data = summary_df,
                aes(x = Scenario, y = Lower + 25,
                    label = paste0("Avg: ", round(Mean, 1), "%\n",
                                   "95% CI: ", round(Lower, 1), "-", round(Upper, 1), "%\n",
                                   "Range: ", round(Min, 1), "-", round(Max, 1), "%")),
                inherit.aes = FALSE, hjust = 1.1, vjust = -0.5, size = 4, fontface = "bold") +
      
      
      scale_fill_manual(values = c("Lower Risk" = "#0021A5", "Higher Risk" = "#FA4616")) +
      labs(title = paste0("Predicted Aflatoxin Risk on ", format(input$custom_date_range[2], "%B %d, %Y")),
           y = "Predicted PGT20 (%)", x = NULL) +
      scale_y_continuous(limits = c(0, max(summary_df$Max) + 5)) +
      theme_minimal() +
      theme(text = element_text(size = 16),
            plot.title = element_text(hjust = 0.5, face = "bold"),
            legend.position = "none")
  })
  
  
  output$download_example <- downloadHandler(
    filename = function() { paste0("example_weather_data.csv") },
    content = function(file) {
      example_data <- tibble(
        date = seq(as.Date("2020-06-01"), as.Date("2023-09-30"), by = "day"),
        tmx = runif(1217, 85, 100),
        tmn = runif(1217, 65, 80),
        rainfall = runif(1217, 0, 2)
      )
      write_csv(example_data, file)
    }
  )
}

# 6. Launch
shinyApp(ui = ui, server = server)
