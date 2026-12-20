# AECOPD 30-day Unplanned Readmission Risk Calculator
#
# User-facing model names:
#   Admission Model
#   Discharge Model
#
# Coefficients:
#   Rubin-pooled beta coefficients
#
# ============================================================


# ------------------------------------------------------------
# 1. Load required package
# ------------------------------------------------------------

# Packages are installed during deployment; do not install packages
# every time the hosted application starts.
library(shiny)


# ------------------------------------------------------------
# 2. Locate and load model parameters
# ------------------------------------------------------------

# When launched from RStudio, use the directory containing app.R.
# On hosted services, getwd() is the deployed application directory.
active_app_file <- ""

if (requireNamespace("rstudioapi", quietly = TRUE)) {
  active_app_file <- tryCatch(
    rstudioapi::getActiveDocumentContext()$path,
    error = function(e) ""
  )
}

if (
  length(active_app_file) == 1 &&
  !is.na(active_app_file) &&
  nzchar(active_app_file) &&
  file.exists(active_app_file) &&
  basename(active_app_file) == "app.R"
) {
  app_dir <- dirname(
    normalizePath(
      active_app_file,
      winslash = "/",
      mustWork = TRUE
    )
  )
} else {
  app_dir <- normalizePath(
    getwd(),
    winslash = "/",
    mustWork = TRUE
  )
}

parameter_file <- file.path(
  app_dir,
  "model_parameters.rds"
)

if (!file.exists(parameter_file)) {
  stop(
    paste0(
      "Cannot find model_parameters.rds.\n",
      "Please place model_parameters.rds in the same folder as app.R.\n",
      "Current application directory: ",
      app_dir
    )
  )
}

model_parameters <- tryCatch(
  readRDS(parameter_file),
  error = function(e) {
    stop(
      "Failed to read model_parameters.rds: ",
      conditionMessage(e)
    )
  }
)

required_parameter_names <- c(
  "Admission_Model",
  "Discharge_Model",
  "variable_info",
  "ADL_variable"
)

missing_parameters <- setdiff(
  required_parameter_names,
  names(model_parameters)
)

if (length(missing_parameters) > 0) {
  stop(
    paste0(
      "Missing model parameters: ",
      paste(missing_parameters, collapse = ", ")
    )
  )
}

model_admission <- model_parameters$Admission_Model

model_discharge <- model_parameters$Discharge_Model

variable_info <- model_parameters$variable_info

adl_name <- model_parameters$ADL_variable


# ------------------------------------------------------------
# 3. Validate model parameter structure
# ------------------------------------------------------------

check_model_parameters <- function(
    model,
    model_name
) {
  
  required_fields <- c(
    "beta",
    "terms",
    "xlevels",
    "contrasts",
    "predictors"
  )
  
  missing_fields <- setdiff(
    required_fields,
    names(model)
  )
  
  if (length(missing_fields) > 0) {
    stop(
      paste0(
        model_name,
        " is missing: ",
        paste(missing_fields, collapse = ", ")
      )
    )
  }
  
  if (length(model$beta) == 0 ||
      any(!is.finite(model$beta))) {
    
    stop(
      paste(model_name, "has invalid regression coefficients.")
    )
  }
  
  if (is.null(model$terms) ||
      length(model$predictors) == 0) {
    
    stop(
      paste(model_name, "has invalid model terms.")
    )
  }
  
  invisible(TRUE)
}


check_model_parameters(
  model_admission,
  "Admission Model"
)

check_model_parameters(
  model_discharge,
  "Discharge Model"
)


expected_predictors_admission <- c(
  "age",
  "gender",
  "copd_adm_group",
  "cor_pulmonale",
  "NLR"
)

expected_predictors_discharge <- c(
  expected_predictors_admission,
  "com_infection",
  adl_name
)


if (!setequal(
  model_admission$predictors,
  expected_predictors_admission
)) {
  
  stop(
    paste0(
      "Admission Model predictors do not match expected variables.\n",
      "Actual: ",
      paste(model_admission$predictors, collapse = ", ")
    )
  )
  
}


if (!setequal(
  model_discharge$predictors,
  expected_predictors_discharge
)) {
  
  stop(
    paste0(
      "Discharge Model predictors do not match expected variables.\n",
      "Actual: ",
      paste(model_discharge$predictors, collapse = ", ")
    )
  )
  
}


required_range_names <- c(
  "age",
  "NLR",
  "ADL"
)

if (!all(required_range_names %in% names(variable_info))) {
  stop("Variable range information is incomplete.")
}


# ------------------------------------------------------------
# 4. Prediction functions
# ------------------------------------------------------------

build_newdata <- function(
    model,
    input
) {
  
  input_values <- list(
    
    age = input$age,
    
    gender = input$gender,
    
    copd_adm_group = input$copd_adm_group,
    
    cor_pulmonale = input$pulmonary_heart_disease,
    
    NLR = input$NLR,
    
    com_infection = input$complex_infection
    
  )
  
  input_values[[adl_name]] <- input$adl_score
  
  predictors <- model$predictors
  
  xlevels <- model$xlevels
  
  newdata_list <- lapply(
    
    predictors,
    
    function(variable) {
      
      value <- input_values[[variable]]
      
      if (is.null(value) ||
          length(value) != 1 ||
          is.na(value)) {
        
        stop(
          paste(
            "Missing input variable:",
            variable
          )
        )
        
      }
      
      if (variable %in% names(xlevels)) {
        
        value <- factor(
          as.character(value),
          levels = xlevels[[variable]]
        )
        
        if (is.na(value)) {
          
          stop(
            paste(
              "Invalid category for variable:",
              variable
            )
          )
          
        }
        
        return(value)
        
      }
      
      value <- suppressWarnings(
        as.numeric(value)
      )
      
      if (length(value) != 1 ||
          !is.finite(value)) {
        
        stop(
          paste(
            "Invalid numeric input:",
            variable
          )
        )
        
      }
      
      value
      
    }
    
  )
  
  names(newdata_list) <- predictors
  
  as.data.frame(
    newdata_list,
    check.names = FALSE
  )
  
}


calculate_risk <- function(
    model,
    newdata
) {
  
  X <- stats::model.matrix(
    model$terms,
    data = newdata,
    contrasts.arg = model$contrasts,
    xlev = model$xlevels
  )
  
  beta <- model$beta
  
  if (!setequal(
    colnames(X),
    names(beta)
  )) {
    
    stop(
      paste0(
        "Model matrix and pooled coefficients do not match.\n",
        "Model matrix: ",
        paste(colnames(X), collapse = ", "),
        "\nCoefficients: ",
        paste(names(beta), collapse = ", ")
      )
    )
    
  }
  
  X <- X[
    ,
    names(beta),
    drop = FALSE
  ]
  
  linear_predictor <- as.numeric(
    X %*% beta
  )
  
  predicted_probability <- stats::plogis(
    linear_predictor
  )
  
  if (!is.finite(predicted_probability) ||
      predicted_probability < 0 ||
      predicted_probability > 1) {
    
    stop("Invalid predicted probability.")
    
  }
  
  list(
    linear_predictor = linear_predictor,
    probability = predicted_probability
  )
  
}


# ------------------------------------------------------------
# 5. User interface
# ------------------------------------------------------------

ui <- fluidPage(
  
  tags$head(
    
    tags$title(
      "AECOPD 30-day Unplanned Readmission Risk Calculator"
    ),
    
    tags$style(
      
      HTML("

        body {
          background-color: #f5f7fa;
          font-family: Arial, sans-serif;
        }

        .main-header {
          background-color: #20364b;
          color: white;
          padding: 24px;
          border-radius: 8px;
          margin-bottom: 22px;
        }

        .calculator-panel {
          background-color: white;
          padding: 22px;
          border-radius: 8px;
          box-shadow: 0 2px 8px rgba(0,0,0,0.06);
        }

        .result-panel {
          background-color: #ffffff;
          padding: 25px;
          border-radius: 8px;
          border: 1px solid #dce3ea;
          margin-top: 15px;
        }

        .risk-number {
          font-size: 42px;
          font-weight: bold;
          color: #20364b;
        }

        .note-text {
          color: #667788;
          font-size: 13px;
        }

        .btn-primary {
          background-color: #20364b;
          border-color: #20364b;
          width: 100%;
        }

        .btn-default {
          width: 100%;
        }

      ")
      
    )
    
  ),
  
  
  # ----------------------------------------------------------
  # Header
  # ----------------------------------------------------------
  
  fluidRow(
    
    column(
      
      width = 12,
      
      div(
        
        class = "main-header",
        
        h2(
          "AECOPD 30-day Unplanned Readmission Risk Calculator"
        ),
        
        p(
          "Clinical prediction tool for 30-day unplanned readmission"
        )
        
      )
      
    )
    
  ),
  
  
  # ----------------------------------------------------------
  # Main layout
  # ----------------------------------------------------------
  
  fluidRow(
    
    # Patient input panel
    
    column(
      
      width = 5,
      
      div(
        
        class = "calculator-panel",
        
        h3("Patient Information"),
        
        
        # Model selection
        
        selectInput(
          
          "model",
          
          "Prediction Model",
          
          choices = c(
            
            "Admission Model" = "admission",
            
            "Discharge Model" = "discharge"
            
          ),
          
          selected = "admission"
          
        ),
        
        hr(),
        
        
        # Age
        
        numericInput(
          
          "age",
          
          "Age (years)",
          
          value = round(variable_info$age$median),
          
          min = variable_info$age$min,
          
          max = variable_info$age$max,
          
          step = 1
          
        ),
        
        
        # Sex
        
        selectInput(
          
          "gender",
          
          "Sex",
          
          choices = c(
            
            "Female" = "0",
            
            "Male" = "1"
            
          ),
          
          selected = "0"
          
        ),
        
        
        # Hospitalization for AECOPD in the previous year
        
        selectInput(
          
          "copd_adm_group",
          
          "Hospitalization for AECOPD in the previous year",
          
          choices = c(
            
            "0" = "0",
            
            "1" = "1",
            
            "≥2" = "≥2"
            
          ),
          
          selected = "0"
          
        ),
        
        
        # Pulmonary heart disease
        
        selectInput(
          
          "pulmonary_heart_disease",
          
          "Pulmonary heart disease",
          
          choices = c(
            
            "No" = "0",
            
            "Yes" = "1"
            
          ),
          
          selected = "0"
          
        ),
        
        
        # NLR
        
        numericInput(
          
          "NLR",
          
          "Neutrophil-to-lymphocyte ratio (NLR)",
          
          value = round(variable_info$NLR$median, 2),
          
          min = variable_info$NLR$min,
          
          max = variable_info$NLR$max,
          
          step = 0.01
          
        ),
        
        
        # Additional predictors
        # Only displayed for Discharge Model
        
        conditionalPanel(
          
          condition = "input.model == 'discharge'",
          
          hr(),
          
          h4("Additional Predictors"),
          
          
          # Complex infection
          
          selectInput(
            
            "complex_infection",
            
            "Complex infection",
            
            choices = c(
              
              "No" = "0",
              
              "Yes" = "1"
              
            ),
            
            selected = "0"
            
          ),
          
          
          # Discharge ADL score
          
          numericInput(
            
            "adl_score",
            
            "Discharge ADL score",
            
            value = round(variable_info$ADL$median),
            
            min = variable_info$ADL$min,
            
            max = variable_info$ADL$max,
            
            step = 1
            
          )
          
        ),
        
        
        br(),
        
        
        # Calculate button
        
        actionButton(
          
          "calculate",
          
          "Calculate 30-day Readmission Risk",
          
          class = "btn-primary"
          
        ),
        
        br(),
        br(),
        
        
        # Reset button
        
        actionButton(
          
          "reset",
          
          "Reset Inputs",
          
          class = "btn-default"
          
        )
        
      )
      
    ),
    
    
    # Prediction result panel
    
    column(
      
      width = 7,
      
      div(
        
        class = "calculator-panel",
        
        h3("Prediction Results"),
        
        uiOutput("result"),
        
        hr(),
        
        h4("Model Information"),
        
        uiOutput("model_information"),
        
        hr(),
        
        p(
          
          class = "note-text",
          
          "This calculator provides an estimated probability based on the selected prediction model. It is intended for research and clinical decision-support evaluation and should not replace clinical judgment."
          
        )
        
      )
      
    )
    
  )
  
)


# ------------------------------------------------------------
# 6. Server
# ------------------------------------------------------------

server <- function(
    input,
    output,
    session
) {
  
  prediction <- reactiveVal(NULL)
  
  
  # ----------------------------------------------------------
  # Reset inputs
  # ----------------------------------------------------------
  
  observeEvent(input$reset, {
    
    updateSelectInput(
      session,
      "model",
      selected = "admission"
    )
    
    updateNumericInput(
      session,
      "age",
      value = round(variable_info$age$median)
    )
    
    updateSelectInput(
      session,
      "gender",
      selected = "0"
    )
    
    updateSelectInput(
      session,
      "copd_adm_group",
      selected = "0"
    )
    
    updateSelectInput(
      session,
      "pulmonary_heart_disease",
      selected = "0"
    )
    
    updateNumericInput(
      session,
      "NLR",
      value = round(variable_info$NLR$median, 2)
    )
    
    updateSelectInput(
      session,
      "complex_infection",
      selected = "0"
    )
    
    updateNumericInput(
      session,
      "adl_score",
      value = round(variable_info$ADL$median)
    )
    
    prediction(NULL)
    
  })
  
  
  # ----------------------------------------------------------
  # Clear old result when model changes
  # ----------------------------------------------------------
  
  observeEvent(
    input$model,
    {
      
      prediction(NULL)
      
    },
    ignoreInit = TRUE
  )
  
  
  # ----------------------------------------------------------
  # Calculate prediction
  # ----------------------------------------------------------
  
  observeEvent(input$calculate, {
    
    prediction(NULL)
    
    tryCatch({
      
      if (identical(input$model, "admission")) {
        
        selected_model <- model_admission
        
        selected_model_name <- "Admission Model"
        
      } else if (identical(input$model, "discharge")) {
        
        selected_model <- model_discharge
        
        selected_model_name <- "Discharge Model"
        
      } else {
        
        stop("Please select a valid prediction model.")
        
      }
      
      
      # Validate age
      
      if (is.null(input$age) ||
          !is.finite(input$age)) {
        
        stop("Please enter a valid age.")
        
      }
      
      if (input$age < variable_info$age$min ||
          input$age > variable_info$age$max) {
        
        stop(
          "Please enter an age within the observed development-data range."
        )
        
      }
      
      
      # Validate NLR
      
      if (is.null(input$NLR) ||
          !is.finite(input$NLR) ||
          input$NLR <= 0) {
        
        stop("Please enter a valid NLR value greater than zero.")
        
      }
      
      if (input$NLR < variable_info$NLR$min ||
          input$NLR > variable_info$NLR$max) {
        
        stop(
          "Please enter an NLR value within the observed development-data range."
        )
        
      }
      
      
      # Validate ADL only for Discharge Model
      
      if (identical(input$model, "discharge")) {
        
        if (is.null(input$adl_score) ||
            !is.finite(input$adl_score)) {
          
          stop("Please enter a valid discharge ADL score.")
          
        }
        
        if (input$adl_score < variable_info$ADL$min ||
            input$adl_score > variable_info$ADL$max) {
          
          stop(
            "Please enter an ADL score within the observed development-data range."
          )
          
        }
        
      }
      
      
      # Build new data
      
      newdata <- build_newdata(
        
        model = selected_model,
        
        input = input
        
      )
      
      
      # Calculate risk
      
      result <- calculate_risk(
        
        model = selected_model,
        
        newdata = newdata
        
      )
      
      
      prediction(
        
        list(
          
          probability = result$probability,
          
          linear_predictor = result$linear_predictor,
          
          model_name = selected_model_name
          
        )
        
      )
      
      
    }, error = function(e) {
      
      showNotification(
        
        paste(
          "Prediction failed:",
          conditionMessage(e)
        ),
        
        type = "error",
        
        duration = NULL
        
      )
      
    })
    
  })
  
  
  # ----------------------------------------------------------
  # Display prediction results
  # ----------------------------------------------------------
  
  output$result <- renderUI({
    
    req(prediction())
    
    result <- prediction()
    
    probability <- result$probability
    
    percentage <- round(
      probability * 100,
      1
    )
    
    
    div(
      
      class = "result-panel",
      
      h4(
        "Estimated 30-day readmission probability"
      ),
      
      div(
        
        class = "risk-number",
        
        paste0(
          format(
            percentage,
            nsmall = 1
          ),
          "%"
        )
        
      ),
      
      br(),
      
      
      # Risk progress bar
      
      tags$div(
        
        style = paste0(
          
          "width: 100%; ",
          
          "background-color: #e8edf2; ",
          
          "height: 18px; ",
          
          "border-radius: 9px;"
          
        ),
        
        tags$div(
          
          style = paste0(
            
            "width: ",
            
            min(100, max(0, percentage)),
            
            "%; ",
            
            "background-color: #3478a8; ",
            
            "height: 18px; ",
            
            "border-radius: 9px;"
            
          )
          
        )
        
      ),
      
      br(),
      
      
      p(
        paste0(
          "Model used: ",
          result$model_name
        )
      ),
      
      p(
        paste0(
          "Linear predictor: ",
          round(
            result$linear_predictor,
            4
          )
        )
      )
      
    )
    
  })
  
  
  # ----------------------------------------------------------
  # Model information
  # ----------------------------------------------------------
  
  output$model_information <- renderUI({
    
    if (identical(input$model, "admission")) {
      
      tagList(
        
        strong("Admission Model"),
        
        p(
          "Age + Sex + Hospitalization for AECOPD in the previous year + Pulmonary heart disease + NLR"
        ),
        
        p(
          
          class = "note-text",
          
          "Designed for admission early risk assessment."
          
        )
        
      )
      
    } else {
      
      tagList(
        
        strong("Discharge Model"),
        
        p(
          "Age + Sex + Hospitalization for AECOPD in the previous year + Pulmonary heart disease + NLR + Complex infection + Discharge ADL score"
        ),
        
        p(
          
          class = "note-text",
          
          "Designed for comprehensive discharge risk assessment."
          
        )
        
      )
      
    }
    
  })
  
}


# ------------------------------------------------------------
# 7. Launch application
# ------------------------------------------------------------

shinyApp(
  ui = ui,
  server = server
)
