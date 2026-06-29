# -------------------------------------------------------------------------
# Simulation Comparison Utilities
# Reuses the exact model engine and makes it easy to run multiple scenarios
# with different parameter values. Integrates the Social Planner.
# -------------------------------------------------------------------------

#source("Simulation.R")
library(tidyverse)
library(ggplot2)
library(patchwork)
library(nloptr)

apply_parameter_overrides <- function(base_params = setup_exact_parameters(), overrides = list()) {
  if (length(overrides) == 0) {
    return(base_params)
  }
  modifyList(base_params, overrides)
}

run_simulation_scenario <- function(name,
                                    param_overrides = list(),
                                    T_periods = 80,
                                    base_params = setup_exact_parameters()) {
  
  # 1. Intercept the planner flag
  is_planner <- isTRUE(param_overrides$is_planner)
  param_overrides$is_planner <- NULL # Remove so it doesn't break parameter merging
  
  params <- apply_parameter_overrides(base_params, param_overrides)
  
  # 2. Route to the correct simulation engine
  if (is_planner) {
    scenario_data<-run_social_planner(params=params,T_periods=T_periods)
    
  } else {
    cat(sprintf("Running Laissez-Faire for scenario: %s...\n", name))
    scenario_data <- simulate_exact_model(
      T_periods = T_periods,
      params = params
    )
  }
  
  scenario_data$Scenario <- name
  return(scenario_data)
}

run_simulation_comparison <- function(scenarios,
                                      T_periods = 80,
                                      base_params = setup_exact_parameters()) {
  if (is.null(names(scenarios)) || any(names(scenarios) == "")) {
    stop("scenarios must be a named list of parameter override lists.")
  }
  
  scenario_names <- names(scenarios)
  scenario_runs <- lapply(scenario_names, function(scenario_name) {
    run_simulation_scenario(
      name = scenario_name,
      param_overrides = scenarios[[scenario_name]],
      T_periods = T_periods,
      base_params = base_params
    )
  })
  names(scenario_runs) <- scenario_names
  
  # 3. Use bind_rows instead of rbind to handle differing columns (e.g., tau)
  comparison_data <- dplyr::bind_rows(scenario_runs)
  
  list(
    runs = scenario_runs,
    data = comparison_data
  )
}

plot_simulation_comparison <- function(comparison_data,
                                       metric = "Y_net",
                                       y_label = NULL,
                                       title = NULL) {
  if (!metric %in% names(comparison_data)) {
    stop(sprintf("Metric '%s' is not present in the comparison data.", metric))
  }
  
  if (is.null(y_label)) {
    y_label <- metric
  }
  if (is.null(title)) {
    title <- paste("Simulation comparison:", metric)
  }
  
  # Swapped aes_string for aes(.data[[metric]]) to comply with modern ggplot2 standards
  ggplot(
    comparison_data,
    aes(x = Period, y = .data[[metric]], color = Scenario)
  ) +
    geom_line(linewidth = 1.1) +
    labs(title = title, x = "Period", y = y_label, color = "Scenario") +
    theme_minimal(base_size = 11) +
    theme(
      plot.title = element_text(face = "bold"),
      legend.position = "bottom"
    )
}

build_comparison_dashboard <- function(comparison_data) {
  p1 <- plot_simulation_comparison(
    comparison_data,
    metric = "s_g",
    y_label = "Green Scientists Share",
    title = "Scientist Allocation"
  )
  
  p2 <- plot_simulation_comparison(
    comparison_data,
    metric = "P_emissions",
    y_label = "GtCO2",
    title = "Emissions"
  )
  
  p3 <- plot_simulation_comparison(
    comparison_data,
    metric = "Damage",
    y_label = "Damages",
    title = "Economic Damages"
  )
  
  p4 <- plot_simulation_comparison(
    comparison_data,
    metric = "Y_net",
    y_label = "Net Output",
    title = "Net Output"
  )
  
  (p1 + p2) / (p3 + p4) +
    plot_annotation(
      title = "Simulation Comparison Dashboard"
    )
}

# -------------------------------------------------------------------------
# EXECUTION BLOCK
# -------------------------------------------------------------------------
base_params <- setup_exact_parameters()

# Define the scenarios to compare, using the new `is_planner` flag
example_scenarios <- list(
  Laissez_Faire = list(is_planner=FALSE),
  #Social_Planner = list(is_planner = TRUE),
  #Planner_High_Prod = list(is_planner = TRUE, eta=base_params$eta*1.5,eta_B=base_params$eta_B*1.5),
  LF_Prod_dev=list(is_planner=FALSE,eta=eta_g,eta_B=eta_B_g)
  #Planner_Prod_dev =list(is_planner=TRUE,eta=eta_g, eta_B=eta_B_g)
)

if (sys.nframe() == 0) {
  comparison <- run_simulation_comparison(example_scenarios, T_periods = 80)
  
  # Print the dashboard for the first 20 periods
  print(build_comparison_dashboard(comparison$data[comparison$data[["Period"]] <= 30, ]))
  p5 <- plot_simulation_comparison(
    comparison$data[comparison$data[["Period"]] <= 20, ],
    metric = "tau",
    y_label = "$/ton",
    title = "Optimal Carbon Tax"
  )
  p6 <- plot_simulation_comparison(
    comparison$data[comparison$data[["Period"]] <= 20, ],
    metric = "implied_subsidy",
    y_label = "% of Wage",
    title = "Optimal Green Research Subsidy"
  )
  print(p5+p6)
}

################################################################################
# PRODUCTIVITY PLOT
################################################################################
prod <- comparison$data %>%
  select(Period, Scenario, A_g, A_s) %>%
  pivot_longer(cols = c('A_g', 'A_s'), names_to = 'Sector', values_to = 'Productivity')

ggplot(data = prod[prod$Period <= 40, ], aes(x = Period, color = Scenario, linetype = Sector, y = Productivity)) + 
  geom_line(linewidth = 1) +
  labs(title = "Productivity Trajectories: Green vs Gas", x = "Period", y = "Productivity Level") +
  theme_minimal() +
  theme(legend.position = "bottom")

###########Welfare rable 

# 1. Extract the discount rate from the base parameters
rho_val <- base_params$rho

# 2. Compute total discounted welfare for each scenario
welfare_summary <- comparison$data %>%
  group_by(Scenario) %>%
  summarise(
    Total_Discounted_Welfare = sum(U / (1 + rho_val)^(Period - 1)),
    .groups = "drop"
  ) %>%
  arrange(desc(Total_Discounted_Welfare))

# 3. Print the table to the console
print(welfare_summary)

# Optional: Print a beautifully formatted markdown table (requires knitr package)
# if (requireNamespace("knitr", quietly = TRUE)) {
#   knitr::kable(welfare_summary, caption = "Total Welfare Comparison across Scenarios")
# }
