# -------------------------------------------------------------------------
# Directed Technical Change and the Environment - Social Planner Model
# Wage Numéraire (w = 1) with 1-Variable Path Optimization
# -------------------------------------------------------------------------
library(tidyverse)
library(ggplot2)
library(patchwork)
library(nloptr)

eta_g=numeric(80)
eta_B_g=numeric(80)
for (t in 1:80){
  eta_g[t]<-1.4634 + (1.4634*2-1.4634)/((1+1*exp(-0.3*(t-30)))^(1/3))
  eta_B_g[t]<-1.1585 + (1.1585*2-1.1585)/((1+1*exp(-0.3*(t-30)))^(1/3))
}


# --- 1. PARAMETER INITIALIZATION ---
setup_exact_parameters <- function() {
  list(
    # Elasticities and Production
    epsilon   = 1.8561,
    lambda    = 0.4,
    nu        = 0.5,
    L         = 10,              
    A_E_tilde = 1.4791e5,        
    
    # Sectoral Share Parameters
    kappa_c = 0.2779,
    kappa_s = 0.3644,
    kappa_g = 0.3577,
    
    # Innovation & Productivity Growth Engines
    gamma   = 1.07,
    eta_B   = rep(1.1585,80),
    eta     = rep(1.4634,80),
    psi     = 0.5,
    
    # Climate Damage & Preferences
    xi_c    = 1.001,
    xi_s    = 0.429,
    zeta    = 5.3e-5 * 12 / 44,  
    rho     = 0.051,             
    theta   = 1, # Set to 1 (log utility) to use the exact closed-form tax formula
    
    # Carbon Cycle Parameters
    phi_L   = 0.2,       
    phi_0   = 0.393,     
    phi_d   = 0.0228,            
    S_0     = 280,                
    
    # Initial States
    A_c_0 = 452.96, A_s_0 = 441.16, A_g_0 = 98.35,  
    B_c_0 = 330.77, B_s_0 = 117.18, A_P_0 = 4804.7,
    scale=15048/10*1.07, #Billions of US Dollars per Labour hour
    
    # Analytical Pigovian Tax Multiplier
    # Pre-calculated from the log-preference closed-form solution
    tax_multiplier = (5.3e-5 * 12 / 44) * (1 + 0.051) * 
      ((0.2 / 0.051) + ((1 - 0.2) * 0.393) / (0.051 + 0.0228)),
    
    friction=TRUE
  )
}

# --- 2. PLANNER SIMULATION ENGINE ---
simulate_planner_model <- function(s_g_path, T_periods = 80, params = setup_exact_parameters()) {
  
  # Pre-allocate arrays
  A_c <- numeric(T_periods); A_s <- numeric(T_periods); A_g <- numeric(T_periods)
  B_c <- numeric(T_periods); B_s <- numeric(T_periods); A_P <- numeric(T_periods)
  s_g <- numeric(T_periods); s_f <- numeric(T_periods)
  L_E <- numeric(T_periods); L_P <- numeric(T_periods); implied_subsidy<-numeric(T_periods)
  E_total <- numeric(T_periods); Y_gross <- numeric(T_periods); Y_net <- numeric(T_periods)
  U <- numeric(T_periods); P <- numeric(T_periods); S_total <- numeric(T_periods)
  Damage <- numeric(T_periods); tau <- numeric(T_periods)
  
  # Set initial empirical states
  A_c[1] <- params$A_c_0; A_s[1] <- params$A_s_0; A_g[1] <- params$A_g_0
  B_c[1] <- params$B_c_0; B_s[1] <- params$B_s_0; A_P[1] <- params$A_P_0
  
  for (t in 1:T_periods) {
    
    # --- PHASE A: PLANNER SCIENTIST ALLOCATION ---
    s_g[t] <- s_g_path[t]
    s_f[t] <- 1 - s_g[t]
    
    # --- PHASE B: STATIC ENERGY EQUILIBRIUM & PLANNER TAX ---
    Y_lag <- if(t == 1) 1 else Y_net[t-1]/Y_net[1]
    tau[t] <- 10.7*Y_lag*params$tax_multiplier
    
    # Tax-distorted analytical prices (w = 1)
    C_c <- 1 / ((1 / A_c[t]) + (1 / B_c[t]))
    C_s <- 1 / ((1 / A_s[t]) + (1 / B_s[t]))
    C_g <- A_g[t]
    
    p_c <- (params$gamma / C_c) + (tau[t] * params$xi_c)
    p_s <- (params$gamma / C_s) + (tau[t] * params$xi_s)
    p_g <- (params$gamma / C_g)
    
    # Tax-inclusive overall energy composite price
    p_E <- (params$kappa_c^params$epsilon * p_c^(1 - params$epsilon) + 
              params$kappa_s^params$epsilon * p_s^(1 - params$epsilon) + 
              params$kappa_g^params$epsilon * p_g^(1 - params$epsilon))^(1 / (1 - params$epsilon))
    
    p_P <- params$gamma / A_P[t]
    
    # --- PHASE C: MACRO ALLOCATION (TAX-ADJUSTED) ---
    inv_C_E_labor <- (params$kappa_c^params$epsilon / C_c) * (p_E / p_c)^params$epsilon +
      (params$kappa_s^params$epsilon / C_s) * (p_E / p_s)^params$epsilon +
      (params$kappa_g^params$epsilon / C_g) * (p_E / p_g)^params$epsilon
    
    Omega <- params$A_E_tilde * ((1 - params$nu)/params$nu * p_E / (params$A_E_tilde * p_P))^params$lambda
    
    E_total[t] <- params$L / (Omega / A_P[t] + inv_C_E_labor)
    L_E[t] <- E_total[t] * inv_C_E_labor
    L_P[t] <- params$L - L_E[t]
    
    Y_P <- A_P[t] * L_P[t]
    term_P <- (1 - params$nu) * Y_P^((params$lambda - 1) / params$lambda)
    term_E <- params$nu * (params$A_E_tilde * E_total[t])^((params$lambda - 1) / params$lambda)
    Y_gross[t] <- (term_P + term_E)^(params$lambda / (params$lambda - 1))
    
    # --- PHASE C CONTINUED: DETAILED SECTORAL LABOR & IMPLIED SUBSIDY ---
    # 1. Deconstruct aggregate energy labor into its 3 constituent physical parts
    L_c_val <- E_total[t] * (params$kappa_c^params$epsilon / C_c) * (p_E / p_c)^params$epsilon
    L_s_val <- E_total[t] * (params$kappa_s^params$epsilon / C_s) * (p_E / p_s)^params$epsilon
    L_g_val <- E_total[t] * (params$kappa_g^params$epsilon / C_g) * (p_E / p_g)^params$epsilon
    
    # 2. Add safe values for the scientist shares to prevent division-by-zero at boundaries
    sg_safe <- max(1e-6, s_g[t])
    sf_safe <- max(1e-6, s_f[t])
    Lg_safe <- max(1e-6, L_g_val)
    
    # 3. Calculate the exact implied research subsidy rate (as a fraction)
    # Example: a value of 0.25 means a 25% research subsidy is being applied.
    implied_subsidy[t] <- ((sg_safe / sf_safe)^params$psi) * ((L_c_val + L_s_val) / Lg_safe) - 1
    
    # --- PHASE D: EXACT CARBON CYCLE SUMMATION ---
    E_c_share <- params$kappa_c^params$epsilon * (p_E / p_c)^params$epsilon
    E_s_share <- params$kappa_s^params$epsilon * (p_E / p_s)^params$epsilon
    xi_E <- (params$xi_c * E_c_share) + (params$xi_s * E_s_share)
    
    P[t] <- xi_E * E_total[t]
    
    carbon_sum <- 0
    for (idx in 1:t) {
      years_back <- (t - idx) * 5  
      decay_factor <- params$phi_L + (1 - params$phi_L) * params$phi_0 * (1 - params$phi_d)^years_back
      carbon_sum <- carbon_sum + decay_factor * (P[idx]*5)
    }
    
    S_total[t] <- params$S_0 + carbon_sum
    
    Damage[t] <- 1 - exp(-params$zeta * (S_total[t] - params$S_0))
    Y_net[t] <- (1 - Damage[t]) * Y_gross[t]
    
    if (params$theta == 1) {
      U[t] <- log(Y_net[t])
    } else {
      U[t] <- (Y_net[t]^(1 - params$theta)) / (1 - params$theta)
    }
    
    # --- PHASE E: DYNAMIC UPDATE FOR t+1 ---
    if (t < T_periods) {
      A_c[t+1] <- A_c[t] * params$gamma^(params$eta[t]* s_f[t]^(1 - params$psi))
      A_s[t+1] <- A_s[t] * params$gamma^(params$eta[t] * s_f[t]^(1 - params$psi))
      A_g[t+1] <- A_g[t] * params$gamma^(params$eta[t]* s_g[t]^(1 - params$psi))
      
      B_c[t+1] <- B_c[t] * params$gamma^(params$eta_B[t])
      B_s[t+1] <- B_s[t] * params$gamma^(params$eta_B[t])
      A_P[t+1] <- A_P[t] * params$gamma^(params$eta[t])
    }
  }
  
  return(data.frame(
    Period = 1:T_periods, A_c = A_c, A_s = A_s, A_g = A_g, s_g = s_g, s_f = s_f,
    tau = tau, implied_subsidy=implied_subsidy, p_E = p_E, Y_gross = Y_gross, Y_net = Y_net, Damage = Damage, 
    P_emissions = P, S_total = S_total, U = U
  ))
}

# --- 3. PLANNER OBJECTIVE FUNCTION (UPDATED) ---
planner_objective <- function(ds_g_path, params, T_periods) {
  penalty<-0
  # Reconstruct the s_g path from differences
  s_g_path <- numeric(T_periods)
  s_g_path[1] <- 1.7 / 2.7
  for (t in 2:T_periods) {
    s_g_path[t] <- s_g_path[t-1] + ds_g_path[t-1]
    if (s_g_path[t]>1 || s_g_path[t]<0){
      penalty<-abs(s_g_path[t])*1e5
    }
    s_g_path<-pmax(pmin(s_g_path,1),0)
  }
  
  sim_results <- simulate_planner_model(s_g_path = s_g_path, T_periods = T_periods, params = params)
  
  # Calculate discounted lifetime welfare
  discount_factors <- 1 / (1 + params$rho)^(0:(T_periods - 1))
  total_welfare <- sum(sim_results$U * discount_factors)-penalty
  
  return(-total_welfare)
}

# --- 4. INEQUALITY CONSTRAINT FUNCTION (UPDATED) ---
fric <- function(ds_g_path, params, T_periods) {
  if (params$friction == TRUE) {
    # Reconstruct path to check constraints if needed, or check ds_g directly
    return(abs(ds_g_path) - 0.05) 
  } else {
    return(rep(-1, T_periods - 1))
  }
}

# --- 5. EXECUTE GLOBAL OPTIMIZATION ---
run_social_planner <- function(params=setup_exact_parameters(),T_periods=80) {
  #T_periods <- 80
  
  # Initial guess for the changes (ds_g_path has length T_periods - 1)
  initial_guess <- rep(0, T_periods - 1) 
  
  cat("Running planner optimization...\n")
  
  optimal_solution <- nloptr(
    x0 = initial_guess,
    eval_f = function(x) planner_objective(ds_g_path = x,params=params,T_periods=80),
    lb = rep(-0.1, T_periods - 1),    # Bounds on the step changes
    ub = rep(0.1, T_periods - 1),     
    opts = list("algorithm" = "NLOPT_LN_COBYLA", "maxeval" = 500, "print_level" = 1),
  )
  
  # Extract the optimal trajectory and reconstruct final s_g path
  best_ds_g_path <- optimal_solution$solution
  best_s_g_path <- numeric(T_periods)
  best_s_g_path[1] <- 1.7 / 2.7
  for (t in 2:T_periods) {
    best_s_g_path[t] <- best_s_g_path[t-1] + best_ds_g_path[t-1]
    best_s_g_path[t]<-pmin(pmax(0,best_s_g_path[t]),1)
  }
  
  final_data <- simulate_planner_model(s_g_path = best_s_g_path, T_periods = T_periods, params = params)
  
  cat("Optimization complete.\n")
  final_data$tau<-final_data$tau*15048/(10*1.07)
  Y_scale<-15048/final_data$Y_net[1]
  
  final_data$Y_net<-final_data$Y_net*Y_scale
  final_data$Y_gross<-final_data$Y_gross*Y_scale
  return(final_data)
}

final_planner_data <- run_social_planner()

