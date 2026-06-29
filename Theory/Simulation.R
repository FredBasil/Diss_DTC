# -------------------------------------------------------------------------
# Directed Technical Change and the Environment - Exact Text Specification
# Parameter-Scaled Level Implementation
# -------------------------------------------------------------------------
library(tidyverse)
library(ggplot2)
library(patchwork)

# --- 1. PARAMETER INITIALIZATION ---
setup_exact_parameters <- function() {
  list(
    friction=TRUE,
    # Elasticities and Production
    epsilon   = 1.8561,
    lambda    = 0.4,
    nu        = 0.5,
    L         = 10,              # Total labor force supply from image_2.png
    A_E_tilde = 1.4791e5,        # Solved energy efficiency from image_3.png
    
    # Sectoral Share Parameters
    kappa_c = 0.2779,
    kappa_s = 0.3644,
    kappa_g = 0.3577,
    
    # Innovation & Productivity Growth Engines
    gamma   = 1.07,
    eta_B   = rep(1.1585,80),
    eta     = rep(1.4634,80),
    psi     = 0.5,
    tax_multiplier = (5.3e-5 * 12 / 44) * (1 + 0.051) * 
      ((0.2 / 0.051) + ((1 - 0.2) * 0.393) / (0.051 + 0.0228)),
    # Climate Damage & Preferences
    xi_c    = 1.001,
    xi_s    = 0.429,
    # Parameter adjustment: Scale zeta to accept raw GtCO2 directly from production data
    zeta    = 5.3e-5 * 12 / 44,  
    rho     = 0.051,             
    theta   = 1,
    
    # Carbon Cycle Parameters exactly from the text
    phi_L   = 0.2,       
    phi_0   = 0.393,     
    phi_d   = 0.0228,            # Calibrated annual decay rate used in historical formula
    S_0     = 280,                # Baseline initialization constant
    
    #Initial States
    A_c_0 = 452.96, A_s_0 = 441.16, A_g_0 = 98.35,  # From image_2.png
    B_c_0 = 330.77, B_s_0 = 117.18, A_P_0 = 4804.7 
  )
}

# --- 2. SIMULATION ENGINE ---
simulate_exact_model <- function(T_periods = 80, params = setup_exact_parameters()) {
  
  # Pre-allocate arrays
  A_c <- numeric(T_periods); A_s <- numeric(T_periods); A_g <- numeric(T_periods)
  B_c <- numeric(T_periods); B_s <- numeric(T_periods); A_P <- numeric(T_periods)
  s_g <- numeric(T_periods); s_f <- numeric(T_periods)
  L_E <- numeric(T_periods); L_P <- numeric(T_periods)
  C_E <- numeric(T_periods); E_total <- numeric(T_periods)
  Y_gross <- numeric(T_periods); Y_net <- numeric(T_periods); U <- numeric(T_periods)
  xi_E <- numeric(T_periods); P <- numeric(T_periods); S_total <- numeric(T_periods)
  Damage <- numeric(T_periods)
  
  # Set initial empirical states
  A_c[1] <- params$A_c_0; A_s[1] <- params$A_s_0; A_g[1] <- params$A_g_0
  B_c[1] <- params$B_c_0; B_s[1] <- params$B_s_0; A_P[1] <- params$A_P_0
  
  for (t in 1:T_periods) {
    
    # --- PHASE A: STATIC ENERGY EQUILIBRIUM ---
    C_c <- 1 / ((1 / A_c[t]) + (1 / B_c[t]))
    C_s <- 1 / ((1 / A_s[t]) + (1 / B_s[t]))
    C_g <- A_g[t]
    
    C_E[t] <- (params$kappa_c^params$epsilon * C_c^(params$epsilon - 1) + 
                 params$kappa_s^params$epsilon * C_s^(params$epsilon - 1) + 
                 params$kappa_g^params$epsilon * C_g^(params$epsilon - 1))^(1 / (params$epsilon - 1))
    
    # --- PHASE B: MACRO ALLOCATION & PRODUCTION ---
    num_L <- params$nu^params$lambda * params$A_E_tilde^(params$lambda - 1) * C_E[t]^(params$lambda - 1)
    den_L <- num_L + (1 - params$nu)^params$lambda * A_P[t]^(params$lambda - 1)
    
    L_E[t] <- (num_L / den_L) * params$L
    L_P[t] <- params$L - L_E[t]
    
    E_total[t] <- C_E[t] * L_E[t]
    Y_P <- A_P[t] * L_P[t]
    
    term_P <- (1 - params$nu) * Y_P^((params$lambda - 1) / params$lambda)
    term_E <- params$nu * (params$A_E_tilde * E_total[t])^((params$lambda - 1) / params$lambda)
    Y_gross[t] <- (term_P + term_E)^(params$lambda / (params$lambda - 1))
    
    # --- PHASE C: SCIENTIST ALLOCATION ---
    num_g <- params$kappa_g^params$epsilon * C_g^(params$epsilon - 1)
    denom_f <- (params$kappa_c^params$epsilon * C_c^params$epsilon / A_c[t]) + 
      (params$kappa_s^params$epsilon * C_s^params$epsilon / A_s[t])
    
    ratio <- (num_g / denom_f)^(1 / params$psi)
    s_g[t] <- ratio / (1 + ratio)
    s_f[t] <- 1 - s_g[t]
    
    # --- PHASE D: EXACT CARBON CYCLE SUMMATION (TEXTBOOK FORM) ---
    xi_E[t] <- params$xi_c * params$kappa_c^params$epsilon * (C_c / C_E[t])^params$epsilon + 
      params$xi_s * params$kappa_s^params$epsilon * (C_s / C_E[t])^params$epsilon
    
    # Current period annual emissions rate (GtCO2)
    P[t] <- xi_E[t] * E_total[t]
    
    # Compute Equation (8) exactly: sum over all periods from 1 to t
    carbon_sum <- 0
    for (idx in 1:t) {
      years_back <- (t - idx) *5  # Convert model periods back into annual decay increments
      decay_factor <- params$phi_L + (1 - params$phi_L) * params$phi_0 * (1 - params$phi_d)^years_back
      # Multiply by 5 to capture the total emissions volume generated during that 5-year block
      carbon_sum <- carbon_sum + decay_factor * (P[idx]*5)
    }
    
    S_total[t] <- params$S_0 + carbon_sum
    
    # Damage, Net Output, and Utility
    Damage[t] <- 1 - exp(-params$zeta * (S_total[t] - params$S_0))
    Y_net[t] <- (1 - Damage[t]) * Y_gross[t]
    if (params$theta!=1){
    U[t] <- (Y_net[t]^(1 - params$theta)) / (1 - params$theta)
    }else{ U[t]=log(Y_net[t])}
    # --- PHASE E: DYNAMIC UPDATE FOR t+1 ---
    if (t < T_periods) {
      A_c[t+1] <- A_c[t] * params$gamma^(params$eta[t] * s_f[t]^(1 - params$psi))
      A_s[t+1] <- A_s[t] * params$gamma^(params$eta[t] * s_f[t]^(1 - params$psi))
      A_g[t+1] <- A_g[t] * params$gamma^(params$eta[t] * s_g[t]^(1 - params$psi))
      
      B_c[t+1] <- B_c[t] * params$gamma^(params$eta_B[t])
      B_s[t+1] <- B_s[t] * params$gamma^(params$eta_B[t])
      A_P[t+1] <- A_P[t] * params$gamma^(params$eta[t])
    }
  }
  
  return(data.frame(
    Period = 1:T_periods, A_c = A_c, A_s = A_s, A_g = A_g, s_g = s_g, s_f = s_f,
    Y_gross = Y_gross, Y_net = Y_net, Damage = Damage, P_emissions = P, S_total = S_total,U=U
  ))
}

# --- 3. RUN SIMULATION ---
sim_exact_data <- simulate_exact_model(T_periods = 80)

