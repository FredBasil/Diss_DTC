# -------------------------------------------------------------------------
# Calibration Moment Checker — Acemoglu Climate-DTC Model
# All moments derived endogenously — no hardcoded targets inside the model
# -------------------------------------------------------------------------

check_calibration_moments <- function(params = setup_exact_parameters(),
                                      initial_state = NULL) {
  p <- params
  
  if (is.null(initial_state)) {
    initial_state <- list(
      A_c = 452.96, A_s = 441.16, A_g = 98.35,
      B_c = 330.77, B_s = 117.18, A_P = 4804.7
    )
  }
  
  # -----------------------------------------------------------------------
  # PHASE A: Harmonic mean productivities (Eq 11)
  # -----------------------------------------------------------------------
  C_c <- 1 / (1/initial_state$A_c + 1/initial_state$B_c)
  C_s <- 1 / (1/initial_state$A_s + 1/initial_state$B_s)
  C_g <- initial_state$A_g   # no extraction cost for green
  
  C_E <- (p$kappa_c^p$epsilon * C_c^(p$epsilon - 1) +
            p$kappa_s^p$epsilon * C_s^(p$epsilon - 1) +
            p$kappa_g^p$epsilon * C_g^(p$epsilon - 1))^(1 / (p$epsilon - 1))
  
  # -----------------------------------------------------------------------
  # PHASE B: Labor allocation (Eq 14) and output
  # -----------------------------------------------------------------------
  num_L <- p$nu^p$lambda * p$A_E_tilde^(p$lambda - 1) * C_E^(p$lambda - 1)
  den_L <- num_L + (1 - p$nu)^p$lambda * initial_state$A_P^(p$lambda - 1)
  
  L_E   <- (num_L / den_L) * p$L
  L_P   <- p$L - L_E
  
  E_total <- C_E * L_E
  Y_P     <- initial_state$A_P * L_P
  
  term_P  <- (1 - p$nu) * Y_P^((p$lambda - 1) / p$lambda)
  term_E  <- p$nu * (p$A_E_tilde * E_total)^((p$lambda - 1) / p$lambda)
  Y_gross <- (term_P + term_E)^(p$lambda / (p$lambda - 1))
  
  # -----------------------------------------------------------------------
  # PHASE C: Endogenous wage from final goods producer FOC
  #   dY/dL_P = A_P * (1 - nu) * Y_gross^(1/lambda) * Y_P^(-1/lambda) = w
  # Marginal product of production labour (Eq 2 differentiated w.r.t. L_P)
  # -----------------------------------------------------------------------
  # Correct wage from Appendix A-14 equation (last line)
  # gamma*w/A_P = (1-nu) * Y_0^(1/lambda) * (A_P * L_P)^(-1/lambda)
  w <- (initial_state$A_P / p$gamma) *
    (1 - p$nu) *
    Y_gross^(1 / p$lambda) *
    (initial_state$A_P * L_P)^(-1 / p$lambda)
  
  
  # -----------------------------------------------------------------------
  # PHASE D: Equilibrium prices (Eqs 9, 11, 13)
  #   p_E = gamma * w / C_E  (Eq 13)
  # -----------------------------------------------------------------------
  p_E <- p$gamma * w / C_E
  
  # -----------------------------------------------------------------------
  # PHASE E: Revenue shares omega_i (Eq 12, exponent epsilon-1, not epsilon)
  #   omega_i = kappa_i^eps * (C_i/C_E)^(eps-1)
  # These sum to 1 by construction of C_E — verified as identity check
  # -----------------------------------------------------------------------
  omega_c <- p$kappa_c^p$epsilon * (C_c / C_E)^(p$epsilon - 1)
  omega_s <- p$kappa_s^p$epsilon * (C_s / C_E)^(p$epsilon - 1)
  omega_g <- p$kappa_g^p$epsilon * (C_g / C_E)^(p$epsilon - 1)
  
  # -----------------------------------------------------------------------
  # PHASE F: Emission intensity and emissions (Eq 15)
  #   xi_E = sum of xi_i * omega_i (revenue-weighted, NOT quantity-weighted)
  #   P = xi_E * E_total
  # -----------------------------------------------------------------------
  xi_E <- p$xi_c * omega_c + p$xi_s * omega_s
  P_t1 <- xi_E * E_total
  
  # -----------------------------------------------------------------------
  # PHASE G: Energy expenditure share of GDP — fully endogenous
  # -----------------------------------------------------------------------
  energy_share_GDP <- (p_E * E_total) / Y_gross
  
  # -----------------------------------------------------------------------
  # PHASE H: Scientist allocation at t=1 (Eq 20 / Eq 21 approximation)
  # -----------------------------------------------------------------------
  num_g   <- p$kappa_g^p$epsilon * C_g^(p$epsilon - 1)
  denom_f <- (p$kappa_c^p$epsilon * C_c^p$epsilon / initial_state$A_c) +
    (p$kappa_s^p$epsilon * C_s^p$epsilon / initial_state$A_s)
  ratio   <- (num_g / denom_f)^(1 / p$psi)
  s_g     <- ratio / (1 + ratio)
  s_f     <- 1 - s_g
  
  # -----------------------------------------------------------------------
  # PHASE I: Internal FOC roundtrip — verify A_E_tilde (Appendix A-10)
  #   p_E = [Y_0]^(1/lam) * nu * A_E_tilde^((lam-1)/lam) * E_0^(-1/lam)
  #   => A_E_tilde_implied should equal params$A_E_tilde if consistent
  # -----------------------------------------------------------------------
  A_E_tilde_implied <- (p_E / (p$nu * Y_gross^(1 / p$lambda) *
                                 E_total^(-1 / p$lambda)))^(p$lambda / (p$lambda - 1))
  
  # -----------------------------------------------------------------------
  # Print moment table
  # -----------------------------------------------------------------------
  cat("=================================================================\n")
  cat(sprintf("%-38s %10s %10s %8s\n",
              "Moment", "Model", "Target", "Ratio"))
  cat("=================================================================\n")
  
  print_row <- function(label, model_val, target_val = NA, note = "") {
    if (is.na(target_val)) {
      cat(sprintf("%-38s %10.4f %10s %8s  %s\n",
                  label, model_val, "—", "—", note))
    } else {
      cat(sprintf("%-38s %10.4f %10.4f %8.2fx  %s\n",
                  label, model_val, target_val,
                  model_val / target_val, note))
    }
  }
  
  cat("\n--- Energy Composite [Appendix A-8, A-9] ---\n")
  print_row("E_0 (tril.kWh)",           E_total,           5.49,    "A-9 target")
  print_row("p_E,0 ($/tril.kWh)",        p_E,               182.41,  "A-8 target")
  print_row("C_E,0",                     C_E)
  print_row("w (endogenous wage)",        w)
  
  cat("\n--- Revenue Shares [EIA 2010] ---\n")
  print_row("omega_c (coal)",            omega_c,           0.447,   "EIA 2010")
  print_row("omega_s (gas)",             omega_s,           0.240,   "EIA 2010")
  print_row("omega_g (green)",           omega_g,           0.313,   "EIA 2010")
  print_row("Sum omega (must = 1)",      omega_c+omega_s+omega_g, 1.000, "identity")
  
  cat("\n--- Labour Allocation ---\n")
  print_row("L_E / L",                   L_E / p$L,         0.013,   "~1-2% US")
  print_row("L_P / L",                   L_P / p$L,         0.987)
  
  cat("\n--- Emissions [EIA/EPA 2010] ---\n")
  print_row("xi_E (BtCO2/tril.kWh)",    xi_E,              0.558,   "weighted avg")
  print_row("P_0 (GtCO2)",              P_t1,              2.20,    "US power sector")
  
  cat("\n--- Output & Energy Share ---\n")
  print_row("Y_gross,0 (model units)",   Y_gross)
  print_row("Energy share of GDP",       energy_share_GDP,  0.065,   "~6-7% US BEA")
  
  cat("\n--- Scientist Allocation ---\n")
  print_row("s_g,0 (green share)",       s_g,               0.67,    "approx")
  print_row("s_f,0 (fossil share)",      s_f,               0.33,    "approx")
  
  cat("\n--- Carbon Baseline ---\n")
  print_row("S_0 initial (ppm-equiv)",   p$S_0,             280.0,   "pre-industrial")
  
  cat("\n--- Internal Consistency [A-10 FOC roundtrip] ---\n")
  print_row("A_E_tilde implied",         A_E_tilde_implied, p$A_E_tilde,
            "should = 1.00x")
  
  cat("=================================================================\n")
  
  invisible(list(
    C_c=C_c, C_s=C_s, C_g=C_g, C_E=C_E,
    w=w, p_E=p_E,
    L_E=L_E, L_P=L_P,
    E_total=E_total, Y_gross=Y_gross,
    omega_c=omega_c, omega_s=omega_s, omega_g=omega_g,
    xi_E=xi_E, P_t1=P_t1,
    energy_share_GDP=energy_share_GDP,
    s_g=s_g, s_f=s_f,
    A_E_tilde_implied=A_E_tilde_implied
  ))
}

moments <- check_calibration_moments()
