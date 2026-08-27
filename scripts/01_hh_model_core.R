# =============================================================================
# 01_hh_model_core.R
#
# The Hodgkin-Huxley model of the squid giant axon action potential.
#
# Four coupled first-order ODEs (V, n, m, h). This script defines the full
# system, solves it with a proper adaptive numerical integrator (instead of
# hand-stepped Euler's method, the way the original Excel version worked),
# injects a current pulse, and plots the resulting action potential
# alongside the three gating variables.
#
# ---- THE MODEL ----
#
# Membrane equation (Kirchhoff's current law on the membrane):
#   Cm * dV/dt = I_ext - gNa*m^3*h*(V-ENa) - gK*n^4*(V-EK) - gL*(V-EL)
#
# Gating variable kinetics (each a two-state Markov process):
#   dn/dt = alpha_n(V)*(1-n) - beta_n(V)*n
#   dm/dt = alpha_m(V)*(1-m) - beta_m(V)*m
#   dh/dt = alpha_h(V)*(1-h) - beta_h(V)*h
#
# Parameters below are the classic Hodgkin & Huxley (1952) squid giant axon
# values, in the common modern convention where V is the actual membrane
# potential in mV (resting potential = -65 mV), as used in most textbook
# implementations (e.g. Dayan & Abbott).
# =============================================================================

if (!requireNamespace("deSolve", quietly = TRUE)) install.packages("deSolve")
if (!requireNamespace("ggplot2", quietly = TRUE)) install.packages("ggplot2")
library(deSolve)
library(ggplot2)

# ---- 1. Parameters (classic squid axon values) -----------------------------
params <- list(
  Cm  = 1.0,     # membrane capacitance, uF/cm^2
  gNa = 120.0,   # max sodium conductance, mS/cm^2
  gK  = 36.0,    # max potassium conductance, mS/cm^2
  gL  = 0.3,     # leak conductance, mS/cm^2
  ENa = 50.0,    # sodium reversal potential, mV
  EK  = -77.0,   # potassium reversal potential, mV
  EL  = -54.387  # leak reversal potential, mV
)

# ---- 2. Voltage-dependent rate functions (alpha/beta) ----------------------
# These empirical functions are what Hodgkin & Huxley fit directly to their
# voltage-clamp recordings of the squid axon -- this is where the actual
# biophysics of the channel proteins lives.
alpha_n <- function(V) 0.01 * (V + 55) / (1 - exp(-(V + 55) / 10))
beta_n  <- function(V) 0.125 * exp(-(V + 65) / 80)

alpha_m <- function(V) 0.1 * (V + 40) / (1 - exp(-(V + 40) / 10))
beta_m  <- function(V) 4 * exp(-(V + 65) / 18)

alpha_h <- function(V) 0.07 * exp(-(V + 65) / 20)
beta_h  <- function(V) 1 / (1 + exp(-(V + 35) / 10))

# ---- 3. Current injection protocol ------------------------------------------
# A brief current pulse to trigger a single action potential: 10 uA/cm^2
# from t=5ms to t=6ms, zero otherwise. Change this to explore the model.
I_ext_fun <- function(t) {
  if (t >= 5 && t <= 6) 10 else 0
}

# ---- 4. The ODE system, in the form deSolve expects ------------------------
hh_model <- function(t, state, parms) {
  V <- state["V"]; n <- state["n"]; m <- state["m"]; h <- state["h"]

  I_Na <- parms$gNa * m^3 * h * (V - parms$ENa)
  I_K  <- parms$gK  * n^4      * (V - parms$EK)
  I_L  <- parms$gL             * (V - parms$EL)

  dV <- (I_ext_fun(t) - I_Na - I_K - I_L) / parms$Cm
  dn <- alpha_n(V) * (1 - n) - beta_n(V) * n
  dm <- alpha_m(V) * (1 - m) - beta_m(V) * m
  dh <- alpha_h(V) * (1 - h) - beta_h(V) * h

  list(c(dV, dn, dm, dh))
}

# ---- 5. Initial conditions ---------------------------------------------------
# Start at rest (V = -65 mV), with gating variables at their STEADY-STATE
# values for that voltage (alpha / (alpha+beta)) -- the physically correct
# starting point, rather than an arbitrary guess.
V0 <- -65
state0 <- c(
  V = V0,
  n = alpha_n(V0) / (alpha_n(V0) + beta_n(V0)),
  m = alpha_m(V0) / (alpha_m(V0) + beta_m(V0)),
  h = alpha_h(V0) / (alpha_h(V0) + beta_h(V0))
)

# ---- 6. Solve the system -----------------------------------------------------
times <- seq(0, 50, by = 0.01)  # 50 ms, fine time resolution
out <- ode(y = state0, times = times, func = hh_model, parms = params, method = "lsoda")
out_df <- as.data.frame(out)

dir.create("results", showWarnings = FALSE, recursive = TRUE)
dir.create("data/processed", showWarnings = FALSE, recursive = TRUE)
write.csv(out_df, "results/action_potential_simulation.csv", row.names = FALSE)
saveRDS(params, "data/processed/hh_params.rds")

cat("Simulation complete.\n")
cat("Peak voltage reached:", round(max(out_df$V), 2), "mV\n")
cat("Resting voltage:", V0, "mV\n")

# ---- 7. Plot the action potential --------------------------------------------
dir.create("figures", showWarnings = FALSE, recursive = TRUE)

p_ap <- ggplot(out_df, aes(x = time, y = V)) +
  geom_line(color = "#2C6E9E", linewidth = 0.9) +
  labs(
    title = "Hodgkin-Huxley Action Potential",
    subtitle = "Response to a brief current pulse (10 \u00b5A/cm\u00b2, t = 5-6 ms)",
    x = "Time (ms)", y = "Membrane potential V (mV)"
  ) +
  theme_minimal()
ggsave("figures/action_potential.png", p_ap, width = 8, height = 5, dpi = 150)

# ---- 8. Plot the gating variables alongside the voltage ---------------------
gating_long <- data.frame(
  time = rep(out_df$time, 3),
  value = c(out_df$n, out_df$m, out_df$h),
  gate = rep(c("n (K+ activation)", "m (Na+ activation)", "h (Na+ inactivation)"),
             each = nrow(out_df))
)

p_gates <- ggplot(gating_long, aes(x = time, y = value, color = gate)) +
  geom_line(linewidth = 0.8) +
  scale_color_manual(values = c(
    "n (K+ activation)" = "#3E7C8C",
    "m (Na+ activation)" = "#B4483C",
    "h (Na+ inactivation)" = "#2B2B2B"
  )) +
  labs(
    title = "Gating Variable Dynamics",
    subtitle = "Watch m (fast) open before n catches up, then h close",
    x = "Time (ms)", y = "Gate open probability", color = ""
  ) +
  theme_minimal() +
  theme(legend.position = "bottom")
ggsave("figures/gating_variables.png", p_gates, width = 8, height = 5, dpi = 150)

cat("\nFigures saved: figures/action_potential.png, figures/gating_variables.png\n")
cat("Now run 02_fi_curve.R.\n")
