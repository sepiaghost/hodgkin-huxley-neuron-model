# =============================================================================
# 02_fi_curve.R
#
# The frequency-current (F-I) curve: how does firing rate depend on the
# strength of injected current? This reveals two classic neuroscience
# findings directly from the math:
#   1. RHEOBASE -- the minimum current needed to fire even a single spike.
#      Below this, the system just settles back to rest no matter how long
#      you wait (a stable fixed point wins).
#   2. The shape of firing-rate scaling above rheobase, which for the
#      classic Hodgkin-Huxley model is a discontinuous ("Type II") jump
#      rather than a smooth ramp -- itself a well-known, real feature of
#      this exact model.
# =============================================================================

library(deSolve)
library(ggplot2)

source_functions <- function() {
  alpha_n <- function(V) 0.01 * (V + 55) / (1 - exp(-(V + 55) / 10))
  beta_n  <- function(V) 0.125 * exp(-(V + 65) / 80)
  alpha_m <- function(V) 0.1 * (V + 40) / (1 - exp(-(V + 40) / 10))
  beta_m  <- function(V) 4 * exp(-(V + 65) / 18)
  alpha_h <- function(V) 0.07 * exp(-(V + 65) / 20)
  beta_h  <- function(V) 1 / (1 + exp(-(V + 35) / 10))
  list(alpha_n = alpha_n, beta_n = beta_n, alpha_m = alpha_m,
       beta_m = beta_m, alpha_h = alpha_h, beta_h = beta_h)
}
rf <- source_functions()

params <- readRDS("data/processed/hh_params.rds")

hh_model_constant_I <- function(t, state, parms) {
  V <- state["V"]; n <- state["n"]; m <- state["m"]; h <- state["h"]
  I_Na <- parms$gNa * m^3 * h * (V - parms$ENa)
  I_K  <- parms$gK  * n^4      * (V - parms$EK)
  I_L  <- parms$gL             * (V - parms$EL)
  dV <- (parms$I_ext - I_Na - I_K - I_L) / parms$Cm
  dn <- rf$alpha_n(V) * (1 - n) - rf$beta_n(V) * n
  dm <- rf$alpha_m(V) * (1 - m) - rf$beta_m(V) * m
  dh <- rf$alpha_h(V) * (1 - h) - rf$beta_h(V) * h
  list(c(dV, dn, dm, dh))
}

V0 <- -65
state0 <- c(
  V = V0,
  n = rf$alpha_n(V0) / (rf$alpha_n(V0) + rf$beta_n(V0)),
  m = rf$alpha_m(V0) / (rf$alpha_m(V0) + rf$beta_m(V0)),
  h = rf$alpha_h(V0) / (rf$alpha_h(V0) + rf$beta_h(V0))
)

count_spikes <- function(V_trace, threshold = 0) {
  above <- V_trace > threshold
  # A spike is counted each time V crosses UP through the threshold
  crossings <- sum(diff(as.integer(above)) == 1)
  crossings
}

sim_duration <- 200  # ms of constant current injection
times <- seq(0, sim_duration, by = 0.02)

I_values <- seq(0, 20, by = 0.5)  # uA/cm^2, sweep range
firing_rates <- numeric(length(I_values))

cat("Sweeping", length(I_values), "current levels...\n")
for (i in seq_along(I_values)) {
  parms_i <- params
  parms_i$I_ext <- I_values[i]
  out <- ode(y = state0, times = times, func = hh_model_constant_I,
             parms = parms_i, method = "lsoda")
  out_df <- as.data.frame(out)
  n_spikes <- count_spikes(out_df$V)
  firing_rates[i] <- n_spikes / (sim_duration / 1000)  # spikes per second (Hz)
  if (i %% 5 == 0) cat("  I =", I_values[i], "uA/cm^2 ->", n_spikes, "spikes\n")
}

fi_results <- data.frame(I_ext = I_values, firing_rate_hz = firing_rates)

# ---- Identify rheobase (first current level that produces >=1 spike) ------
rheobase_idx <- which(fi_results$firing_rate_hz > 0)[1]
rheobase <- if (is.na(rheobase_idx)) NA else fi_results$I_ext[rheobase_idx]
cat("\nRheobase (minimum current to fire): ", rheobase, "uA/cm^2\n", sep = "")

dir.create("results", showWarnings = FALSE, recursive = TRUE)
write.csv(fi_results, "results/fi_curve.csv", row.names = FALSE)
saveRDS(rheobase, "data/processed/rheobase.rds")

# ---- Plot the F-I curve ------------------------------------------------------
dir.create("figures", showWarnings = FALSE, recursive = TRUE)

p_fi <- ggplot(fi_results, aes(x = I_ext, y = firing_rate_hz)) +
  geom_line(color = "#8A4FA0", linewidth = 0.9) +
  geom_point(color = "#8A4FA0", size = 1.8) +
  geom_vline(xintercept = rheobase, linetype = "dashed", color = "gray50") +
  annotate("text", x = rheobase, y = max(fi_results$firing_rate_hz) * 0.9,
           label = paste0("rheobase \u2248 ", rheobase, " \u00b5A/cm\u00b2"),
           hjust = -0.1, size = 3.5, color = "gray30") +
  labs(
    title = "Frequency-Current (F-I) Curve",
    subtitle = "Firing rate as a function of injected current strength",
    x = "Injected current I_ext (\u00b5A/cm\u00b2)",
    y = "Firing rate (Hz)"
  ) +
  theme_minimal()
ggsave("figures/fi_curve.png", p_fi, width = 8, height = 5, dpi = 150)

cat("\nFigure saved: figures/fi_curve.png\n")
cat("Now run 03_refractory_period.R.\n")
