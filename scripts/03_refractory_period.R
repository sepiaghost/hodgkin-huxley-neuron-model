# =============================================================================
# 03_refractory_period.R
#
# The refractory period: after firing one action potential, how long does
# the neuron need before it can fire again? This emerges directly from the
# gating variable dynamics -- specifically, the slow recovery of h (sodium
# inactivation) and n (potassium activation) after a spike.
#
# Protocol: fire a first "trigger" spike, then apply a SECOND identical
# pulse at a range of delays after the first. For each delay, check whether
# the second pulse successfully produces a spike.
# =============================================================================

library(deSolve)
library(ggplot2)

alpha_n <- function(V) 0.01 * (V + 55) / (1 - exp(-(V + 55) / 10))
beta_n  <- function(V) 0.125 * exp(-(V + 65) / 80)
alpha_m <- function(V) 0.1 * (V + 40) / (1 - exp(-(V + 40) / 10))
beta_m  <- function(V) 4 * exp(-(V + 65) / 18)
alpha_h <- function(V) 0.07 * exp(-(V + 65) / 20)
beta_h  <- function(V) 1 / (1 + exp(-(V + 35) / 10))

params <- readRDS("data/processed/hh_params.rds")

# First pulse fixed at t=5-6ms. Second pulse timing varies by `delay`.
make_I_fun <- function(delay, pulse_amp = 15, pulse_width = 1) {
  function(t) {
    first_on  <- t >= 5 && t <= (5 + pulse_width)
    second_on <- t >= (5 + delay) && t <= (5 + delay + pulse_width)
    if (first_on || second_on) pulse_amp else 0
  }
}

hh_model_double_pulse <- function(t, state, parms) {
  V <- state["V"]; n <- state["n"]; m <- state["m"]; h <- state["h"]
  I_Na <- parms$gNa * m^3 * h * (V - parms$ENa)
  I_K  <- parms$gK  * n^4      * (V - parms$EK)
  I_L  <- parms$gL             * (V - parms$EL)
  dV <- (parms$I_fun(t) - I_Na - I_K - I_L) / parms$Cm
  dn <- alpha_n(V) * (1 - n) - beta_n(V) * n
  dm <- alpha_m(V) * (1 - m) - beta_m(V) * m
  dh <- alpha_h(V) * (1 - h) - beta_h(V) * h
  list(c(dV, dn, dm, dh))
}

V0 <- -65
state0 <- c(
  V = V0,
  n = alpha_n(V0) / (alpha_n(V0) + beta_n(V0)),
  m = alpha_m(V0) / (alpha_m(V0) + beta_m(V0)),
  h = alpha_h(V0) / (alpha_h(V0) + beta_h(V0))
)

count_spikes <- function(V_trace, threshold = 0) {
  above <- V_trace > threshold
  sum(diff(as.integer(above)) == 1)
}

delays <- seq(1, 25, by = 0.5)  # ms after the first pulse
sim_duration <- 40
times <- seq(0, sim_duration, by = 0.02)

second_pulse_fires <- logical(length(delays))

cat("Testing", length(delays), "inter-pulse delays...\n")
for (i in seq_along(delays)) {
  parms_i <- params
  parms_i$I_fun <- make_I_fun(delays[i])
  out <- ode(y = state0, times = times, func = hh_model_double_pulse,
             parms = parms_i, method = "lsoda")
  out_df <- as.data.frame(out)
  n_spikes <- count_spikes(out_df$V)
  # 2 spikes = both pulses fired successfully; 1 = only the first did
  second_pulse_fires[i] <- n_spikes >= 2
  if (i %% 10 == 0) cat("  delay =", delays[i], "ms ->", n_spikes, "spikes\n")
}

refractory_results <- data.frame(delay_ms = delays, second_spike_fired = second_pulse_fires)

# ---- Identify the absolute refractory period -------------------------------
# The longest delay tested for which the second pulse still fails entirely.
failed_delays <- refractory_results$delay_ms[!refractory_results$second_spike_fired]
absolute_refractory <- if (length(failed_delays) > 0) max(failed_delays) else NA
cat("\nAbsolute refractory period (approx): ", absolute_refractory, " ms\n", sep = "")
cat("(Longest tested delay at which a second, equal-strength pulse still ",
    "failed to fire a spike.)\n", sep = "")

dir.create("results", showWarnings = FALSE, recursive = TRUE)
write.csv(refractory_results, "results/refractory_period.csv", row.names = FALSE)

# ---- Plot ---------------------------------------------------------------------
dir.create("figures", showWarnings = FALSE, recursive = TRUE)

p_refrac <- ggplot(refractory_results, aes(x = delay_ms, y = as.integer(second_spike_fired))) +
  geom_step(color = "#B4483C", linewidth = 0.9) +
  geom_point(color = "#B4483C", size = 1.8) +
  geom_vline(xintercept = absolute_refractory, linetype = "dashed", color = "gray50") +
  annotate("text", x = absolute_refractory, y = 0.5,
           label = paste0("\u2248", absolute_refractory, " ms"),
           hjust = -0.2, size = 3.5, color = "gray30") +
  scale_y_continuous(breaks = c(0, 1), labels = c("No spike", "Spike fired")) +
  labs(
    title = "Refractory Period",
    subtitle = "Does a second, equal-strength pulse fire a spike at each delay?",
    x = "Delay between first and second pulse (ms)",
    y = "Second pulse outcome"
  ) +
  theme_minimal()
ggsave("figures/refractory_period.png", p_refrac, width = 8, height = 5, dpi = 150)

cat("\nFigure saved: figures/refractory_period.png\n")
cat("\n=== Project complete ===\n")
