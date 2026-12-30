# Hodgkin-Huxley Neuron Model

## Overview

A numerical implementation and exploration of the Hodgkin & Huxley (1952)
model of the action potential in the squid giant axon — the system of four
coupled nonlinear ordinary differential equations that won Hodgkin and
Huxley the 1963 Nobel Prize in Physiology or Medicine.

This project is a recreation of an undergraduate biophysics assignment
originally built by hand in Excel (stepping the system forward with Euler's
method, one row at a time), rebuilt here with a proper adaptive ODE solver
and extended to explore the model's behavior more deeply.

## The model

**The membrane equation** (Kirchhoff's current law applied to the membrane,
treated as a capacitor in parallel with three ionic current pathways):

```
Cm * dV/dt = I_ext - gNa*m^3*h*(V-ENa) - gK*n^4*(V-EK) - gL*(V-EL)
```

**Gating variable kinetics** — each gate is a two-state Markov process,
transitioning open↔closed at voltage-dependent rates:

```
dn/dt = alpha_n(V)*(1-n) - beta_n(V)*n
dm/dt = alpha_m(V)*(1-m) - beta_m(V)*m
dh/dt = alpha_h(V)*(1-h) - beta_h(V)*h
```

Four coupled state variables (V, n, m, h) — none solvable in isolation,
since V's equation depends on n/m/h and each gate's equation depends on V.
This coupling is exactly why the system needs numerical integration rather
than a closed-form solution.

**Why m³h and n⁴, specifically:** sodium channels require three
independent activation gates (m) AND one inactivation gate (h) all open
simultaneously — hence m³h. Potassium channels require four independent
activation gates (n) — hence n⁴. These exponents aren't arbitrary; Hodgkin
and Huxley fit them directly against how well different powers matched
their real voltage-clamp recordings of the squid axon.

The alpha/beta rate functions themselves are empirical fits to that same
voltage-clamp data — this is where the actual biophysics of the channel
proteins lives, as opposed to the more general mathematical structure
around it.

## Parameters

Classic Hodgkin & Huxley (1952) squid giant axon values, in the common
modern convention where V is the actual membrane potential in mV (resting
potential = -65 mV):

| Parameter | Value | Meaning |
|---|---|---|
| Cm | 1.0 µF/cm² | Membrane capacitance |
| gNa | 120 mS/cm² | Max sodium conductance |
| gK | 36 mS/cm² | Max potassium conductance |
| gL | 0.3 mS/cm² | Leak conductance |
| ENa | 50 mV | Sodium reversal potential |
| EK | -77 mV | Potassium reversal potential |
| EL | -54.387 mV | Leak reversal potential |

## Pipeline

| Script | Purpose |
|---|---|
| `scripts/01_hh_model_core.R` | Defines and solves the full ODE system; plots a single action potential and its gating variable dynamics |
| `scripts/02_fi_curve.R` | Sweeps injected current strength; measures firing rate and identifies rheobase |
| `scripts/03_refractory_period.R` | Double-pulse protocol; measures the absolute refractory period |

Run in order:

```r
source("scripts/01_hh_model_core.R")
source("scripts/02_fi_curve.R")
source("scripts/03_refractory_period.R")
```

## Results

All numbers below are read from the CSVs in `results/`.

| Measure | Result | Protocol |
|---|---|---|
| Peak voltage | **39.1 mV** at t = 7.5 ms | 10 µA/cm² pulse at t = 5–6 ms (`01_hh_model_core.R`) |
| After-hyperpolarization | minimum **−76.2 mV**, below the −65 mV rest | same run |
| Rheobase | **2.5 µA/cm²** (no spike at 2.0) | 200 ms constant current, swept 0–20 in 0.5 steps (`02_fi_curve.R`) |
| Onset of repetitive firing | firing rate jumps from **10 Hz at 6.0 to 55 Hz at 6.5 µA/cm²**, then rises slowly to 90 Hz at 20 | same sweep |
| Refractory period for the test pulse | second spike **fails at delays ≤ 12 ms, fires from 12.5 ms** | two identical 15 µA/cm², 1 ms pulses, delay swept 1–25 ms in 0.5 steps (`03_refractory_period.R`) |

- **Rheobase and the F-I curve.** Between 2.5 and 5.5 µA/cm² the neuron fires a
  single spike at current onset and then stays quiet (one spike in 200 ms shows up
  as 5 Hz). Sustained firing appears abruptly: the rate jumps to 55 Hz rather than
  ramping up from zero. That discontinuity is the "Type II" behaviour the classic
  Hodgkin-Huxley model is known for.
- **Refractory period.** Because the second pulse has a fixed strength, the
  12–12.5 ms boundary measures the refractory period *for a 15 µA/cm² pulse*. It
  includes part of the relative refractory period, when a stronger pulse could
  still fire the neuron. Isolating the absolute refractory period would need the
  same sweep repeated with increasing pulse amplitudes.
- Grid resolution is 0.5 µA/cm² for current and 0.5 ms for delay, so each
  threshold is known only to within one step.

![Action potential](figures/action_potential.png)
![Gating variable dynamics](figures/gating_variables.png)
![F-I curve](figures/fi_curve.png)
![Refractory period](figures/refractory_period.png)

### What to look for in each figure

- **Action potential:** the characteristic fast upstroke, brief overshoot
  above 0 mV, and undershoot below resting potential before recovery.
- **Gating variables:** m (sodium activation) should open almost
  immediately at the moment of the spike — it's the fastest gate. n
  (potassium activation) opens more slowly and lags behind, which is
  exactly why the downstroke happens after the upstroke rather than
  simultaneously. h (sodium inactivation) closes during the spike, which
  is what shuts sodium current off and prevents the upstroke from
  continuing indefinitely.
- **F-I curve:** the classic Hodgkin-Huxley model is known in the
  literature as a "Type II" excitable system — firing rate tends to jump
  in discontinuously above rheobase rather than ramping up smoothly from
  zero, unlike some other neuron models. Check whether that shows up here.
- **Refractory period:** the absolute refractory period exists because h
  (sodium inactivation) needs time to recover after a spike before enough
  sodium channels can respond to a second stimulus — the model's account
  of why neurons can't fire arbitrarily fast.

## Numerical method note

This implementation uses `deSolve::ode()` with the `lsoda` solver — an
adaptive-step method that automatically adjusts its step size for accuracy,
in contrast to fixed-step Euler's method (the method used in the original
hand-computed Excel version of this project). Euler's method is only
first-order accurate and can accumulate significant error or become
unstable with a coarse step size, especially during the fast upstroke of
the action potential, where V changes very rapidly over a short time.

## Tools & packages

- R
- `deSolve` — numerical ODE integration
- `ggplot2` — visualization

## Project structure

```
hodgkin-huxley-neuron-model/
├── README.md
├── .gitignore
├── LICENSE
├── data/processed/       # gitignored intermediate files
├── scripts/               # numbered pipeline
├── results/                # simulation output CSVs
└── figures/                 # output plots
```

## License

MIT — see LICENSE file.
