# Stronger ligand pulses before returning to 45.6%

Repeat the [terminal-duration assay](zygote_partial_sham_terminal_duration_protocol.md)
with 52%, 55% and 60% of each daughter's own t = 36 sham ligand.
Use the same starting marker concentrations, fixed volumes,
two mechanical clocks, two chemistry steps, and original and
reduced initial-state reconstructions. Return the input to 45.6%
at the end of each pulse without changing the intracellular state.

For each strength, find the shortest successful pulse on the
0.01-model-unit grid for the three daughters that fail at 45.6%
without a pulse. Repeat the search with DOP853 and BDF. Use the
same fixed-input saddle test and confirm the first passing duration
and the preceding duration in all 64 daughters. Confirm the minimum
for each starting-state variant and the common minimum across
variants. Follow the concentrations for 200 model time units
after return and use the previous equilibrium and rate tolerances.

Compare the common and refined-clock minimum durations with the
51.012% reference. Report any sampled departures from G-high and
which daughter limits the shortest passing pulse. The daughters
are drawn from one simulated tissue.
