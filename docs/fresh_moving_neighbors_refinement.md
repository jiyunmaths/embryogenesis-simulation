# Abrupt-withdrawal timestep refinement

The accepted six-unit moving-neighbor qualification has a largest chemical log discrepancy of 0.00719 between dt=0.00375 and 0.001875. Before committing to a longer withdrawal experiment, refine the two sensitive low-prepared abrupt cases, histories 1101 and 1102, to dt=0.0009375.

## Fixed design

Two new six-unit paths start from the exact saved fine-clock `prepared.npz` states in `fresh-moving-neighbors-qualification`. Preserve all arrays, including phase carry and chemical correction; preserve physical time t258, lineage, RNG and withdrawal origin. Change only dt, step number, final step count and save interval. This is a same-initial-state timestep test, distinct from the earlier comparison of two inherited source clocks. Both paths remain polarity-only, low-prepared, abrupt 1% chemical permeability, with no change to mechanical adhesion or polarity alignment contacts.

Use the same isolated WithdrawalGpu adapter, eight-step independent NumPy prefix, correction-aware exact replay, and physical/conservation/positivity gates. Observe every 0.15 model-time units, restart exactly at elapsed 3, and finish at elapsed 6. Compare each new path with the already accepted fine-clock path, without rerunning or changing the original evidence. Matched frozen controls retain the same six-unit DOP853/Radau checks.

## Prospective acceptance

Both complete paths must pass all inherited gates and observation correspondence. Fine-to-refined chemical log discrepancy must be below 0.005 and smaller than the corresponding original coarse-to-fine discrepancy. This tighter short-window target reserves numerical margin for the longer experiment; no convergence order is inferred from inherited source clocks. Other paired limits remain polarity 0.01, relative volume 0.005 and relative transport 0.01, with no unmatched observations. Stop on failure; never widen the tolerance. Record the full discrepancy curves, including rapid chemical excursions, rather than endpoint error alone.

Count two existing developmental histories, not new independent histories. This test qualifies numerical behavior only and makes no cell-identity or long-term persistence claim. Original status/results remain unchanged. Completion requires separate review; no longer simulation is launched automatically.

## Planned subsequent scientific experiment

After review, separately register intact, abrupt and ten-unit ramp schedules, low/high preparations, all three histories, matched moving/frozen controls, and a common 60-unit observation period after each schedule reaches its final permeability (intact and abrupt: elapsed 0–60; ramp: elapsed 10–70). Report both common elapsed-time comparisons and post-withdrawal-age comparisons. Choose and qualify clocks using this refinement evidence, retain full-horizon paired checks, and add checks at the ramp endpoint. This finite-window experiment will assess sustained separation or convergence, not assume stationary attractors. No duration or outcome acceptance is inferred from the six-unit screen.
