# Can the pre-depletion snapshot predict the ligand excursion and marker switches?

Registered November 23, 2026, before generating histories 36–71. Use the 36 new independent 16-cell preparations specified by these unused IDs in the [fresh-preparation protocol](progenitor_fresh_forecast_protocol.md). Follow every adapted, initially double-positive cell through the intact sham and each feasible lowest-ID two-cell depletion. Retain all histories. The outcomes are simulated marker classes after 2600 model units.

## Information available at prediction time

Use the starting NANOG and GATA6 concentrations in each cell, the initial shared ligand concentration, the known kinetic constants and the planned removal IDs. Observations are exact simulated concentrations after 600 units of adaptation. Infer a cell's ERK gain once, before depletion, and carry it through each arm. Infer receptor abundance from its steady-state production and loss at the observed markers. Estimate ERK activity by solving the difference between normalized GATA6 and NANOG production-minus-loss residuals for zero on [0,1]. This difference increases with ERK. Use the nearest boundary if there is no root. Report boundary uses. Recover gain from the stationary ERK balance. Clip ERK to [1e-10, 1−1e-10] in the inversion for numerical finiteness. Ground-truth gains and post-depletion trajectories are reserved for scoring.

## Forecasts fixed before the cohort

1. **Constant ligand.** Keep the measured starting ligand level throughout.
2. **Fixed secretion.** Compute each survivor's ligand production from its starting NANOG level. Hold mean production fixed and solve the shared-pool production and decay equation analytically.
3. **Changing secretion (primary).** Evolve NANOG, GATA6 and the shared ligand. Let each survivor's current NANOG determine secretion. At each instant approximate receptor abundance and ERK activity by their steady-state values at the current markers, ligand and inferred gain. Full scoring trajectories retain finite receptor and ERK response times. No constants are fitted to these histories.

Apply the same previously fixed [16-unit duration and final-input rule](progenitor_fresh_forecast_protocol.md) to all three forecast waveforms at five-unit samples. Forecast GATA6-high, NANOG-high or double-positive for every tag. Record the primary reduced circuit's directly evolved endpoint marker as a secondary readout. Also score the duration rule with the actual waveform and true gain as a diagnostic, after sealing the prospective forecasts. Archive the complete forecast curves and per-tag calls with their hashes before any full post-depletion simulations are started.

## What counts as a successful forecast?

Primary arm is NANOG-high depletion. For each history compute the time-averaged absolute ligand error over 0–100 using trapezoidal integration at five-unit intervals, divided by its starting ligand. Average these errors equally over feasible histories, including histories without tags. Also report minimum and final ligand errors and results for the other arms.

The primary forecast passes the waveform criterion if mean early error is at most 2.5% of starting ligand and at least 25% lower than fixed secretion. It passes the cell criterion if it captures at least 80% of actual NANOG-high switches and its false-positive rate is at most 15%. Require at least five independent histories with switches and at least one negative tag. Both criteria are necessary for the joint claim. Report the counts, including false alarms and misses, and history-clustered percentile intervals across 4000 paired history resamples (seed 2026112319). Report per-history results, all four observed marker classes and scorer agreement. Scientific thresholds apply to point estimates. These are in-model forecasting criteria.

## Validation

Save all stochastic endpoints. Score only after verifying the seal. Reintegrate the full model with LSODA and Radau, including adaptation from the same stochastic histories. Require preserved tag and removal rosters, matching endpoint classifications, normalized physical path difference ≤ 1e-6, ligand-budget and bound violations ≤ 1e-9, and stable sampled markers, normalized rates and spans ≤ 1e-6 in [2300,2400] and [2500,2600]. Preserve unqualified arms and report scope if any fail. Repeat the reduced solver with Radau in histories 36–38 for every feasible arm. Require physical path agreement within 1e-6 in production-bound units and identical predicted markers. Perturbations and fits to new outcomes are outside this test.
