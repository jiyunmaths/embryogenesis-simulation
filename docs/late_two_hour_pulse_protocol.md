# Two hours of late FGF/ERK inhibition in the mouse inner cell mass

Design recorded on 21 November 2026, before extracting marker counts in the test arm. The published qualitative result (some cells retain GATA6) and the earlier four-hour analysis were known. The new target is Figure 4C **arm b**, vehicle for six hours after E3.25 collection, then combined FGFR/MEK inhibition during hours 6–8 and fixation at hour eight. Seven embryo rows are indicated by the sheet layout. All times below are culture hours. [Bessonnard et al., Figure 4A and Table S1](https://pmc.ncbi.nlm.nih.gov/articles/PMC5612930/)

## Forecast

Use the source workbook pinned in the [four-hour protocol](stage_inhibition_pulse_protocol.md). Use only the following published arms in the forecast phase.

| Input | Use |
| --- | --- |
| Fig. 2C untreated vehicle at 4 h and 6 h | Estimate the state composition at the **start** of the four-hour calibration and two-hour test pulses respectively. |
| Fig. 4C arm c, four-hour late pulse | Estimate rates from these already reviewed training endpoints. |
| Fig. 4C arm a, eight hours of vehicle | Endpoint comparator and training input for ICM size. |

Score GATA6-positive cells (GATA6-only plus double-positive) and cells coexpressing NANOG and GATA6 (double-positive). The primary targets are absolute fractions, averaged equally across embryos. Report mean cell counts per embryo, aggregate counts and denominators separately. All cells in the published ICM classes remain in the denominator.

The primary population model lets GATA6-only cells acquire NANOG and then lose GATA6. If x is the GATA6-only fraction and y the double-positive fraction, dx/dt = −k1 x and dy/dt = k1 x − k2 y. The remaining cells are NANOG-only. Both rates are constant during inhibition. Determine k1 analytically from the 4 h training start and end, then solve for a nonnegative k2 that reproduces the training end. Apply those same rates for two hours using the 6 h vehicle composition as the starting state. Rates describe changes in population fractions. Fixed embryos, possible differential division, and possible differences between experimental series limit a single-cell transition interpretation. An infeasible fit is a failed model.

Compare with (i) independent exponential exits of each starting class directly to NANOG-only, fit to the same four-hour data, (ii) the arithmetic midpoint between the observed 0 h and 4 h pulse endpoints at the common fixation age, (iii) no effect versus the age-matched vehicle and (iv) complete conversion to NANOG-only. No model is selected or refit after inspecting arm b.

For absolute counts, predict the mean total ICM size at fixation as the arithmetic midpoint of the vehicle and four-hour treated mean ICM sizes, then multiply the fraction forecasts by that size. For aggregate counts multiply by the seven design rows. These are fractional *expected* counts, conditional on comparable group sizes and negligible dependence of fraction on size. Report the actual total and the unweighted range of observed counts per embryo once scored.

## Assessment rules

Record all predicted fractions and counts and the code, protocol and workbook hashes before extracting b's counts. Use the four-hour benchmark's practical criterion, ≤10 percentage points absolute error on **each** marker fraction. Report both signed errors, all baselines and raw counts even on failure. For descriptive uncertainty in the observed fractions, resample seven embryos with replacement as whole units, 10,000 draws, seed 20261121. These are intervals for the group means conditional on the sampled collection. Batch/litter identifiers and independent fluorescence calibration are unavailable. Check conservation, physical fractions, reproduction of both fitted four-hour endpoints, and numerical propagation against an independent matrix-exponential or differential-equation calculation. No model-to-fluorescence conversion, individual-cell lineage forecast or blind external cohort claim follows from this comparison.
