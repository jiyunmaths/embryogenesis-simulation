# One pre-depletion ERK activity reading per cell

Registered November 23, 2026 before generating the activity-assisted predictions. The [known-gain study](progenitor_known_gain_assessment.md) showed that access to assigned gains can rescue the forecast. The experimental question here is whether a simulated measurement of active ERK at one time supplies enough information about gain.

## Cohort, inputs and estimator

Retain histories 36–71, the original NANOG-high cell pair removed in each history, all 126 initially double-positive tags, and all 16 archived draws with 2% joint GATA6, NANOG and shared-ligand measurement CV. The outcomes and prior comparator scores are known. Hold the measured markers and ligand fixed under every comparison for a given history and draw. Treat the starting tags and target identities as separately ascertained. Use the fourth cell variable at the saved intact, 600-unit adaptation endpoint as the latent active ERK fraction. Generate one synthetic observation per cell before depletion. The sensor is instantaneous and measures activity in the model's calibrated fractional units. No post-depletion observations enter the forecast.

Use the mean-one lognormal multiplier exp(s z − s²/2), s² = log(1 + CV²), with independent cell draws from PCG64 seeded [2026112324, history, draw]. Use the same Gaussian draws across ERK precision levels to support paired comparisons. The ERK draws are independent of the archived marker and ligand errors. Primary ERK CV is 2%. Secondary ERK CVs are 0%, 0.5%, 1%, 3%, 5%, 10% and 20%, while all other readings remain at 2%. Zero ERK error still leaves error in the other three inputs.

Infer receptor abundance R from noisy GATA6 and NANOG by the previous steady-state expression. For measured ERK fraction e and measured ligand F, solve the stationary ERK equation for gain:
  
$$
\widehat g=\frac{v_{\rm in}e}{K_i+e}\,
\frac{K_a+1-e}{1-e}\,
\frac{F+K_d}{v_a\widehat R F}.
$$

The estimator uses the direct ERK reading in place of the marker-derived ERK estimate. Clip e to [1e-10, 1−1e-10] only for the inversion and record clipping. Use the assigned gain only in the archived comparator and after forecast sealing to assess estimation error. Use the estimated gains throughout surviving-cell dynamics and the frozen 16-unit duration rule. Save the direct endpoint marker as a secondary readout.

## Matched controls and registered expectations

Compare the new primary arm against the previous forecasts made with marker-inferred gains and with assigned gains. As a specificity control at 2% ERK CV, shuffle the same ERK readings within each surviving marker class called from the *noisy* markers. Rotate a random ordering within each class, using PCG64 seeded [2026112325, history, draw]. Leave singleton classes as observed. This preserves the distribution in each class but disrupts within-class pairing wherever possible. Include all 36 histories, including those without tags, in waveform scoring.

We expect the primary arm to pass the existing forecast criteria. Detect ≥80% of true NANOG-high switches with false-positive rate ≤15%, and predict early ligand with mean absolute error ≤2.5% of starting ligand and ≥25% improvement over fixed secretion. Compute ligand error at five-unit samples over 0–100, weighting histories equally. Use pooled tag/draw counts for the cell criteria. As a secondary comparison, ask whether the new primary arm removes more than half of baseline false alarms net of new ones and loses at most five percentage points of switch sensitivity. Report corrected and introduced errors, misses rescued and true positives lost. Assess the tested range of ERK precision without interpolating a cutoff. Report medians of absolute relative gain errors and history-clustered percentile intervals for the primary metrics/differences using 4000 paired samples of whole histories (PCG64 seed 2026112326). Repeated observations are technical draws.

## Verification

Pin the input manifests, protocol and code before generating predictions. Check the reference, parent noisy observations and known-gain comparator hashes. Seal per-history forecasts before scoring. Independently reconstruct the gain from the observed ERK, markers and ligand via a forward-balance check and reconstruct duration calls from saved waveforms. Confirm marker and exact-gain comparator counts and waveform errors at 2% CV. Use the two-solver path/marker checks, limits and bounded numerical refinement of the preceding study on draw zero of histories 36 and 57 in each new condition. Preserve and flag unqualified conditions. Record all synthetic readings, survivor identities, gains, waves, endpoint calls and solver checks on data4. This tests a direct activity observation under a known kinetic model. Reporter calibration, delay, offsets and stage dependence require separate evidence.
