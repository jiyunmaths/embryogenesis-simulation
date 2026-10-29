# Persistent chemical states have distinct pulse responses in moving tissue

**All three existing histories show resolved low/high response differences for both pulse signs, in moving and frozen tissue.** The 36 moving paths and 18 timestep comparisons pass, together with a separate saved-data/BDF audit. The study finished 2026-10-16T21:34:02-04:00, after 11 h 20 min 9 s, using the original GPU solver. The run status is preserved; this assessment records scoped acceptance separately.

## What was tested

Use intact-coupling low/high endpoints at physical t330 from the accepted long study. For each preparation, apply a separate −10% or +10% target-activator pulse and compare with its own unperturbed continuation through t354. The geometry, polarity and chemistry continue evolving in moving paths; frozen controls retain initial transport. Both clocks start from the same refined endpoint. The primary window is 0–6; secondary is 0–24. No equal-geometry or equal-amount matching between low/high preparations is imposed.

For each species, response is log(pulsed/control) divided by the absolute log pulse factor. Low/high response distance is its time-weighted two-species RMS difference. A resolved difference must exceed both 0.01 and five times the measured combined waveform timestep uncertainty. This threshold is a numerical resolution rule, not a statistical significance test.

| Independent history | Moving response distance, −10%, primary window | Moving response distance, +10%, primary window | Result at both clocks |
| --- | ---: | ---: | --- |
| 1101 | 0.551884 | 0.535740 | Both resolved |
| 1102 | 0.552142 | 0.535719 | Both resolved |
| 1103 | 0.522289 | 0.523312 | Both resolved |

All corresponding frozen comparisons and all secondary-window comparisons also resolve the difference. These are three independent histories, not 36 independent embryos or 24 independent discoveries. The two pulse signs, clocks, arms and windows are nested comparisons.

![Signed primary response waveforms for the negative pulse](../archive/study-reviews/2026-10-16-moving-state-response/response-waveforms.png)

Solid lines show moving tissue, dashed lines frozen tissue; most overlap closely. Colors denote low/high preparations, not prescribed identities. The example figure shows the negative pulse; the table includes both signs.

## Behavioral finding

High preparations exhibit substantial inhibitor responses and larger normalized effects on surrounding cells. Primary inhibitor peak gains are about 1.54–1.69 in high preparations versus 0.00000985–0.00269 in low preparations. These are absolute log responses per absolute log input pulse, not raw concentration changes. High target activator responses briefly exceed the imposed perturbation magnitude; low activator peak gain is approximately one, including the pulse itself.

By elapsed 24, target deviations from their own controls are small: normalized absolute log deviations are below 1e-4. This is finite-window return close to a potentially drifting control, not proof of stationary or indefinite recovery. The 24-unit RMS distances are roughly half the 6-unit values because the longer averaging window contains a long quiet tail; this does not reverse the response distinction.

Moving and frozen primary distances differ by only about 1e-6–1e-4. Continued geometry evolution does not remove the response distinction in this assay, but the result does not demonstrate that continued mechanics is necessary to produce it. Initial geometric and network differences remain embedded in both arms.

## Important dose and context limitation

Equal fractional inputs are not equal absolute amounts. For the +10% pulse, high-preparation activator doses are approximately **38.90×, 38.74× and 1174.38×** the low-preparation doses in histories 1101, 1102 and 1103 respectively; negative doses have the corresponding absolute ratios. Dividing responses by a log fractional dose does not remove this absolute-dose difference or the dependence of nonlinear kinetics on baseline concentrations. Low/high states can also differ in geometry and neighbor chemistry. The finding therefore establishes a state-and-context-dependent response phenotype under fractional stimulation, not equal-dose sensitivity, cell autonomy or molecular lineage identity.

## Numerical review

All 18 full-path timestep comparisons pass. Maximum chemical log discrepancy is 1.06e-06 (limit 0.005); maximum normalized response-waveform discrepancy is 2.966e-06 (limit 0.01). The latter is far smaller than the observed low/high response distances. Relative transport discrepancy is at most 7.565e-08; no unmatched observations occur.

The [independent audit](../archive/study-reviews/2026-10-16-moving-state-response/review.json) verifies source/input/output hashes, recomputes response distances, resolution labels, peak gains, neighbor effects and endpoint waveforms, checks initial pulse targeting and amount records, and recomputes paired trajectory errors. It checks every saved observation for positivity, matching IDs/times, conservation, boundary occupancy and cell connectivity. All 36 frozen references are independently integrated with BDF: maximum log error 1.073e-10; maximum normalized target waveform difference 1.047e-09. Frozen duplicate-clock agreement is expected because their initial arrays and ODE are identical; the independent solver checks provide their numerical validation.

Recorded CPU prefixes and exact restarts at start and elapsed 6/12 pass. Every-step physical gates and exact GPU replay are verified execution records, not rerun by the audit. Maximum volume error is about 1.052%, minimum radius exceeds 8.51 voxels, clipping is zero, and dilution error is at most 4.45e-16. Maximum independently checked transport residual is 5.551e-16. See the [registered design](moving_state_response.md) and [machine-readable acceptance](moving_state_response_assessment.json).

## Scientific conclusion and next test

Persistent chemical preparations also have reproducibly different responses under declared stimulation conditions in evolving tissue. This adds behavioral evidence to the earlier persistence result. All cells still obey the same reaction equations; no new identity variable or biological function has been demonstrated. The assay uses mature inherited preparations, not uninterrupted spontaneous differentiation from a zygote.

The next priority is **amount-matched stimulation**: choose a common small signed activator amount per history that remains positive in both preparations, compare each with its own control, and measure raw and dose-normalized responses. Begin with inexpensive frozen references and then check selected moving cases on the original GPU backend. Subsequently separate local chemical state from neighbor/geometry context with matched swaps. Do not infer identity or autonomy from the present unequal-dose comparison alone.

No new simulation was launched during this review. The user-stopped optimized qualification remains stopped; no optimized-backend results enter this scientific assay. README/manuscript/results-ledger claims remain unchanged pending a dedicated synthesis.
