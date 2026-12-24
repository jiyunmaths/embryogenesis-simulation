# One pre-depletion ERK activity reading improved switch specificity

A single cell-matched reading of the active ERK fraction met the registered forecast criteria at 2% ERK measurement CV. GATA6, NANOG and ligand measurements also had 2% CV. The reading reduced the false-positive rate from **30.1% to 8.9%** and mean early ligand error from **3.39% to 1.93%** of starting ligand. It also reduced the fraction of actual NANOG-high switches detected from **96.2% to 82.3%**. The 95% history-bootstrap interval for detection was **75.0–88.9%**, spanning the 80% acceptance threshold. The pass is based on the prespecified pooled point estimate. [Protocol](progenitor_erk_reading_protocol.md) · [Scores and intervals](../archive/study-reviews/2026-11-23-progenitor-erk-reading/summary.json)

## Which forecast improved?

We followed the same 126 initially double-positive cells in 36 simulated histories after removing two NANOG-high cells per history. Twenty-three tagged cells from 19 histories became NANOG-high. Sixteen paired readings of each preparation yielded 368 positive and 1,648 negative forecast opportunities. Histories are the independent simulation units. The estimator used a single simulated activity fraction from each cell at the intact, adapted starting time, the noisy markers to estimate receptor abundance, and the noisy shared ligand to infer ERK sensitivity. The forecast used this estimate both to evolve the ligand pool and to interpret the resulting signal in each tag.

| Sensitivity information before depletion | Switches detected | False alarms | Early ligand error |
|---|---:|---:|---:|
| Marker and ligand snapshot | 354/368 (96.2%) | 496/1,648 (30.1%) | 3.39% |
| Same snapshot plus cell-matched ERK reading | 303/368 (82.3%) | 147/1,648 (8.9%) | 1.93% |
| Same ERK readings shuffled within observed marker class | 32/368 (8.7%) | 700/1,648 (42.5%) | 4.72% |
| Exact assigned gain, simulation benchmark | 364/368 (98.9%) | 26/1,648 (1.6%) | 0.49% |

The matched ERK reading corrected 398 former false alarms and introduced 49. This gives a 70.4% net reduction (95% interval 63.5–77.4%). It rescued nine missed switches and lost 60 switches that the marker-based estimate had detected. The loss of 13.9 percentage points in sensitivity failed the separate secondary criterion allowing a loss of at most five points. For the primary arm, the false-positive rate interval was 6.3–12.0%, and the early ligand error interval was 1.71–2.17%. The fixed-secretion baseline had 9.67% early error. [Paired results by history](../archive/study-reviews/2026-11-23-progenitor-erk-reading/histories.json)

The shuffled control reassigned 7,941 of 8,064 surviving-cell readings while preserving the ERK distribution within each observed marker class. The decrease in accuracy shows that pairing activity with the cell's own marker values contributed information in this model. In the primary arm the median absolute error in the inferred gain was 1.99%.

## How precise did the activity reading need to be?

With marker and ligand error fixed at 2%, the forecast passed at all tested ERK CVs through **2%**. At **3%** ERK CV it detected 77.4% of switches, below the 80% target. The false-positive rate (12.3%) and early ligand error (2.23%) still passed. Even with an exact activity measurement, sensitivity was 92.4% and the false-positive rate was 3.9%. The estimator still had to infer gain using noisy ligand and marker readings.

![Marker and ligand forecast accuracy across ERK precision levels, with a within-class shuffle control](../archive/study-reviews/2026-11-23-progenitor-erk-reading/erk_precision.png)

Shading shows 95% intervals from 4,000 paired history resamples. The diamonds show shuffled readings at 2% ERK CV. Horizontal lines mark the absolute acceptance limits. The joint decision also required a 25% improvement on fixed secretion.

## Scope and verification

This sensitivity study uses previously characterized simulated histories, an adapted starting state and an instantaneous observation of ERK in calibrated fractional units. The CVs are assumed, and the reporter's delay, background and activity-to-intensity calibration were outside the observation model. Independent histories would test how reliably the 2% operating point clears the sensitivity threshold. Experimental use would also need an independently characterized ERK reporter.

All 5,184 population forecasts finished. The original marker-only and exact-gain comparator counts and waveform errors were recovered. An independent forward-balance calculation and a separate duration readout verified the saved gains and calls. All 18 prespecified LSODA/Radau comparisons passed, with largest normalized difference 6.76 × 10⁻⁹. No primary ERK measurements required clipping. [Registration](../archive/study-launches/2026-11-23-progenitor-erk-reading/registration_pins.json) · [Forecast hashes and solver checks](../archive/study-launches/2026-11-23-progenitor-erk-reading/seal.json) · [Trajectories and simulated observations on data4](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/progenitor-erk-reading-v1)
