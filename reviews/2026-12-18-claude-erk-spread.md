# How much do inner cells differ in the signal they read? Simon et al. 2020 data

Written 18 December 2026 by Claude. The user approved downloading three data files from the Simon et al. 2020
repository (GitHub `therealkatlab/Simon2020`, `R_and_data/`: `Lineage_12hr.csv`, `PD03.csv`, `totals1.csv`,
about 4 MB; checksums in the folder of the same name). The data stay in the scratch folder; the scripts and their
outputs are kept here. No model run, no change to the model or to registered files.

The data: live ERK reporter (cytoplasm-to-nucleus ratio, C:N) in single cells of 17 embryos filmed for 12 hours at
15-minute intervals from fewer than 32 to about 128 cells, each cell's end identity from immunostaining; and 2-hour
films at 5-minute intervals of 5 control and 4 MEK-inhibited embryos (the reporter's floor).

## Summary

1. **The measured spread is large: about 17% between inner cells at 32–64 cells, after removing the reporter's
   own spread.** The model needs about 5%. The 3D model has 0.3–1%, twenty to fifty times less than the embryo.
2. **It is neither fixed nor fast.** A cell's deviation keeps a correlation of 0.48 after 1 hour, 0.36 after
   2 hours and 0.21 after 6 hours.
3. **With the measured size and memory, the frozen circuit keeps 0.62–0.68 of its primitive endoderm at half
   Fgf4** (grid model). That is graded, around the top of Kang's range, instead of zero.
4. **But in the embryo ERK predicts fate only moderately** (AUC 0.57–0.76 by time window), while in the model it
   predicts almost perfectly (0.88–0.95). The embryo's fate choice depends on more than the signal level; the
   model's threshold on a single input is too tight.

## 1. Size of the spread

Spread across inner cells of each cell's mean C:N over a 2-hour window (coefficient of variation, per embryo):

| Films | Stage | Embryos | CV across inner cells |
|---|---|---|---|
| 12 h, first 2 h of each track | fewer than 32 cells | 1 | 0.08 |
| 12 h, first 2 h of each track | 32–64 cells | 13 | 0.10–0.34 (median 0.20) |
| 2 h, control | 32–90 cells | 5 | 0.22–0.34 |
| 2 h, MEK inhibitor (floor) | 32–90 cells | 4 | 0.11–0.25 |

The inhibitor removes ERK signalling, so its spread is the reporter's own cell-to-cell variation plus any residue.
In absolute units: control 32–64 cells, mean C:N about 1.3 and standard deviation about 0.26; inhibitor, mean about
0.93 and standard deviation about 0.13. The biological part is about √(0.26² − 0.13²) ≈ 0.23, or **about 17% of the
mean ratio**. Measured above the inhibitor floor it is larger still (around 60%). The reporter ratio is not linear
in kinase activity, so the conversion is approximate; every reasonable reading is several times above 5%.

Within a cell, the ratio fluctuates by a CV of 0.16 over 2 hours in controls and 0.05 under the inhibitor: much of
the spread is ERK pulses, as both papers describe.

## 2. Persistence

Correlation between a cell's deviation from its embryo's mean at time t and at t + lag (inner parent tracks, before
64 cells; about 1,300–4,000 pairs per lag):

| Lag | 15 min | 30 min | 1 h | 2 h | 4 h | 6 h |
|---|---|---|---|---|---|---|
| r | 0.74 | 0.61 | 0.48 | 0.36 | 0.26 | 0.21 |

A fast part (reporter noise and pulses) and a slow part lasting many hours. In model time (1 unit ≈ 1.6 h) the
memory is roughly 1–4 units.

## 3. Does ERK predict fate in the embryo?

Each track's mean deviation in 2-hour windows against its end identity (PrE against epiblast):

| Window | PrE / Epi tracks | Mean deviation PrE / Epi | AUC [95%] |
|---|---|---|---|
| 0–2 h | 23 / 35 | +1.4% / −13.7% | 0.66 [0.52, 0.81] |
| 2–4 h | 28 / 50 | +9.4% / −11.5% | 0.76 [0.64, 0.86] |
| 4–6 h | 32 / 51 | +4.6% / −6.2% | 0.64 [0.52, 0.76] |
| 6–8 h | 41 / 54 | +3.9% / −6.8% | 0.63 [0.51, 0.75] |
| 8–10 h | 39 / 52 | +4.6% / −4.4% | 0.62 [0.50, 0.74] |
| 10–12 h | 42 / 59 | +2.1% / −0.4% | 0.57 [0.46, 0.68] |

Higher ERK biases a cell towards primitive endoderm, but weakly. (Restricting to parent tracks before 64 cells,
with daughters' identities pooled, gave AUC 0.54 on 47 cells.)

## 4. The frozen circuit with the measured spread (grid model)

5 × 5 grid, frozen equations, gain 1.15, spread in the signal each cell reads, 12 histories per row:

| Spread SD | Memory | PrE % full dose | PrE % half Fgf4 (kept) | AUC, early signal → fate |
|---|---|---|---|---|
| 0.05 | fixed | 58.0 | 20.3 (0.35) | 0.93 |
| 0.05 | 1.25 units | 58.0 | 0.0 (0.00) | 0.93 |
| 0.10 | fixed | 58.0 | 26.3 (0.45) | 0.94 |
| 0.10 | 1.25 units | 59.0 | 36.3 (0.62) | 0.92 |
| 0.20 | fixed | 58.7 | 27.0 (0.46) | 0.95 |
| **0.20** | **1.25 units** | **57.7** | **37.0 (0.64)** | **0.89** |
| 0.20 | 4 units | 58.0 | 39.7 (0.68) | 0.89 |

- At the measured size (about 0.17–0.20) and memory (1–4 units), half Fgf4 keeps 0.62–0.68. Kang's two readings
  give about 0.4–0.6, so this is at or a little above the top; the registered half-dose band (0.25–0.85) is met.
- The wild-type split does not move (58%).
- A fluctuating spread works better than a fixed one at the same size: fluctuations let more cells cross the fold.
- In every case the model's fate follows the early signal far more closely (AUC 0.88–0.95) than the embryo's does
  (0.57–0.76). The model decides at once from the first signal it reads; the embryo does not.

## 5. What this means

- **The 3D model is the outlier.** Its cells read nearly identical signal because the ligand is pooled (fast
  exchange through the cavity). The embryo's cells differ by about 17%, with hours of memory. This uniformity is the
  root of the half-Fgf4 failure, and probably of the over-synchronous fates as well.
- **A measured value now exists for the size and the memory of the spread**, from a dataset the model was never
  fitted to. Under the freeze rule that makes it admissible.
- **Where it comes from is not settled.** Pokrass et al. place it at mitotic exit, partly inherited from the mother
  cell. Its form in the model would be a fluctuating per-cell term, which is noise in the signal reading.
- **The embryo's weak fate prediction says the model is missing a second source of variation** in the circuit
  itself: Allègre et al. found random marker variability at 16 cells that survives loss of NANOG, GATA6 and FGF
  signalling. Adding only the signal spread would leave the model's fate too tightly tied to the signal.

## Decision for the user

A measured, fluctuating per-cell spread in signal reading conflicts with the strategy of 26 November (identity
emerges from one early fluctuation and the equations, without reduced-pool noise). The value here is measured, not
calibrated, which answers the concern about calibration drift but not the one about noise. Options:

1. **Accept a measured noise term** in the signal reading (SD about 0.17, memory about 2 units) and test it in a
   registered 3D study on the frozen configuration: control, half Fgf4, half Gata6. The grid predicts a pass on
   half Fgf4 with an unchanged wild type; the 3D run would test whether geometry, divisions and the commitment
   memory change that, and whether fates become less synchronous.
2. **Keep the strategy** and look for a deterministic source of the same spread (for example division timing and
   inheritance, as Pokrass suggests). A new mechanism, with the measured size and memory as its target.

## Limits

- One dataset; 13 embryos at 32–64 cells. The reporter ratio is non-linear and its floor spread is only estimated.
- Identities in the 12-hour films come from end-point staining; daughters are tracked as separate tracks.
- The grid model has no division, cavity, commitment memory or reaction clock.

## Source

Simon CS, Rahman S, Raina D, Schröter C, Hadjantonakis AK (2020). Developmental Cell 55:341–353.
https://pmc.ncbi.nlm.nih.gov/articles/PMC7658048 ; data https://github.com/therealkatlab/Simon2020
