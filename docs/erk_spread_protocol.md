# Measured spread in signal reading on the frozen configuration: protocol (`erk-spread-v1`)

Written 18 December 2026, before any run of any arm. Runner: `benchmarks/erk_spread.py`. Independent verifier:
`reviews/2026-12-18-claude-erk-spread-verify.py`. Unit tests: `tests/test_erk_spread_study.py`. The user asked for
this test on 18 December ("Yes, test it in 3D") after the desk work in `reviews/2026-12-18-claude-dose-cliff.md`,
`reviews/2026-12-18-claude-circuit-screen.md` and `reviews/2026-12-18-claude-erk-spread.md`.

## Summary

- **Question.** In the frozen configuration every cell reads almost the same signal (cell-to-cell spread 0.3–1%),
  and half Fgf4 gives the knockout phenotype (`half-dose-v1`). Embryo inner cells differ by about 17% in ERK
  activity, with hours of memory (Simon et al. 2020 data). Does adding that measured spread to each cell's signal
  reading rescue the heterozygote without disturbing the wild type?
- **What is added.** One term, both of whose values come from a measurement the model was never fitted to. No other
  setting changes.
- **What is run.** Fifteen runs: five histories (1501–1505), each with the spread alone, the spread with half Fgf4
  secretion, and the spread with half GATA6 production. The frozen controls without the spread are the existing
  runs registered by `half-dose-v1` and are not rerun.
- **What would count as a pass.** Half Fgf4 keeps at least a quarter of the spread control's primitive endoderm in
  four of five histories, the ratio of mean shares lies in 0.25–0.85, the epiblast share rises, and the spread does
  not move the wild-type primitive-endoderm share by more than 0.10 in four of five histories.
- **Cheap prediction, made before building** (grid model, frozen equations, these values): half Fgf4 keeps 0.49 of
  the primitive endoderm at gain 1.0 and 0.67 at gain 1.15; the wild type is unchanged (56.6% and 57.2% against 58%
  without the spread). The 3D run tests whether divisions, geometry, the reaction clock and the commitment memory
  change that.

## 1. The term and its values

Each cell reads `gain × (1 + s_i(t)) × (weighted ligand level) + offset`. The offset (commitment memory) is not
multiplied. `1 + s` is held at or above 0.05.

- **s_i** is an Ornstein–Uhlenbeck process with standard deviation **0.17** and correlation time **3.9 model units
  (6.2 h)**. It is advanced once per network step, with one standard normal deviate per cell fixed by (history,
  step start, lineage address), so every arm of a history sees the same values.
- **At the zygote s = 0.** A daughter starts from its mother's value (Pokrass et al. 2020: daughters' ERK follows
  the mother's, sisters alike) and then evolves on its own.

**Where the values come from** (`reviews/2026-12-18-claude-erk-spread.md`):
- *Size.* Simon et al. 2020, 13 embryos at 32–64 cells: the between-cell standard deviation of each inner cell's
  2-hour mean ERK reporter ratio is about 0.26 in control embryos (mean ratio 1.3) and about 0.13 under MEK
  inhibition (the reporter's floor). The biological part, √(0.26² − 0.13²) ≈ 0.23, is 17% of the mean ratio.
- *Memory.* The correlation of a cell's deviation from its embryo's mean at lags of 1, 2, 4 and 6 h is 0.48, 0.36,
  0.26 and 0.21. A least-squares fit of ln r against lag gives a correlation time of 6.2 h (1 model unit = 1.6 h,
  so 3.9 units) with intercept 0.53; the faster part (reporter noise and pulses) is not modelled.
- *Declared assumption.* A relative spread in the reporter ratio is taken as the same relative spread in the
  signal the cell's network reads. The reporter is not linear in kinase activity; measured above its floor the
  spread would be larger (about 60%), so 0.17 is the conservative choice.

**Freeze rule.** The value is from an independent measurement, so the term is admissible. It is accepted into the
configuration only if it also explains at least two results it was not chosen against: half Fgf4 (Kang 2013; items
S2–S4) and one more of half Gata6 (Schrode 2014; S6 and S7 together), the 64–89-cell stage table (S8) or slower,
less synchronous settling (S9).

**Conflict declared.** A per-cell fluctuating term conflicts with the identity strategy of 26 November (identity
from one early fluctuation and the equations, no noise). The user chose to test it.

## 2. Model, arms and runs

The frozen configuration: `coupled-lead-confirmation-v1`'s control (`clc.options('control')`) at step 0.0625,
on the frozen reference model, to t = 27 (128 cells). GPU energy gradient (declared; runs are not exactly repeatable,
2–3 cells).

| Arm | Change | Histories | Runs |
|---|---|---|---|
| `spread_control` | spread | 1501–1505 | 5 |
| `spread_fgf4_half` | spread, secretion × 0.5 | 1501–1505 | 5 |
| `spread_gata6_half` | spread, GATA6 production × 0.5 | 1501–1505 | 5 |
| frozen control (existing, hashes pinned) | none | `control_fine` 1501, 1502; `half` 1503–1505 | 0 new |

The dose changes are those of `half-dose-v1` (its model class is imported, not edited). Its no-spread heterozygote
runs are read in the assessment as the comparison without the spread; they are not scored here.

Two workers on the GTX 1080 Ti at low priority (another agent's study holds two processes on each card). The control
and half-Fgf4 runs of every history go first, the half-Gata6 runs last. About 4.5 h per run, so about 36 h in all,
the primary pairs in about 24 h.

History 1316 is the build check: every arm and the spread off, to t = 10, plumbing asserted, no fate or shape
reading printed.

## 3. Readings

All fate readings are on ICM-class cells at the last saved step (t = 27) unless a stage is named. As in
`half-dose-v1`: PrE share (GATA6-high / ICM-class), EPI share (NANOG-high / ICM-class), stage tables (frame means
by cell number), shape at 128 cells (strictly inside, inside, side cosine), cavity water at the end. New:

- **Settling time**: from 32 cells, the time from reaching 10% to reaching 90% of the final GATA6-high share
  (read only when at least 3 ICM-class cells are GATA6-high at the end).
- **Fate prediction**: each decided final ICM-class cell's mean spread value (its own, or its ancestor's) over
  12 ≤ t < 16 (around 64 cells, before the gain switch), against its end label; AUC for GATA6-high above
  NANOG-high, pooled over the five spread controls. The embryo's value is 0.57–0.76 by time window.
- **Clean run**: `half-dose-v1`'s rule (finished at 128 cells, ligand error ≤ 1e-9, water ledger residual
  ≤ 0.01 pL, 96 unequal divisions, geometry saved, half step, the arm's dose at every network step), plus the
  registered spread applied at every network step and recorded at every saved step.

## 4. Items

"Most" means at least four of five histories. "Kept" is a heterozygote's PrE share divided by its own history's
spread control.

| Item | Statement | Forecast |
|---|---|---|
| S1 | all 15 runs clean | 0.80 |
| S2 | half Fgf4: kept ≥ 0.25 with at least one GATA6-high cell, in most histories | 0.55 |
| S3 | half Fgf4: ratio of mean PrE shares within 0.25–0.85 | 0.50 |
| S4 | half Fgf4: EPI share higher than the spread control in most histories, mean rise ≥ 0.05 | 0.90 |
| S5 | spread control: PrE share within 0.10 of the frozen control in most histories | 0.65 |
| S6 | half Gata6: kept ≥ 0.25 with at least one GATA6-high cell, in most histories | 0.55 |
| S7 | half Gata6: PrE share lower and EPI share higher than the spread control in most histories | 0.85 |
| S8 | spread control: five-history 64–89-cell table within 10 points of 17 / 35 / 48 in every entry | 0.25 |
| S9 | spread control: settling time ≥ 1 unit longer than the frozen control in most histories | 0.45 |
| S10 | spread control: fate prediction AUC ≤ 0.80 | 0.30 |
| S11 | spread control: strictly inside at 128 cells within 4 cells of the frozen control in most histories | 0.60 |
| S12 | every run: cavity 335–525 pL and inner mass opposite the cavity (cosine ≤ −0.9) | 0.80 |
| S13 | half Fgf4: ≥ 50% undecided at 32–63 cells in most histories | 0.08 |

**Reading rule (set now).** The spread rescues the Fgf4 heterozygote if S2, S3 and S4 are true and S5 is true. It
is accepted under the freeze rule if, in addition, S6 and S7 together, or S8, or S9 are true.

## 5. Baselines

1. **No spread** (`half-dose-v1`): half Fgf4 keeps 0 in five of five histories; half Gata6 keeps 0.25–0.53.
2. **The grid prediction** above (kept 0.49–0.67, wild type unchanged).
3. **Kang 2013**: about 0.4–0.6 of the wild-type share kept (two readings of one sentence).

## 6. Discipline

- Registered before any run of any arm; forecasts and thresholds are fixed in the runner.
- The study runs once. Failed or unclean runs are kept and reported; nothing is rescued or rerun.
- The verifier was written before any outcome and is pinned with the runner, this protocol and the tests, together
  with every file `half-dose-v1` pinned.
- Anything read after the scored items is labelled post hoc.
- The FGF4 addition and release data stay closed.

## 7. Limits

- One dataset (Simon et al. 2020) sets both values; the reporter-to-signal mapping is assumed.
- Only the slow part of the measured spread is modelled; the fast part (pulses, reporter noise) is left out.
- The embryo's weak fate prediction suggests variation inside the circuit as well; this study adds none.
- One run per history and arm.
