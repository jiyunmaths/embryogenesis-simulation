# Half-dose test of the frozen configuration: protocol (`half-dose-v1`)

Written 17 December 2026, before any run of either arm. Runner: `benchmarks/half_dose.py`. Independent verifier:
`reviews/2026-12-17-claude-half-dose-verify.py`. Unit tests: `tests/test_half_dose_study.py`.

## Summary

- **Question.** The configuration was frozen on 17 December. Does it predict what happens to an embryo carrying one
  working copy of *Fgf4* or of *Gata6*? No setting was ever chosen against these two results, so this is the first
  untuned test under the freeze rule (`docs/parameter_ledger.md`, sections 7 and 9).
- **What is run.** Ten new runs: five histories (1501–1505), each with the signal secretion rate halved and, in a
  separate run, with the GATA6 production rate halved. Everything else is the frozen configuration at the converged
  time step (0.0625). The controls are the five existing half-step runs of the same histories, which are not rerun.
- **What would count as a pass.** In both embryos the primitive endoderm is reduced but still present, and the
  epiblast is enlarged. The model passes an arm if GATA6-high cells of the inner mass fall, stay above a quarter of
  the control's share, and NANOG-high cells rise.
- **Why it can fail in two opposite ways.** "Heterozygote equals wild type" fails the direction items. "Heterozygote
  equals null mutant" fails the items that require primitive endoderm to be kept. Only an intermediate response passes.
- **My expectation.** The model responds too strongly: I expect the halved signal to remove nearly all GATA6-high
  cells and to end the early undecided period too soon. The halved GATA6 arm is closer to even odds.

## 1. Published results used as targets

Both papers were read in full text on 17 December 2026 before this protocol was written.

**Fgf4, one copy** (Kang, Piliszek, Artus, Hadjantonakis 2013, Development 140:267–279, PMC3597205).
- Up to the 32-cell stage GATA6 and NANOG are co-expressed in the inner cells of every genotype.
- From about 64 cells, heterozygous embryos have an inner mass with both NANOG-positive and GATA6-positive cells.
- The proportion of the inner cell mass is not different between genotypes.
- Heterozygotes have a reduced proportion of primitive endoderm cells; the text gives 9% at about 60–80 cells and 7%
  above 80 cells. The sentence does not say whether these are the reductions or the remaining proportions, and the
  figure is in the supplement, which I have not seen. Either reading leaves primitive endoderm at roughly 40–60% of
  the wild-type share. The abstract also reports more NANOG-positive epiblast cells.
- With no copy, the inner mass is entirely NANOG-positive from 64 cells and no GATA6-positive cells remain.

**Gata6, one copy** (Schrode, Saiz, Di Talia, Hadjantonakis 2014, Developmental Cell 29:454–467, PMC4103658).
- The number and the proportion of primitive endoderm cells are significantly reduced (25 heterozygous against 17
  wild-type embryos) and the number of epiblast cells is increased.
- Primitive endoderm specification is slower, and cells co-expressing both markers persist to later stages; in the
  wild type specification is complete by about 100 cells.
- Epiblast specification is as abrupt as in the wild type and slightly earlier.
- With no copy there is no primitive endoderm and every inner cell expresses NANOG.

Two further papers on the same phenotypes were found by search and not read: Krawchuk et al. 2013 (Developmental
Biology 384:65–71) and Bessonnard et al. 2014 (Development 141:3637–3648). They are not used as targets.

## 2. The model and the two changes

**Frozen configuration, unchanged.** The control of `coupled-lead-confirmation-v1` (`clc.options('control')`: `k` 1.5
from 32 cells, lock, soft seal ×100, four descent steps, orientation 0.8, cohesion ×0.5, reaction clock 3 with zone
0.4, cavity-face exponent 3, unequal inheritance 5% from 32 cells, commitment time 0.5, signal gain ×1.15 from t = 16)
on the frozen reference model, pump on at 32 cells, one extra division round, runs to t = 27 (128 cells). Time step
0.0625, the step at which shape and timing are converged (`coupled-lead-step-convergence-v1`).

**Arm `fgf4_half`.** Every cell's signal secretion capacity is multiplied by 0.5 at every network step from t = 0.
Uptake, decay, exchange and the reading of the signal are untouched.

**Arm `gata6_half`.** The GATA6 equation is (P − G)/τ_g with production P = S/(1 + N²). Production is multiplied by
0.5; decay is untouched. The change is made on the concentration equations, below the reaction clock, so the clock
scales the halved production as it scales the native one. The NANOG and signal equations are untouched.

**Not changed, and declared as conditions.**
- The zygote starts in the wild-type starting state in both arms. No maternal supply is modelled.
- Labels use the model's standard thresholds. A fully GATA6-high cell with halved production still sits far above
  the GATA6 threshold (0.224 in model units), so the labelling is not affected by the halving itself.
- The commitment memory reads the absolute GATA6 level against its frozen threshold (1.0), and the reaction clock
  reads the NANOG–GATA6 balance. Both therefore respond to the halved GATA6. That is part of the prediction.
- The frozen configuration contains per-cell random draws (5% unequal inheritance from 32 cells, spread in commitment
  time). These are in tension with the equation-driven identity strategy and remain an open decision for the user.
- The signal gain switch at t = 16 is hand-set and is applied in both arms as in the control.
- Runs use the GPU energy gradient and are not exactly repeatable. The quarter-step runs of histories 1501 and 1502
  are read beside their half-step controls as a noise reference for the fate shares.

**Not run: the two null mutants.** With no secretion the signal is zero, GATA6 production is zero, GATA6 decays and
every cell becomes NANOG-high; with no GATA6 production the same follows directly. Both are forced by the equations
and agree with the embryo. A unit test shows the second on the reaction equations. Running them would cost four
runs and could not fail.

## 3. Runs

| Arm | Change | Histories | Runs |
|---|---|---|---|
| `fgf4_half` | secretion ×0.5 | 1501–1505 | 5 |
| `gata6_half` | GATA6 production ×0.5 | 1501–1505 | 5 |
| control (existing, pinned by hash) | none | 1501, 1502 (`control_fine`), 1503–1505 (`half`) | 0 new |
| noise reference (existing, pinned by hash) | quarter step | 1501, 1502 | 0 new |

Two workers on the GTX 1080 Ti, low priority. Another agent's job (four processes, started 07:56 on 17 December)
shares the card and four of the six cores, so this study uses two workers instead of the usual four. Expected wall
time 4–5 hours per run, about 20–25 hours in all. The runs go in history order, both arms of a history together.

History 1316 is used only for the build check (to t = 10 in both arms and with both doses at 1; plumbing asserted, no
fate or shape reading printed). The check passed before registration. It also showed, at the one-cell stage of that
history, that each halved rate moves its own quantity (signal down with halved secretion, GATA6 down with halved
production).

## 4. Readings

All fate readings are on **ICM-class cells** (the standard reading since 15 December), at the last saved step
(t = 27, 128 cells) unless a stage is named.

- **PrE share**: GATA6-high ICM-class cells divided by ICM-class cells. **EPI share**: the same for NANOG-high.
- **Stage table**: frame means of the NANOG / GATA6 / undecided shares in the bins 32–63, 64–89, 90–119, 120+.
- **Half time**: first time from 32 cells at which a label's share reaches half of its final share. It is read only
  when at least 3 ICM-class cells carry that label at the end.
- **Shape**: cavity volume at the end; inside cells (outside face under 10 µm²), strictly inside cells and the side
  of the inner mass (cosine against the cavity) averaged over the 128-cell steps.
- **Clean run**: the confirmation study's rule (finished at 128 cells, ligand error ≤ 1e-9, water ledger residual
  ≤ 0.01 pL, 96 unequal divisions, geometry saved), the half step actually taken, and the dose record showing the
  registered dose applied at every network step.

## 5. Items, thresholds and forecasts

"Most histories" means at least 4 of the 5. Each heterozygote run is compared with the control of the same history.

| Item | Statement | Embryo basis | Forecast |
|---|---|---|---|
| H1 | All ten runs are clean. | — | 0.80 |
| F1 | Halved signal: PrE share lower than control in most histories, and the five-history mean falls by at least 0.05. | Kang 2013 | 0.93 |
| F2 | Halved signal: PrE kept. In most histories the PrE share is at least a quarter of the control's and at least one GATA6-high cell remains. | Kang 2013 | 0.22 |
| F3 | Halved signal: ratio of mean PrE share to the control's mean lies between 0.25 and 0.85. | Kang 2013 (approximate) | 0.18 |
| F4 | Halved signal: EPI share higher than control in most histories, and the mean rises by at least 0.05. | Kang 2013 | 0.90 |
| F5 | Halved signal: number of ICM-class cells within 4 of the control in every history. | Kang 2013 | 0.60 |
| F6 | Halved signal: at 32–63 cells at least 80% of ICM-class cells are undecided in most histories. | Kang 2013 | 0.12 |
| G1 | Halved GATA6: PrE share lower in most histories, mean falls by at least 0.05. | Schrode 2014 | 0.85 |
| G2 | Halved GATA6: PrE kept (as F2). | Schrode 2014 | 0.45 |
| G3 | Halved GATA6: ratio of mean PrE shares between 0.25 and 0.85. | Schrode 2014 (approximate) | 0.35 |
| G4 | Halved GATA6: EPI share higher in most histories, mean rises by at least 0.05. | Schrode 2014 | 0.80 |
| G5 | Halved GATA6: mean undecided share at 90–119 cells exceeds the control's mean by at least 5 points. | Schrode 2014 | 0.30 |
| G6 | Halved GATA6: PrE half time later than control by at least 0.5 time units (0.8 h) in at least 4 histories. Unscored unless at least 4 histories have a half time in both runs. | Schrode 2014 | 0.50 |
| C1 | Cavity between 335 and 525 pL in all ten runs. | Ryan 2019 | 0.85 |
| C2 | Inside cells at 128 cells between 23 and 46 in all ten runs. | ICM range | 0.70 |
| C3 | Inner mass to one side of the cavity (cosine ≤ −0.9) in all ten runs. | blastocyst axis | 0.80 |
| C4 | Strictly inside cells at 128 cells within 4 of the control in most histories, in both arms. | model-side: does a fate change move the shape? | 0.45 |

An item whose runs are missing or unclean is left unscored. The Brier score is taken over scored items.

**Reading rule for the result.** An arm passes if its direction items (F1 and F4, or G1 and G4) and its kept item
(F2, or G2) are all true. The magnitude band (F3, G3) and the timing items (F6, G5, G6) are reported as further
agreement or disagreement. Failures are reported as failures of the frozen configuration; no setting is changed in
response and no rerun is made.

## 6. Baselines reported beside the result

- **No effect** (heterozygote equals wild type): passes the kept items, fails F1, F4, G1, G4.
- **Full loss** (heterozygote equals null mutant): passes the direction items, fails F2, F3, F6, G2, G3.
- **Shared-pool map**, computed from the reaction equations alone before registration (cells sharing one signal pool,
  no geometry, no clock, no commitment memory): mixed states exist for a NANOG-high fraction of 0.18–0.63 in the wild
  type, 0.40–1.00 with halved secretion and 0.33–0.85 with halved GATA6 production. With halved secretion the only
  uniform state is NANOG-high (NANOG 9.15, above the 80% label threshold of 7.30), so a uniform embryo is expected to
  go entirely NANOG-high, and early. With halved GATA6 the uniform state sits at NANOG 7.31, on the label threshold.
  The coupled model is informative only where it departs from this map.

Each history's margin (heterozygote minus control, with the two noise-reference gaps beside it) is tabulated in the
assessment.

## 7. Study discipline

- Registered before any run of either arm; forecasts and thresholds are fixed in `benchmarks/half_dose.py`.
- The study runs once. Failed or unclean runs are kept and reported; nothing is rescued or rerun.
- The verifier was written before any outcome and is pinned with the runner, this protocol and the tests, together
  with every file the two earlier studies pinned.
- Anything read after the scored items is labelled post hoc.
- The late Saiz litters and the FGF4 addition and release data stay closed.
