# Coupled model against the Saiz 2016 calibration litters: protocol

Study `saiz-coupled-calibration-v1`. Written 7 December 2026, before any run.
Runner: [saiz_coupled_calibration.py](../benchmarks/saiz_coupled_calibration.py).
Benchmark definition (not mine, not edited): [stage_response/README.md](../benchmarks/stage_response/README.md).

## Question

Today's fate-response study found that settled fates in the coupled model respond fully to a blocked signal at
every stage and never commit. The stage-response benchmark holds embryo measurements of exactly that
intervention: the fraction of inner-cell-mass cells classed as epiblast after culture in 1 µM PD0325901, by
the stage at which treatment began. How far is the coupled model from those measurements, and does it do better
than the benchmark's simple baselines?

## What is and is not opened

Only the four **calibration** litters are read: two with treatment begun at 32–64 cells (benchmark stage R5)
and two at 64–90 cells (R3). The benchmark's rule is that the later litters (90–120 and >120 cells) stay
closed until a model passes calibration. This study obeys that rule: the runner and the verifier read the
prepared calibration files only, and whatever the outcome here, no later outcome is opened by this study.

The calibration outcomes are already known to me (they are printed in the benchmark's earlier result files, and
I tabulated them while designing this study). The forecasts below are therefore **retrospective**: they test
whether I can predict what the model does, not whether the model predicts unseen embryos. Several are close to
forced by the fate-response results and are marked so.

## Model

Live model in lens mode, moving and dividing cells, pocket bodies, shell envelope law, wall tension 0.34 mN/m,
50 nm gap, 3% seed spread, cavity ligand compartment without decay, zygote start, step 0.125, histories
1311–1315. Shape feedback is on in every arm, following the standing instruction of 7 December. No parameter is
fitted to the calibration litters.

## Fixed before the run

**Stage map.** A litter's treatment starts when the model holds as many cells as that litter's untreated
starting littermates hold on average (37.5, 46, 82.5 and 77.3 cells). The model count is interpolated between
its divisions (32 cells at t = 9.125, then four more per time unit up to 64 at t = 16.625). The model stops
dividing at 64 cells, so later stages are placed by extending the last doubling time of 7.5 units. Starts,
rounded to the step: t = 10.0, 12.125, 19.375 and 18.625.

**Time map.** One model time unit is 1.6 hours: the model's 32-to-64 doubling (7.5 units) is taken as 12 hours.
The 12-hour figure is from my memory of mouse cleavage timing and is unverified. Exposures of 29, 24, 20 and
24 hours become 18.125, 15, 12.5 and 15 units, so the litters end at t = 28.125, 27.125, 31.875 and 33.625.
This map conflicts with the hydraulic time unit (400 s) used for the cavity; the model has no single physical
clock, and that is reported as a limit, not resolved here.

**Inhibitor.** A factor on the ligand level the genes read, from the start time to the end.

| Arm | Reading factor | Gene time constant | Control it is compared with |
|---|---|---|---|
| `block` (primary) | 0 | as built | `control` |
| `half` | 0.5 | as built | `control` |
| `block_slow` | 0 | ×10 | `control_slow` |

Complete block is the declared primary prediction. The other two arms bracket two unknowns (how complete the
drug is, and how fast the genes are). Choosing the best of the three after seeing the errors would be a fit, not
a prediction, and will be labelled so if discussed.

**Reading the model as the embryo was read.** A cell labelled NANOG-high counts as epiblast, GATA6-high as
primitive endoderm, undecided as unassigned (the data's double-positive and double-negative classes). The
predicted epiblast fraction is NANOG-high cells over all cells, averaged over the five histories. The
denominator is **all 64 cells**: the model has no trophectoderm fate and every cell runs the same network.
Inner cells only (10–14 per history, a status known not to be converged at this step) are reported as a
secondary reading and are not scored.

**Scores**, following the benchmark: per litter, the errors in the control fraction, the treated fraction and the
effect (treated minus control); the mean absolute effect error over the four litters; and the same error for
three baselines made without the litter being predicted (no effect; the mean effect of the other litters; a
straight line in exposure hours fitted to the other litters). The benchmark's limit is 0.10 on every arm and
effect error. The baseline errors recomputed here must equal the benchmark's published 36.90, 23.09 and 13.78
points (checked before registration; these are data, not model outcomes).

Also compared, without a pass rule: the unassigned fraction of the starting littermates against the model's
undecided fraction at the start time.

70 runs: 10 controls and 60 treated.

## Forecasts

| | Statement | Probability |
|---|---|---|
| S1 | All 70 runs complete: planned end reached, clean solver, closed water ledger, consistent envelope | 0.85 |
| S2 | `block`: predicted treated fraction ≥ 0.95 in all four litters (near-forced by the fate-response study) | 0.90 |
| S3 | `block`: mean absolute effect error ≤ 0.10 | 0.03 |
| S4 | `block`: effect error below the mean-of-other-litters baseline (0.2309) | 0.45 |
| S5 | `block`: effect error below the no-effect baseline (0.3690) | 0.93 |
| S6 | `block`: effect error below the exposure-hours baseline (0.1378) | 0.04 |
| S7 | `block`: control-fraction error ≤ 0.10 in all four litters | 0.05 |
| S8 | `block`: mean absolute control-fraction error ≤ 0.10 | 0.60 |
| S9 | `block`: mean predicted effect differs by ≤ 0.05 between the two stages (no stage dependence) | 0.85 |
| S10 | `half`: mean predicted effect over the four litters ≤ 0.10 | 0.50 |
| S11 | `block_slow`: predicted treated fraction < 0.95 in at least one litter | 0.50 |
| S12 | `block_slow`: effect error below that of `block` | 0.40 |
| S13 | Model undecided fraction at the start ≥ 0.5 in both early (R5) litters | 0.60 |
| S14 | Model undecided fraction at the start ≤ 0.10 in both later (R3) litters | 0.85 |
| S15 | Any arm meets the benchmark limit on every arm and effect error | 0.03 |

My working picture: complete block turns every cell NANOG-high whenever it starts, so the predicted treated
fraction is 1 and the predicted effect about 0.5 in every litter. The embryos show effects of 0.69 and 0.40
(early) and 0.16 and 0.23 (later), so the model should miss the later litters by 0.25–0.35 for want of any
commitment, and land near the mean-of-other-litters baseline (my arithmetic gives 0.225–0.24, hence S4 near
even).

## Qualification

S1 is the gate. Statements that need an incomplete run are left unscored. The study runs once; a fix needs a new
version. Failures are kept and reported. The independent verifier
`reviews/2026-12-07-claude-saiz-coupled-verify.py` was written before any outcome and rebuilds the observed
fractions from the cell table rather than the embryo summary.

## Limits known in advance

- Four litters; the two within each stage differ by 0.07 and 0.29 in observed effect, so the data themselves
  limit what any score can show.
- The benchmark confounds stage with exposure length.
- The model's 64 cells are a whole embryo with no trophectoderm; embryo fractions are of the inner cell mass
  of an embryo of about 90–145 cells at the end.
- The embryo classes come from marker clustering; the model labels come from its own thresholds. No
  measurement model links them.
- Model time has no single calibration (see the time map).
- The benchmark's first intent was an inner-cell-mass-only model without mechanics; this study instead scores the
  coupled model as built, as a diagnostic. It does not replace or reopen the benchmark's closed calibration
  attempts.
