# Is the confirmed coupled configuration converged in the time step? (coupled-lead-step-convergence-v1)

Drafted on 16 December 2026, after `coupled-lead-confirmation-v1` finished and the user's go-ahead ("Yes, run it").
It was registered before any of its runs started, and the registration time is in `registration.json`.

- Runner: `benchmarks/coupled_lead_step_convergence.py`.
- Tests: `tests/test_coupled_lead_step_convergence_study.py`.
- Verifier: `reviews/2026-12-16-claude-coupled-lead-step-convergence-verify.py`.

## Question

The confirmation study ran the coupled configuration on five new histories at the working time step, 0.125 units
(12 minutes). Two of those histories were also run at half the step. Fates barely moved, but the inner mass did: the
count of strictly inside cells at 128 cells rose by 9.8 and 7.9, more than the registered limit of 8 in one history
(item K24, false). So the shape readings of that study are readings at one time step, not yet model results.

This study asks three things.

1. Is the half step enough? If the quarter step agrees with the half step, the half-step numbers can be used as the
   model's shape readings.
2. Does the half step change the other three new histories the way it changed the first two?
3. Which confirmation results survive at the half step: the inner mass size, the layering, the fate timing?

## What was known before drafting

Everything below is from `coupled-lead-confirmation-v1` (assessment:
`docs/coupled_lead_confirmation_assessment.md`). All of it had been read before this study was drafted, so no forecast
here is blind to it.

Control runs, t = 27, 128 cells. "Strict" is the model's own inside flag, "inside" is an outside face under
10 µm², both as means over the saved steps at 128 cells. "Deep" cells are inside cells with no cavity face.

| history | step | strict at 128 | inside at 128 | strict at 64 | cavity (pL) | deep cells | 64–89 cells N / G / undecided % |
|---|---|---|---|---|---|---|---|
| 1501 | 0.125 | 18.1 | 24.7 | 16.0 | 486 | 2 | 36 / 33 / 31 |
| 1501 | 0.125 repeat | 15.6 | 21.4 | 13.5 | 486 | 2 | 36 / 33 / 31 |
| 1501 | 0.0625 | 27.9 | 38.5 | 16.4 | 465 | 18 | 37 / 37 / 26 |
| 1502 | 0.125 | 19.7 | 29.9 | 17.0 | 486 | 8 | 25 / 28 / 47 |
| 1502 | 0.125 repeat | 21.6 | 32.5 | 18.2 | 486 | 9 | 24 / 29 / 47 |
| 1502 | 0.0625 | 27.6 | 37.9 | 16.8 | 470 | 21 | 34 / 38 / 28 |
| 1503 | 0.125 | 26.3 | 39.8 | 13.8 | 475 | 15 | 15 / 36 / 48 |
| 1504 | 0.125 | 21.6 | 30.6 | 13.5 | 484 | 5 | 23 / 27 / 50 |
| 1505 | 0.125 | 26.3 | 37.2 | 17.5 | 477 | 19 | 14 / 26 / 60 |

- The two half-step runs agree with each other closely (27.9 and 27.6 strict; 38.5 and 37.9 inside), and two of the
  three coarse runs not yet refined (1503, 1505) already sit near those values. The ICM class holds 40 cells in
  every run (38 in 1505), so "inside" near 38 means nearly the whole ICM class is inside.
- Repeating a coarse run moves strict by 2.5 and 1.9 cells and inside by 3.4 and 2.6. The model is not bit-for-bit
  repeatable on the graphics card, and trajectories diverge.
- The NANOG-high share of all cells moved by 0 and 0.016 under the half step. The ICM-class split of 1501 went from
  22 : 18 to 18 : 22.
- The half step moved the 64–89 cell fate table of 1502 by up to 19 points (fewer undecided cells), and of 1501 by 5.
  The five-history coarse mean, 23 / 30 / 47, matched the embryo's 17 / 35 / 48 (item K3, true against a forecast of
  0.15).
- Descent steps: the shape relaxation takes four guarded descent steps of size 0.1 × the time step per time step,
  so the total descent per unit time does not depend on the step. Halving the step is a refinement of one scheme,
  not a change in how much the cells relax. No descent step was rejected in any run (564 of 564 accepted at 0.125,
  1,124 of 1,124 at 0.0625).

## Design

The configuration, the run path (`explore_retention.run_one`, class `ExploreCavity`) and every reading are the
confirmation study's, imported unchanged. The runner refuses to register or run if any file pinned by the
confirmation study has changed. Only the time step differs.

| arm | step | histories | status |
|---|---|---|---|
| control | 0.125 | 1501–1505 | reference: the confirmation study's files |
| control_repeat | 0.125 | 1501, 1502 | reference (run-to-run noise) |
| control_fine | 0.0625 | 1501, 1502 | reference |
| half | 0.0625 | 1503, 1504, 1505 | new |
| quarter | 0.03125 | 1501, 1502 | new |

Five new runs, all the control arm (no signal block), to t = 27. The nine reference files are read, never rerun, and
their sha256 hashes are in the registration. After this study each of the five histories has a coarse and a
half-step run, and two have a quarter-step run.

The time unit is 1.6 h, so the three steps are 12, 6 and 3 minutes. Division times are multiples of 0.125 and do not
move with the step; a division is first seen in the saved step after it, so one step later.

Not tested here: the signal-block arms at a finer step; any step below 0.03125; any other configuration (the
position-gate variants of the exploratory search are not part of this study).

## Readings

All from the confirmation runner's `readings` (same definitions, same code):

- strict and inside counts and the inner mass's side (cosine against the cavity direction), as means over the saved
  steps at 128 cells, and the strict count at 64 cells;
- at the end: cavity volume, the deep and lining inside cells with their labels, the NANOG-high share of all cells,
  the ICM-class NANOG share;
- the ICM-class fate table by stage (frame means), at 64–89 and 90–119 cells.

A gap between two steps is the absolute difference of a reading between the two runs of one history.

## Items and forecasts

Limits are the confirmation study's where one existed (8 cells for strict, 0.05 for the NANOG share, 10 points for a
stage table, 20 strict cells, 23–46 inside cells, cosine −0.9, 335–525 pL, the layering rules of K18 and K19).

| item | statement | forecast |
|---|---|---|
| S1 | All five new runs finish clean (same rule as the confirmation study). | 0.70 |
| S2 | Quarter against half, 1501 and 1502: strict gap at 128 cells ≤ 8 in both. | 0.72 |
| S3 | The same gap ≤ 4 in both (about twice the repeat noise). | 0.45 |
| S4 | Quarter against half: inside gap at 128 cells ≤ 8 in both. | 0.72 |
| S5 | Quarter against half: NANOG-share gap ≤ 0.05 in both. | 0.85 |
| S6 | Half against coarse, 1503–1505: strict gap at 128 cells ≤ 8 in all three. | 0.55 |
| S7 | Half step, 1503–1505: strict at 128 cells ≥ 20 in all three. | 0.85 |
| S8 | Half step, 1503–1505: inside at 128 cells within 23–46 in all three. | 0.88 |
| S9 | Half against coarse, 1503–1505: NANOG-share gap ≤ 0.05 in all three. | 0.85 |
| S10 | Half against coarse, 1503–1505: strict gap at 64 cells ≤ 3 in all three. | 0.60 |
| S11 | Half step, mean of all five histories: 64–89 cell table within 10 points of the embryo's 17 / 35 / 48. | 0.40 |
| S12 | Half step, mean of all five histories: 90–119 cell table within 10 points of the embryo's 38 / 50 / 12. | 0.75 |
| S13 | Half step, 1503–1505: at least 4 deep cells, at least 80% of the decided ones NANOG-high, and at least 70% of the decided lining cells GATA6-high, in all three. | 0.85 |
| S14 | Cavity volume within 335–525 pL in all five new runs. | 0.93 |
| S15 | Inner mass opposite the cavity (cosine ≤ −0.9 at 128 cells) in all five new runs. | 0.92 |
| S16 | ICM-class NANOG share within 0.35–0.65 in all five new runs. | 0.82 |
| S17 | Quarter against half, 1501 and 1502: no entry of the 64–89 or 90–119 cell table moves by more than 10 points. | 0.60 |

Reasons for the forecasts.

- S1: the quarter step has never been run. The water ledger's residual was 0.0033 pL at the half step against a
  limit of 0.01, and it may grow with the number of steps.
- S2–S4: the two half-step runs and two unrefined coarse runs sit near 27 strict and 38 inside, and 38–40 is the
  whole ICM class. That looks like a ceiling the fine step reaches, not a trend that continues. Against that: only
  two half-step runs exist, and repeat noise alone is 2–3 cells.
- S6: 1503 and 1505 are already near the half-step values; 1504 (21.6) would need to rise by about 6, close to the
  limit.
- S10: the 64-cell count did not move with the step in 1501 and 1502, but repeat noise there is 1.3–2.5.
- S11: if the half step shifts 1503–1505 as it shifted 1502, the five-history mean has about 28% NANOG-high against
  the embryo's 17%, outside the limit; with no shift it stays inside. The confirmation's timing match (K3) may be a
  coarse-step result.
- S17: the coarse-to-half move was 19 points in one history and 5 in the other.

## How the outcome will be read

- **Shape converged at the half step:** S2 and S4 both true. Then 0.0625 becomes the working step for shape claims,
  and the confirmation study's shape items (K13–K21) should be restated from half-step runs before they are cited.
- **Shape not converged:** S2 or S4 false. Then no shape number of the configuration is a model result yet, at any
  step run so far, and the next step is a further halving or a different relaxation scheme, not more biology.
- **Fate timing converged at the half step:** S17 true. S11 then says whether the timing match survives.
- S6, S7 and S10 say whether the confirmation's two false inner-mass items (K13 at 64 cells, K15 at 128 cells) were
  step effects: S7 true with S10 true would mean the 128-cell shortfall was a step effect and the 64-cell shortfall
  was not.
- If a run is not clean, the items that need it are left unscored and the run is kept. Nothing is rerun.

Two histories carry the convergence items, and repeat noise is 2–3 cells, so a true S2 with gaps near the limit is
weak support. The gaps themselves will be reported next to the repeat noise.

## Cleanliness and numerics

A run is clean under the confirmation study's rule: no error, reached t = 27 with 128 cells, ligand conservation
error ≤ 1e-9, water-ledger residual ≤ 0.01 pL, all 96 unequal-inheritance divisions made, geometry saved at the last
step. The verifier also checks that each run took its arm's time step and carried the registered options.

The graphics card computes the energy gradient (declared; agreement with the processor 1e-8). Runs are not
bit-for-bit repeatable.

## Runs and cost

Five runs on four workers, the two quarter-step runs first. A half-step run took about 4.7 hours in the
confirmation study with other work on the machine; a quarter-step run should take about twice that. Expected finish
about 10 hours after the start. No wall-clock cap.

Build check before registration (`check`): history 1316 to t = 10 at both new steps through the study's own run
path, asserting the options, the step, the division clock and the conservation check, with no outcome printed; and
the nine reference files load, are clean, carry the registered options and can be read.

## Standing limits

- One configuration, the control arm only. A converged shape here says nothing about the block arms.
- The unequal-inheritance draw (5% from 32 cells) is a per-cell random draw and remains in tension with the
  equation-driven identity strategy; whether it stays is the user's decision.
- Every setting of the configuration was chosen on histories 1313 and 1314 after looking at results.
