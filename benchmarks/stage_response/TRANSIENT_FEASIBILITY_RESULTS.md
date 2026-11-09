# Existing-parameter transient feasibility: completed, criteria not met

The reduced shared-ligand model cannot jointly reproduce the early experimental
EPI fractions and within-embryo NANOG–GATA6 rank correlations at any sampled
candidate. Earlier transients improve some predictions, so the earlier finding
of perfect inverse ordering is not a universal statement about this model.
However, changing the clock and drug reception alone does not clear the
registered acceptance criteria. **Late-stage outcomes remain unopened.**

This is an exploratory calibration test on four early experimental litters,
using nine starting embryos and 26 endpoint embryos. These are experimental
litters, not independent simulated developmental histories. The rank observable,
previously an unfitted check, is now used for fitting. See the
[pinned protocol](TRANSIENT_FEASIBILITY.md).

## What was tested

The equations, fixed cell numbers, hard EPI classifier, nine bounded fluorescence
mapping alternatives and full ligand dynamics were unchanged. The search used
98 clocks from 0.0002 to 1, including earlier transients below the old minimum
0.02, and 135 remaining-reception values from 0.0001 to 1. Each of five fits
(all litters and four omitted-litter fits) examined nine mappings: 45 saved grids,
119,070 candidates per fit, or 595,350 candidate evaluations in total. These
candidates are parameter combinations, not biological replicates.

Every relevant training embryo had to pass the existing rank qualification.
The fitting score was the largest of the initial/arm/effect fraction errors
scaled by 0.10 and the correlation errors scaled by 0.20. Acceptance requires
score at most 1. Held-litter labels and endpoints did not select its fit;
held-litter starting fluorescence supplied conditional initial states.

## Scientific result

For the all-litter fit, **zero candidates satisfy all fraction constraints,
zero rank-qualified candidates satisfy all correlation constraints, and zero
satisfy their intersection**. Of 119,070 candidates, 85,165 are rank eligible.
The best joint score is 1.78446, with clock 0.00865752, reception 0.273842 and
N/G mapping widths 1/1. This clock/reception pair is interior to the grid;
the widths are the largest registered alternatives. At this fit:

- All eight arm-fraction errors are below 10 percentage points, but the
  treated-minus-control effect errors are 11.93–13.54 points.
- The largest correlation error is 0.35689, exceeding the 0.20 limit.
- All selected profiles qualify numerically; the mismatch is evaluable.

All five selected fits use earlier clocks below 0.02. None passes its training
criteria, and none of the four omitted-litter predictions passes joint criteria.

| Omitted litter | Training score | Omitted score | Absolute omitted effect error, percentage points |
| --- | ---: | ---: | ---: |
| 032514_R4 | 2.176 | 1.763 | 12.38 |
| 041114_R5 | 1.712 | 1.835 | 16.93 |
| 051514_R3 | 1.628 | 2.133 | 16.57 |
| 072814_R3P | 1.693 | 1.701 | 0.62 |

These identifiers retain historical source suffixes; experimental stage is
assigned from the corrected source Regime field, not the suffix.

The omitted-litter effect MAE is **11.62 percentage points**, compared with
13.78 for the duration-only baseline, 23.09 for the training-mean baseline and
36.90 for zero effect. This is an exploratory average improvement over four
litters, not a statistically established advantage or a pass of the individual
error gates. The previous bounded fit had effect MAE 26.31 points; the search
and fitting objective have both changed, so the improvement cannot be attributed
only to finer resolution.

Omitted-litter correlation MAE is 0.12881 in controls and 0.24585 under treatment.
All four litter predictions qualify in each arm. Their corresponding fixed -1
baselines are 0.35112 and 0.43736; zero baselines are 0.64888 and 0.56264. Better
average correlations still do not satisfy the per-litter joint constraints.

One training fold (omitting 041114_R5) has 101 fraction-feasible candidates and
2,498 rank-feasible candidates, but no intersection. Omitting 032514_R4 gives
2,607 rank-feasible candidates but no fraction-feasible candidate. The other
folds have neither. Thus the constraints can conflict even when each is
individually attainable in a training subset. Removing the known duplicate
measurement and rescoring without refitting changes no acceptance decision.

## Numerical verification and operational recovery

The final combined suite passed 59 tests. Preflight had passed 55; four
additional serialization tests were added after the
run exposed a reporting defect: saving the first assessment rejected a NumPy
boolean. All 45 grids had already finished. The original sources, registration,
grids, partial reference arrays and failure record were preserved unchanged.
A [separate completion wrapper](complete_transient_feasibility.py) converts only
NumPy scalar JSON values to native scalars and still rejects nonfinite JSON
values. It reused the saved grids and reran selected references using the
unchanged scientific functions. The first full-fit reference arrays reproduced
the originals exactly. No candidate was reselected after reference checking.

All five selected fits reproduce the grid readouts. LSODA, Radau and BDF agree
on the hard fractions and pass the state and rank gates for all 90 selected
embryo/arm paths (270 solver trajectories). Maximum sampled state discrepancy
scaled by alpha is 3.03e-10, against a 1e-7 limit. The saved-data reviewer
independently reconstructed all 45 grids and 270 reference trajectories and
verified 114 pinned source/input/recovery files. Original failed-run time was
180.84 seconds; separate completion took 20.05 seconds, excluding review and
plotting. These are separate executions, not an uninterrupted runtime.

## Decision and limits

Close this registered clock/reception search. It excludes the sampled choices
under the declared observation assumptions, not every point in a continuous
parameter space or every possible concentration mapping. Absolute concentration
cuts and measurement noise remain uncalibrated. The result concerns the reduced
shared-ligand assay, not the entire spatial developmental model.

The next decision-relevant test should diagnose the mismatch before adding
parameters: quantify, from the saved trajectories, how rapidly G approaches
its instantaneous relation G=rF/(1+N²), and whether loss of rank diversity
precedes or accompanies the required fraction response. Separate common-clock
limitations from within-litter fraction/rank conflicts. This can distinguish
whether relaxing the imposed fast-G response is a justified model hypothesis;
it cannot identify a biological mechanism or a noise model on its own. Register
any subsequent kinetic alternative and independent constraints before fitting
it. Do not launch another broad clock grid, add arbitrary noise, or open the
late evaluation set to select a remedy.

## Artifacts

Under `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/saiz2016-stage-response/`:

- `transient-feasibility-v1/`: immutable original search, registration and failure.
- `transient-feasibility-v1-completion/`: recovery registration, copied grids,
  five reference archives and assessments, final `result.json`, `review.json`,
  and `constraint_tradeoff.png` / `.svg`.

Final result SHA256:
`b5f9b46c7c714f793cf49051e19d3c7ff2f976f80601c429b481ffbbd5a3af0a`.
Reconstruction: `python benchmarks/stage_response/review_transient_feasibility.py`
(the existing review is deliberately protected against overwrite).
