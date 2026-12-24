# Random heterogeneity produces amplitude- and transport-dependent formation

11 November 2026. Protocol: `random-heterogeneity-formation-v1`.

**All 292 trajectories complete. Persistent opposing profiles arise without an
assigned alternating pattern, and shared transport is more permissive than the
local ring under this protocol.** Both numerical methods agree on every
formation classification and descriptive profile count. One whole-trajectory
path check fails, so the original complete matrix remains **numerically
unqualified**; its outcome-level observations are provisional and the failure
is preserved. No correction run or further scientific experiment is launched
as part of this review.

## Completion and fixed preparation

The registered matrix uses 16 initially identical cells, fixed published
G/N/R/E kinetics, twelve prospective PCG64 draws (11001–11012), six reception-
heterogeneity amplitudes and paired local/shared transport. The same centered
random vector is used across amplitudes, transports and methods. The input cue
acts only over time 0–10; subsequent reception is equal while full ligand
production, loss and conservative exchange continue. Assessment is 80–100.
Four distinct zero controls avoid redundant seed repeats.

BDF and Radau cover every condition: 292 trajectories, 584 exact segments,
completed in 1,201.8 seconds (20.0 minutes) with two single-thread CPU workers.
All 88 focused tests pass on review. Automatic independent saved-array auditing,
figures and CSV verification completed; source and case hashes remain exact.
The exports contain 292 per-draw rows and 4,672 per-cell rows, including both
methods and zero controls. Reserved experimental outcomes remain closed.

[Method](random_formation.md), [fixed protocol](random_formation_protocol.json).

## Formation frequencies

A formed population has both invariant-bound-normalized G/N ranges above 0.001
and negative centered covariance at every observation in 80–100. This is
sustained opposing contrast, not an assumption of two categorical lineages.
The independent replication units are random draws, not cells, methods or
independent developmental histories. Every entry below is out of twelve paired
draws; both methods give the same entries.

| Nominal Gaussian amplitude | Local ring formed | Shared pool formed | Shared only | Local only |
|---|---:|---:|---:|---:|
| 1% | 0/12 | 1/12 | 1 | 0 |
| 2% | 0/12 | 10/12 | 10 | 0 |
| 2.5% | 1/12 | 12/12 | 11 | 0 |
| 3% | 2/12 | 12/12 | 10 | 0 |
| 5% | 10/12 | 12/12 | 2 | 0 |
| 10% | 12/12 | 12/12 | 0 | 0 |

All four zero controls remain uniform and fail the formation criterion. There
is no single universal amplitude threshold across random draws. At 3%, shared
12/12 has Wilson 95% interval 75.8–100%; local 2/12 has interval 4.7–44.8%.
Twelve successes do not imply a guaranteed outcome in every possible draw.
All intervals and paired both/neither counts are retained in the raw report.

The matched design supports a transport-dependent difference for the tested
cue and window: no draw forms only in the local context. It does not separate
transport effects during cue establishment from effects after withdrawal.
Gaussian sigma is a scale, not a maximum perturbation: at nominal 3%, realized
gain SD ranges from 2.25% to 3.38% across these saved draws.

![Formation frequencies and activity-region composition](images/formation-summary.png)

## Which profiles appear

The descriptive bands were fixed before outcomes: N-dominant means normalized
N>=0.8 and G<=0.1; G-dominant is the reciprocal; coactive means both activities
>=0.25. Other profiles would remain unassigned. These regions do not determine
formation or represent measured embryo fates.

Mean endpoint fractions across twelve draws:

| Amplitude | Local N-dominant | Local coactive | Shared N-dominant | Shared G-dominant | Shared coactive |
|---|---:|---:|---:|---:|---:|
| 1% | 0% | 100% | 0.52% | 0% | 99.48% |
| 2% | 0% | 100% | 8.85% | 0% | 91.15% |
| 2.5% | 0.52% | 99.48% | 15.63% | 0% | 84.38% |
| 3% | 1.04% | 98.96% | 18.75% | 0% | 81.25% |
| 5% | 10.94% | 89.06% | 26.04% | 0% | 73.96% |
| 10% | 26.04% | 73.96% | 33.85% | 5.73% | 60.42% |

Local G-dominant and other fractions are zero throughout; shared other fractions
are also zero. At 3% shared transport produces 2–5 N-dominant cells per draw,
with the remainder coactive. Raw mean G/N among the N-dominant cells is about
0.00332/1.84407; among coactive cells it is 1.11210/1.39098 (arbitrary model units).
Thus the typical result differs from the earlier alternating-cue split into
equal groups of strongly opposing profiles.

G-dominant cells appear only at the largest tested shared-pool amplitude and
in five of twelve draws. One such draw has nine N-dominant and seven G-dominant
cells with no coactive cells; the pooled mean must not obscure this variability.
The N-dominant fraction changes markedly with amplitude, so the roughly 18%
minority at 3% is not a demonstrated regulated set point. Size independence and
recovery after changing population composition were not tested.

![All per-cell G/N endpoints](images/full-GN-distributions.png)

## Numerical failure: transient path accuracy, not an outcome disagreement

Of **4,388 registered numerical checks, 4,387 pass**. The independent reader
reconstructs all values and observations in **22,034 checks**, with the same
single failed gate and no reconstruction disagreement. All 146 method pairs
agree on formation and final/late descriptive-band readouts. All physical-box,
ligand-budget, exact fork, saved cue and zero-control checks pass.

The failed comparison is shared pool, sigma=2.5%, seed 11005. The name contains
`Radau` because Radau is compared against primary BDF; this does **not** identify
which method is closer to the exact trajectory.

- Maximum invariant-bound-normalized path difference: **7.65923e-7**, versus
  the fixed limit **1e-7**.
- Peak: time **39.25**, cell 5, G; Radau 0.3271341134 versus BDF 0.3271324268.
- Difference at cue withdrawal: 9.03e-11; maximum over the late window:
  **7.01e-10**; final maximum: **1.03e-10**.
- Both methods classify this draw as formed, with two N-dominant and fourteen
  coactive cells. Their late minimum G/N ranges are approximately 0.47743/0.21979.

The discrepancy is concentrated in a transition and is much smaller during the
outcome window. This supports the observed classification agreement, but does
not waive the predeclared whole-path gate or establish accurate transition
trajectories. No tolerance, threshold, amplitude or horizon was changed after
inspection. A focused independent refinement of this one condition remains the
numerical follow-up; the rest of the matrix should not be rerun by default.

Across the full matrix, maximum eligible positive-log difference is 7.79e-6
(limit 1e-5), internal budget residual 7.75e-15, zero-control nonuniformity
5.55e-16 and local/shared uniform-reference difference 9.85e-12. The failed gate
is retained in result, audit, plots and final verification.

## Scientific assessment and next decision

This directly addresses a gap left by the imposed-split maintenance chain:
finite random reception heterogeneity can trigger sustained regulatory
organization without prescribing alternating groups or their proportions.
It does not overturn the negative result for microscopic initial receptor
seeds; those are a different perturbation channel and magnitude. Nor does it
establish a linear Turing instability or a stochastic biological noise model.

The typical endpoint is an N-dominant minority plus a coactive majority, not
a clean two-lineage separation. Experimental double-positive fluorescence
fractions cannot yet be compared directly to these model-activity bands because
the observation map is unresolved. This is an informative model behavior and
potential biological gap, not an accepted experimental contradiction.

Close the single-condition numerical qualification separately. The next
scientific question should concern formation/state selection (for example,
whether this composition persists across cell numbers), rather than another
exchange or maintenance extension of an imposed split. A ligand-feedback
mechanism test would require a new bounded intervention and must not become
retuning to force a desired fate proportion. No new study is started here.

Artifacts: `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/random-heterogeneity-formation-v1/`.
