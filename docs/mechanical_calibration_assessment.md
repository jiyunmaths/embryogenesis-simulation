# Mechanical calibration: accepted arithmetic, unresolved physical calibration

Reviewed 7 November 2026. All **24 synthetic paths and 12 timestep pairs pass**
the [prospective protocol](mechanical_calibration.md). Production finished at
05:39:39 UTC after 7,251.89 seconds, approximately two hours. A fresh read-only
execution of the registered saved-data audit confirms complete=True,
passed=True, with no errors or missing paths. It verifies all 291 registered
inputs, saved hashes, initial constraints and reconstructed initial/final fields.
The study and active GPU job were not changed during this review.

Data root:
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/mechanical-calibration-20261107`.
These are deterministic calibration preparations, not independent embryo histories.

![Isolated cell phase peaks and supplied doublet contact gaps](figures/mechanical_calibration_20261107.png)

The figure uses the fine timestep. Surface gap is measured between trilinearly
interpolated phase=0.5 crossings; positive values indicate separated crossings.
Grid refinement preserves the physical interface width, epsilon=0.085.
[Plot script and source manifest](../archive/study-reviews/2026-11-07-mechanical-calibration/figure.py)
retain hashes of the observations, protocol, saved audit and exported figures.

## Numerical acceptance

| Check | Largest discrepancy or observed bound | Registered limit |
| --- | ---: | ---: |
| Same-grid effective-field timestep difference | 4.285e-5 | 0.01 |
| Same-grid relative volume difference | 2.003e-7 | 0.005 |
| Same-grid centroid difference / R | 1.868e-5 | 0.01 |
| Volume deviation during a path | 1.9275% | 5% |
| Boundary occupancy | 6.541e-20 | 1e-8 |
| Smallest equivalent radius in voxels | 5.3225 | At least 4 |
| Clipping | Zero | Zero |
| Initial relative volume error | 1.04e-15 | 1e-9 |
| Initial absolute contact-gap error | 3.35e-15 | 1e-9 |

All cores remain singly connected. This pass qualifies the bounded numerical
comparisons; it does not establish an equilibrium or biological compaction.

## Small-cell phase relaxation occurs without neighbours

| Fine-timestep preparation | Initial peak phase | Final peak phase | Final volume deficit |
| --- | ---: | ---: | ---: |
| Isolated R=0.4, grid 120 | 0.99733 | 0.98915 | 0.84% |
| Isolated R=0.2, grid 120 | 0.91711 | 0.75770 | 1.68% |
| Isolated R=0.2, grid 160 | 0.92678 | 0.76116 | 1.68% |

The small-cell endpoints resemble those of the doublets: their final peaks
span approximately 0.758–0.765. Neighbour interactions, chemical feedback,
polarity and division remapping are therefore unnecessary for this low-peak
behavior. Occupancy-volume errors remain small; a low phase peak is not the
same observation as severe volume collapse.

The small-cell ratio epsilon/R=0.425 is twice the large-cell ratio 0.2125.
Increasing grid 120 to 160 changes the isolated small-cell peak by only
0.00347. This establishes weak discretization sensitivity over these two
grids at fixed epsilon; it does not test a thinner interface or establish a
spatial convergence order. A prospective interface-thickness calibration is
needed before deciding how much of the interior deficit is acceptable.

## Supplied contact patches open during the observation window

The overlap preparations genuinely start with resolved intersection rims,
unlike the earlier nominally touching preparations. Their fine-clock results
are:

| Doublet | Initial gap | Final gap | First sampled positive gap | Centre-separation increase |
| --- | ---: | ---: | ---: | ---: |
| R=0.4, grid 120 | -0.10000 | +0.04552 | 0.450 | 5.58% |
| R=0.2, grid 120 | -0.05000 | +0.07024 | 0.225 | 15.42% |
| R=0.2, grid 160 | -0.05000 | +0.06924 | 0.225 | 15.15% |

Signed gaps cross zero within (0.375,0.450] for the large doublet and
(0.150,0.225] for both small grids. These brackets reflect the 0.075 sampling
interval, not precisely located physical event times. The two-voxel rim
measurement becomes unresolved earlier; voxel overlap, resolved rim and signed
axial gap are distinct observables and should not share one contact-loss time.

Tangent preparations also open: final gaps are 0.06698, 0.08585 and 0.08500
for large/grid120, small/grid120 and small/grid160, respectively. No doublet
ends with a resolved shared phase=0.5 surface. The old separated initialization
alone cannot explain this outcome.

This is evidence of relaxation away from the supplied overlapping preparation
over the tested window. It is **not** proof that adhesion is absent or that an
eventual bound state is impossible. Diffuse interfaces can continue interacting
without intersecting at phase=0.5; the chosen surface proxy itself needs physical
calibration before comparison with an embryo's cell cortex.

## None of the paths establishes equilibrium

Only eight of 24 paths pass the late-observable drift screen. None passes
the combined candidate-equilibrium screen. Final independent effective-field
force maxima span **0.00288–0.04890**, versus the declared 1e-4 threshold.
The smaller isolated cells still change their peak by approximately 1.4%
over the final 0.3 units. Apparent stability of the larger cells' observables
does not substitute for force balance.

No endpoint contact angle, equilibrium adhesion strength, sorting mechanism
or tissue-axis conclusion follows. No path was extended to obtain a desired
outcome, and no material coefficient was fitted.

## Next calibration decision

First vary **epsilon/R in isolated cells**, keeping the interface adequately
resolved and explicitly fixing the intended material and time-scale convention.
For this baseline energy, planar interface cost scales with gamma*epsilon;
changing epsilon at fixed gamma changes that cost, rather than being a purely
numerical refinement. Then calibrate repulsion/adhesion and contact geometry
with supplied doublets. Avoid fitting adhesion to compensate for an intrinsic
single-cell representation effect.

Keep full ligand dynamics and inherited ligand stock in scientific chemical
assays. These calibration results motivate narrower shape claims while the
mechanical representation is assessed; they do not retroactively change any
previous numerical acceptance flag.

## Separate GPU cue-study snapshot: still provisional

At approximately 12:45 UTC (07:45 Eastern), the moving/dividing study
`moving-identity-cue-h1203` had **7/8 completed GPU paths and 28/32 completed
independent references**, all passing their worker-level checks. The last
refined high-cue division path was at t=27.668 of 30, with 57 cells,
25/32 completed divisions and seven active furrows. No failure files were
present. Approximately 80–105 minutes of simulation, checkpoint validation
and reference work remained; final acceptance remained pending.

The completed no-division comparisons show 16/16 entry N-high targets adopting
G-high profiles at cue withdrawal, at both clocks and under verified delivery.
During the final recovery window, the targets remain mixed/intermediate
courses and continue changing. At the final instant all 16 recover the
primary N-high label, but only 12 satisfy the strict threshold. Label recovery
is not settled concentration recovery or autonomous identity.

Aggregate no-division timestep checks pass. One high-cue categorical mismatch
at t=24.525 prevents the registered individual-cell qualification, even though
its homologous continuous error remains below the limit. The fine dividing
high-cue path also switches its target descendants and remains unsettled;
its refined counterpart and paired audit are not complete. This is one reused
history, with families and daughters as nested readouts.

A separate operational issue was reproduced: the pinned final-review writer
can receive NumPy booleans from clock checks, which ordinary JSON serialization
rejects. This does not affect the running simulation. A
[report-only adapter](../archive/study-reviews/2026-11-07-moving-identity-cue/review_adapter.py)
is prepared, with 24 focused tests passing. It converts NumPy representations
only after all 8 GPU paths and 32 reference results are complete and the original
coordinator has released its lock. It preserves every scientific gate, verifies
the pinned code and records a provenance sidecar. It has **not** been executed
against the live study, and cannot turn a failed scientific check into a pass.
