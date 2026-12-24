# Independent tensions produce controlled compaction in the mechanical prototype

The [registered axisymmetric screen](surface_contact_tension.md) is complete.
All **24 numerical paths, 12 timestep pairs and six mesh comparisons pass**
after recovery of a report-only JSON serialization failure. Raising free-surface
tension while holding cell-contact tension fixed produces substantially more
compact doublets with distinct cell interiors. This is a result for a **new
three-phase mechanical prototype**, not for the current developmental GPU model.

![Computed doublet sections and independently measured cap-angle trajectories](figures/surface_contact_tension_20261108.png)

The upper panels show the two cells' phase fractions and 0.5 contours in a
meridional section, using the finer grid and clock with the tangent preparation.
Colors identify cells, not differentiated identities. The lower panels compare
the two initial preparations. Dotted lines are sharp-interface predictions;
the curves are independently fitted geometric proxies. Grey bands mark the
registered late window. Missing early angles are unresolved, not zero.
[Reproduction script and manifest](../archive/study-reviews/2026-11-08-surface-contact-tension/figure.py).

## Main result

Measured values below use spacing 0.0105 and timestep 0.00046875 at $t=30$.
Paired entries are tangent / supplied-cap preparations.

| Free-surface tension multiplier | Measured cap-angle proxy | Sharp-interface prediction | Centre separation / target radius | Full late-window stationarity |
| --- | ---: | ---: | ---: | --- |
| 1x | 85.77 / 88.76 degrees | 82.82 degrees | 1.5559 / 1.5389 | Fail / fail |
| 2x | 137.71 / 137.71 degrees | 135.95 degrees | 1.2283 / 1.2283 | Pass / pass |
| 4x | 157.49 / 157.49 degrees | 158.39 degrees | 1.1127 / 1.1127 | Pass / pass |

Contact tension is unchanged in all three branches. From 1x to 4x, the angle
increases by approximately **69–72 degrees**, and centre separation falls by
about **28%**. Both effects occur from both supplied preparations on both grids.
The common-state comparison passes for the 2x and 4x branches. Those branches
also meet the projected-rate threshold throughout $t=27$–30 at both clocks
and grids: **16/16 strengthened-surface paths** are candidate stationary states.

The 1x branch remains unsettled. All eight baseline paths fail stationarity,
and the two preparations fail common-state agreement on both grids. On the
finer grid, their late maximum projected rates are 0.00415 and 0.000743, versus
the fixed 0.0001 limit. Do not interpret the 1x values as equilibrium angles
or extend the completed horizon to obtain that label.

Every endpoint angle passes the declared eight-degree comparison with the
sharp-interface formula; the largest discrepancy is 5.94 degrees. Meeting
this tolerance does not make the nonstationary baseline an equilibrium.
The formula is a theoretical target for this symmetric idealization, not
an experimentally fitted target angle.

## Numerical and cell-integrity checks

| Check | Observed result |
| --- | ---: |
| Planar material checks | 12/12 pass |
| Maximum relaxed planar-energy relative error | 0.1822% |
| Maximum third-phase fraction in planar checks | 3.93e-6 |
| Largest paired late-field discrepancy | 1.952e-6; limit 0.01 |
| Largest paired angle discrepancy | 0.000277 degrees; limit 1 degree |
| Largest mesh angle discrepancy | 0.0642 degrees; limit 3 degrees |
| Largest mesh separation difference / R | 0.0001882; limit 0.03 |
| Maximum sampled occupancy-volume error | 1.444%; limit 5% |
| Maximum sampled boundary occupancy | 1.636e-10; limit 1e-8 |
| Maximum simplex error | 3.33e-16; limit 1e-12 |
| Connected high-phase interiors | One per cell in every observation |
| Minimum high-phase core / target volume | 17.67%; limit 5% |
| High-phase core overlap | Zero |

The high-phase core uses $u_i\geq0.9$; its fraction is not the cell's total
occupancy volume. Phase projection is part of the candidate constrained
dynamics. It is not comparable to the old backend's clipping counter.
Energy, volume, boundary and core checks are sampled every 0.3 time units;
the full late-window fields are remeasured during the audit.

## Execution and preserved failure

Data are under
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/surface-contact-tension-20261108`.
There are **zero new developmental histories**. Two CPU workers used a two-core
quota, 2-GiB memory limit, no swap and no GPU. The 24 complete field trajectories
were saved within 81 seconds of registration. This is a small axisymmetric
calibration workload, not a measured speedup of the full-3D solver. The complete
study occupies approximately 28 MB.

The original coordinator failed while serializing a NumPy boolean returned by
the energy gate. All 24 integrations had already saved complete histories and
late fields; the exception arose while writing worker summaries. The
[report recovery adapter](../archive/study-runs/2026-11-08-surface-contact-tension/recover_reports.py)
normalizes JSON scalar representations, reconstructs summaries, and executes
the original saved-field audit. It changes no equation, trajectory, threshold
or physical failure. No simulation was rerun.

The original failed coordinator status, traceback and empty temporary summaries
remain preserved. `status.json` now points to `report-recovery/review.json`;
the original status is copied byte-for-byte to
`report-recovery/original-status.json`. The original `failure.json` describes
the preserved export failure, not a current numerical failure.
All original pinned inputs remain unchanged. The 29 mechanical/workflow tests
and four export-recovery regression tests pass.

Evidence: [complete saved-field audit](../archive/study-reviews/2026-11-08-surface-contact-tension/review.json),
[planar checks](../archive/study-reviews/2026-11-08-surface-contact-tension/planar.json),
[source manifest](../archive/study-reviews/2026-11-08-surface-contact-tension/source_manifest.json),
[test record](../archive/study-runs/2026-11-08-surface-contact-tension/tests.json),
[recovery tests](../archive/study-runs/2026-11-08-surface-contact-tension/recovery-tests.json).
The [read-only verification script](../archive/study-reviews/2026-11-08-surface-contact-tension/verify.py)
also reproduces the complete published assessment exactly, apart from its
review timestamp, and checks the preserved originals and recovery source hashes.

## Meaning and next decision

This demonstrates a useful mechanical capability: explicitly separating
free-surface and contact tensions can produce pronounced compaction with
distinct cell interiors and interpretable cap geometry. Its direction agrees
with the mechanism measured by
[Firmin et al., Nature (2024)](https://www.nature.com/articles/s41586-024-07351-x).
The dimensionless tensions, volumes and times have not been fitted to their
embryos. The study does not establish that the old adhesion model could never
compact, nor does it identify the cause of an older developmental failure.

This is also **not spontaneous tissue-axis formation**: the doublet's symmetry
axis is supplied, and compaction makes the aggregate rounder. Chemistry,
polarity, division, fluid pressure, cavities and cell identity are absent.
Axisymmetry excludes off-axis instabilities. The new simplex/medium and volume
conventions require independent qualification before integration with existing
transport or GPU mechanics.

Close this bounded screen. The next priority is a **small full-3D audit of the
2x candidate**, including a nonsymmetric perturbation and a matched baseline,
before extending to developmental tissues. Retain the baseline's failed
stationarity result. A later biological calibration should use experimental
tension ratios and measured geometry, followed by contact-transport
recalibration. No new 3D simulation is launched by this assessment.
