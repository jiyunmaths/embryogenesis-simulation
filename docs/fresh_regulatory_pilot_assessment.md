# Fresh regulatory zygote pilot: completed trajectories, failed chemistry qualification

Reviewed 30 October 2026. **Scientific acceptance: withheld.** Both feedback-off
GPU paths for history 1201 completed the registered one-to-32-cell, t=0–24 window,
but the coordinator stopped on independent chemistry-solver disagreement. The
failed attempt and all thresholds remain unchanged. No other mechanical branch
or reserved history has been launched by this pilot.

[Registered design](fresh_regulatory_development.md) ·
[Saved-data review](fresh_regulatory_pilot_assessment.json) ·
[Review code](../archive/study-reviews/2026-10-30-fresh-regulatory-pilot/review.py) ·
[Figure](../archive/study-reviews/2026-10-30-fresh-regulatory-pilot/pilot-review.png)

## What completed

This is **one independent fresh history**, two numerical clocks and one mechanical
context. Regulation starts at the homogeneous one-cell equilibrium and remains
active through five generations. No imposed expression profiles or regulatory
partition noise are supplied. N-dependent tension, N-dependent adhesion and
polarity-dependent tension are all off. Polarity remains a diagnostic variable.

The job ran from 23:02 EDT on 29 October to 03:57 EDT on 30 October, about
4 h 54 min. The two GPU paths took 99.2 and 193.9 minutes, respectively. Each
completed 31 divisions, ended with 32 cells and no active furrows, and saved
161 common physical-time observations. The recorded coordinator PID has exited.
All eight independent chemistry integrations were saved despite the coordinator
exception. They use the full recorded native geometry and all 31 division maps.

## Numerical assessment

The separate saved-data review verifies **100 protocol source/input hashes** and
**146 distinct files overall**, including recorded output/checkpoint hashes. It
independently reconstructs profile labels, onset, inheritance eligibility,
amount-to-concentration conversion, event transfers, observation budgets,
transport spectra, Moran's I, timestep metrics and reference differences. It
does not rerun mechanics or independently re-execute the recorded force/restart
probes. No production data or frozen protocol is changed.

Both GPU trajectories pass their registered online checks. Maximum volume error
is 2.104% against a 5% limit; minimum equivalent radius is 6.687 voxels against a
four-voxel limit. Maximum observed boundary occupancy is 9.63e-10, below 0.01.
All observed nondividing cells and transport graphs are connected. Whole-ligand
budget and division-transfer residuals are near floating-point precision;
maximum recorded birth concentration discontinuity is 1.86e-9 against 1e-7.
The seven recorded force/restart probes per path pass, including active furrows
in all five generations. The independent NumPy check covers the initial step,
not the entire developmental trajectory or the shared furrow kernel.

| Full-window timestep comparison | Maximum difference | Registered limit | Outcome |
| --- | ---: | ---: | --- |
| Chemical log-distribution distance | 0.003076 | 0.01 | Pass |
| SD(log N) | 0.002198 | 0.005 | Pass |
| Relative transport spectrum | 0.4102% | 1% | Pass |
| Relative axis ratio | 0.07247% | 1% | Pass |
| Relative total volume | 0.005929% | 0.5% | Pass |
| Relative whole chemical amount | 0.2842% | 0.5% | Pass |
| Address-matched division time | 0.002344 | 0.05 | Pass |
| Endpoint occupied-field maximum | 0.001906 | 0.01 | Pass |

Both paths have the same lineage tree and equal cell counts at every regular
observation. Online one/two geometry-substep differences are 3.69e-6 and 9.56e-7,
below 0.001. Nevertheless, whole-distribution agreement is not cell-specific
trajectory qualification: maximum homologous-cell log discrepancy is **0.03252**,
above the separate 0.01 cell-specific criterion. Seven cell/time/threshold
classifications disagree transiently, always at intermediate/resolved transitions.
All final classifications agree. Neither endpoint agreement nor the aggregate
pass repairs the full-window cell-specific limitation.

**The independent chemistry gate fails at both registered tolerances.**
Original tolerances are rtol=1e-9 and concentration-scaled atol=1e-11; tighter
tolerances are 1e-10 and 1e-12. The unchanged maximum step is 0.01875.

| GPU geometry clock | Radau–BDF, original | Radau–BDF, tighter | Radau tolerance change | BDF tolerance change |
| --- | ---: | ---: | ---: | ---: |
| Fine | 6.916e-5 | 1.352e-5 | 4.562e-5 | 1.013e-4 |
| Refined | 5.507e-5 | 2.315e-5 | 6.037e-5 | 1.786e-5 |

Every entry must be below **1e-5**; all eight comparisons fail. The coordinator
reported the first original-tolerance failure, but the tighter runs do not pass
either. The review additionally reconstructs the tolerance comparisons that the
coordinator did not reach. Each individual CPU solution passes its positive-state,
budget, birth, transfer-volume and online/reference checks; maximum reported
online/reference discrepancy is 1.159e-4, below 0.001. Agreement with an online
path at that looser limit cannot replace agreement between independent solvers.

The maximum registered solver/tolerance discrepancies occur in **G of cell 32**,
around t=22.58–22.60, well after the last division. This localizes the failure to
the late expression transition rather than the instantaneous event map. It does
not establish whether accumulated reference error, step handling across native
geometry knots or another integration issue is responsible. A stricter CPU
reference study is needed before accepting the trajectory.

## Provisional scientific observations

The following describe saved trajectories, **not accepted new findings**.

1. **Different expression profiles arise from the fresh start.** Both clocks
   finish with 16 N-high and 16 G-high cells, no intermediates, at all three
   observation thresholds. Final SD(log N) is 2.81393 and 2.81527. These are
   expression categories defined after simulation, not imposed fates or a
   demonstration of biological identity. One 16:16 endpoint is not evidence of
   robust proportion regulation.
2. **Resolved profile coexistence occurs after division stops.** The last
   division is t=15.35508 / 15.35309. Continuous contrast already grows during
   cleavage—SD(log N) is about 0.041 at t=15—but both resolved categories first
   coexist at t=17.70, 18.15 and 18.60 under the loose, primary and strict
   thresholds. They meet the registered one-unit persistence condition at
   t=18.75, 19.20 and 19.65, respectively. These timings agree at both clocks.
   Thus this pilot does not demonstrate resolved differentiation while division
   continues, despite continuously active chemistry during development.
3. **Inheritance is not measurable in this history/window.** All 31 mothers
   are intermediate immediately before division at every threshold. All 62
   daughter observations are excluded for that reason: zero eligible mothers'
   resolved profiles and no retention fraction to estimate. This is neither
   0% retention nor evidence that inheritance fails.
4. **Positive raw Moran's I is insufficient evidence of sorting.** At the
   refined endpoint it is +0.0593 with all contacts but −0.2481 after removing
   sister contacts; the fine path agrees. The positive sign depends on including
   sister contacts. This is an association, not a causal test of their role.
   The final axis ratio is about 1.286, produced in a feedback-off path; no
   chemistry-driven shape effect can be inferred without matched controls.

![Provisional pilot measurements; independent chemistry qualification failed](../archive/study-reviews/2026-10-30-fresh-regulatory-pilot/pilot-review.png)

## Decision and next test

Keep this attempt **failed / not scientifically accepted**. Do not launch the
remaining 22 cohort paths or promote these observations into the manuscript's
completed Results. The manuscript's prospective account remains a description
of the study design, not evidence that this pilot passed.

The next economical step is a **separately recorded CPU-only reference recovery**
using these saved native geometries and division maps. Tighten Radau/BDF tolerance
levels and test step-size sensitivity across the geometry knots, retaining the
same 1e-5 solver/tolerance gate, 0.001 online gate and all event/budget checks.
There is no present reason to discard or rerun the approximately five-hour GPU
trajectories merely to repeat that reference calculation. Preserve the original
failure even if a new reference ladder succeeds. Exact cellwise trajectory
claims still require their own qualification after reference recovery.

Only then consider the already planned amount-conserving tiny-input sensitivity
control and matched mechanical branches. Keep the post-division timing visible:
to test inheritance of a resolved profile, a later prespecified division window
must actually overlap resolved expression differences. Do not silently extend
this fixed-duration, 32-cell-capped pilot or replace a nonforming history.
