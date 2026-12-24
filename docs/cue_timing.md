# Does cue timing change the opportunity for formation?

Use [cue_timing_protocol.json](cue_timing_protocol.json) for the bounded design.
This follows the [evening review](../reviews/2026-11-11-claude-evening-updates-review.md)
and the saved-data cue-to-state diagnostic. The review's three shared-pool delayed
seed forecasts are already known; disclose them rather than calling this an
entirely unseen confirmation.

Compare the same sixteen-cell circuits, twelve random seed families 11001–11012,
3% and 10% amplitude, local ring/shared pool and BDF/Radau. Apply a ten-unit pulse
at time 0 or time 100. After withdrawal, observe for 90 units in both cases. The late
readout is 80–100 or 180–200 respectively. Comparing these windows controls time
since stimulation; stopping both arms at 100 would confound timing with duration.

The early 100 trajectories / 200 segments are reused from the qualified size study.
The delayed 100 trajectories / 200 segments are new. Each delayed branch starts from
the exact saved time 100 zero-cue endpoint for its transport context and method,
including all GNRE, dynamic ligand and cumulative production/loss budgets. Thus
all draws share one of four preparations. Do not reset budgets or repeat the
preconditioning for each seed. The autonomous RHS has no direct clock input;
this tests the effect of the **starting chemical state**, not chronological age
itself. Time100 is a near-stationary preconditioned preparation, not an exact
steady state or an embryo's developmental age.

All published kinetics, capacity, transport laws, random gain vectors, exposure
lengths and biological readout definitions remain fixed. The delayed pulse ends
at 110; thereafter gains return to one. No persistent heterogeneity, ongoing
noise, removal, growth, division or mechanics is introduced. Zero branches at
both timings check spatial uniformity and common local/shared reference paths.

For every new delayed segment, both methods use rtol=1e-13 and atol=1e-16, with
analytic Jacobians and maximum step/observation spacing 0.25. This global accuracy
policy is chosen before delayed outcomes. Reused early settings remain explicit
in their records. Require normalized cross-method path error <= 1e-7, eligible
positive-log error <= 1e-5, invariant-box error <= 1e-12 and relative ligand amount
budget error <= 1e-9. Forks and gains are checked exactly. Formation and final/late
activity-band classifications must agree. Preserve failure; no post-outcome
accuracy, cue, duration or seed expansion.

Formation means both normalized G/N ranges exceed 0.001 with negative covariance
at every late observation. Save continuous GNRE/F profiles and descriptive
N-dominant/G-dominant/coactive/other regions, plus per-seed early/delayed effects
and Wilson intervals. Different formation counts at two amplitudes are not a
measured universal threshold shift. The replication unit is twelve paired random
preparations, not cells, methods or independent developmental histories.

The producer wraps the pinned `VectorReception` RHS/Jacobian. A separate reader
reconstructs numerical gates, observed profiles, formation, activity regions,
population summaries and paired effects from saved arrays, with no model imports
or additional solves. Two single-thread CPU workers execute new segments.
Automatic audit, plots, verified CSVs and artifact hashes follow completion.
The stop rule excludes automatically adding persistent-cue removal experiments.
