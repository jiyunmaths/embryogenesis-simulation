# Starting chemical state changes responsiveness to the same cue

11 November 2026. Protocol: `cue-timing-v1`.

**The early cue-to-state rule is preparation dependent.** With the same sixteen
cells, fixed kinetics, saved random gains, ten-unit pulse and ninety-unit
post-pulse observation, shared 3% formation falls from 12/12 at the initial rise
to 1/12 after uniform preconditioning. At 10%, shared formation remains 12/12, but
the mean N-dominant fraction falls from 33.85% to 21.88%. Thus onset frequency and
population composition are distinct readouts, and the early -2.5% descriptive
gain cut is not a universal threshold.

This comparison is **complete and numerically qualified under a corrected
independent reader**. An audit-only variable-shadowing defect was fixed in a
separate output folder, with zero reintegration. Original failed audit files,
source, results, manifests and receipts remain unchanged.

## Controlled comparison and evidence units

[Method](cue_timing.md), [protocol](cue_timing_protocol.json).
Early pulse 0–10, readout 80–100; delayed pulse 100–110, readout 180–200. Both arms
have ten units of stimulation followed by ninety units without the cue.
Every delayed branch starts from the exact matching transport/method zero-cue
time 100 endpoint, carrying GNRE, evolving ligand and cumulative production/loss
budgets. No per-seed preconditioning, budget reset or prescribed high/low identity
is introduced. Local ring and shared pool retain their original laws/capacities.

The autonomous equations do not read the clock. This comparison changes the
**starting chemical state**, not chronological age by itself. Preconditioning
changes both intracellular GNRE and background ligand; it does not isolate those
two contributions or establish an embryo's developmental competence window.
Time 100 is a near-stationary preparation, not an assumed exact equilibrium.

The same twelve seed families 11001–11012 are paired across timings, amplitudes,
contexts and methods. BDF is primary; Radau validates every condition. Cells and
solvers are not independent embryos or developmental histories. Early outcomes
and the reviewer's exploratory delayed shared-pool forecasts for 11001–11003
were already known at registration. The nine other seed families and local
context extend that forecast, not a wholly unseen confirmatory experiment.

Reuse 100 early trajectories / 200 segments; compute 100 delayed trajectories/
200 segments. There are 200 represented trajectories and 400 evaluated segments,
zero new developmental histories and no fitting. Two single-thread workers
finish integration and producer summarization in 465.11 seconds (7.75 minutes).

## Acceptance and the preserved audit defect

All **3,216 numerical gates** pass. Every delayed segment uses the prospectively
chosen BDF/Radau rtol=1e-13 and atol=1e-16. Early records retain their original
qualified settings. Maximum step and observation spacing remain 0.25, and all
numerical and scientific thresholds are unchanged.

| Timing | Maximum normalized method discrepancy | Maximum eligible positive-log discrepancy | Maximum ligand-budget residual |
|---|---:|---:|---:|
| Early (reused) |3.60e-8|3.98e-7|7.75e-15|
| Delayed (new) |7.28e-10|5.11e-9|1.24e-14|

Limits are 1e-7, 1e-5 and 1e-9 respectively. Exact starting-state/fork/cue tests,
physical bounds, time windows, paired gains, formation and final/late bands pass.
All eight zero controls remain uniform and unformed. Primary random preparations
retain their descriptive activity bands throughout the late observation window.

The original independent delayed reader used `as z` while opening the preparation
NPZ, overwriting its local centered-cue array `z`. It consequently reconstructed
200 false cue failures and 400 related value/pass mismatches, despite the saved
arrays and producer's cue checks being correct. The early reader passed.

The separate corrected reader loads preparation state in a helper, preserving
the cue variable. It changes no threshold, observation, array, model, solve or
source receipt. All **16,801 independent checks** now pass, reconstructing every
gate, endpoint, population summary and paired effect. All **116 focused tests**
pass, including the added preparation-reader regression test (115 passed before
launch). No numerical correction or additional integration was needed.

The correction verifies the original 827-file manifest before/after reading,
checks original receipt/source hashes, and separately verifies its 18 manifest
entries. Both CSV exports are checked: 200 preparation rows and 3,200 per-cell rows.
The figure is visually inspected and copied unchanged into `docs/images`.
The original verification remains false for its failed audit, and the separate
corrected verification qualifies the same simulation paths.

## Formation and population mix

Fractions average all twelve preparations per condition, including unformed
ones. The fixed N-dominant, G-dominant, coactive and other activity regions are
descriptive model states, not experimentally calibrated fates.

| Timing | Cue | Transport | Formed /12 | N-dominant % | G-dominant % | Coactive % | Other % |
|---|---:|---|---:|---:|---:|---:|---:|
| early | 3% | local | 2/12 | 1.042 | 0.000 | 98.958 | 0.000 |
| early | 3% | well_mixed | 12/12 | 18.750 | 0.000 | 81.250 | 0.000 |
| early | 10% | local | 12/12 | 26.042 | 0.000 | 73.958 | 0.000 |
| early | 10% | well_mixed | 12/12 | 33.854 | 5.729 | 60.417 | 0.000 |
| delayed | 3% | local | 0/12 | 0.000 | 0.000 | 100.000 | 0.000 |
| delayed | 3% | well_mixed | 1/12 | 0.521 | 0.000 | 99.479 | 0.000 |
| delayed | 10% | local | 8/12 | 5.729 | 0.000 | 94.271 | 0.000 |
| delayed | 10% | well_mixed | 12/12 | 21.875 | 0.521 | 77.604 | 0.000 |


![Matched cue-timing comparison](images/cue-timing.png)

## What the comparison establishes

- **Weak-cue formation is mainly an initial-state opportunity.** Shared 3% loses
  formation in 11 paired families; one, seed 11006, still forms after preconditioning.
  Its endpoint contains exactly one N-dominant cell. Therefore the result is
  1/12, not a universal inability to initiate late. Shared N-dominant counts sum
  to 36 cells early but only 1 late, although the applied gain vectors are identical.
  The remaining delayed shared cells are coactive. Local 3% falls from 2/12 to 0/12.
- **The preconditioned state can still be driven across the contrast criterion.**
  Shared 10% forms in 12/12 at both timings; local 10% falls from 12/12 to 8/12.
  A strong enough pulse can therefore initiate sustained contrast in the later
  preparation. This is not complete irreversible loss of responsiveness.
- **Universal formation does not preserve the mixture.** Shared 10% N-dominant
  fraction drops 11.98 percentage points and G-dominant fraction drops 5.21 points,
  while coactivity rises 17.19 points. Local 10% N-dominant fraction drops 20.31 points.
  No late-only formation outcomes occur at either amplitude/context.
- **The early gain threshold cannot be transferred across preparations.**
  At shared 3%, the old 0.975 cut predicts 36 N-dominant cells from the same gains,
  while only 1 is observed late. The two tested amplitudes establish protocol
  dependence; they do not locate a new threshold, measure a threefold shift,
  or show that all delayed timings and pulse lengths behave similarly.

This qualifies controlled cue-triggered regulatory differentiation and a
starting-state-dependent opportunity for formation. It adds no biological
lineage map, autonomous identity, proportion restoration, division/inheritance,
moving contacts or 3D shape evidence. Most cells remain coactive. The cue-tail
interpretation of the early matrix remains valid within its original protocol;
this experiment establishes a boundary on its generality.

## Next decision

Close this timing matrix without extra delays, amplitudes or duration scans.
The next bounded candidate is **removal under persistent reception heterogeneity**,
with a matched withdrawn-cue symmetry control, matched removal of coactive cells,
and untouched continuations. Keep the original surviving gains and fixed kinetics,
explicitly account for removed ligand capacity/amount, and measure newly converted
N-dominant cells versus removed cells at the preparation level. Declare whether
any gain recentering is a separate arm rather than silently changing cell attributes.

Persistent heterogeneity is a different modeling assumption, not autonomous
memory or a default embryo mechanism. The review's three-seed replacement counts
are known forecasts, not validation data. This follow-up must be registered
before its remaining outcomes. The separate [follow-up is now complete and
qualified](persistent_removal_assessment.md), using a common maintained time 100
preparation for both cue policies. New stable N-dominant survivors appear in
10/12 versus 1/12 preparations under retained versus withdrawn gains, but original
fraction restoration meets the nearest-count criterion in only 1/12 versus 0/12.
This supports partial recruitment, not reliable proportion regulation.

## Saved evidence

Simulation output: data4 `output/benchmarks/cue-timing-v1`.
Corrected audit/report: data4 `output/benchmarks/cue-timing-audit-correction-v1`.

- Original producer result SHA-256:
  `3a92e1dbe36e82cef63e64010cbd958de4573fa9565cc83bb92fa614f0d70ae9`.
- Corrected independent audit SHA-256:
  `ecb832838ae8c1501cd2d33745b5614612acc1d06c606fae0791c7fbd1c78a96`.
- `audit_correction.json` pins the original failures and corrected source;
  corrected `verification.json` and `artifact_manifest.json` describe the
  audit-only result. Original source/arrays remain under their own manifest.
- Sources: `cue_timing.py`, original `cue_timing_audit.py`,
  corrected `cue_timing_audit_corrected.py` and audit-only
  `cue_timing_audit_fix.py` under `benchmarks/stage_response`.
