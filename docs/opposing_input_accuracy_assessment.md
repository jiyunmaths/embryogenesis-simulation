# Opposing-input positive control: numerical correction passes

11 November 2026. Protocol: `opposing-input-accuracy-v1`.

**The held-input switching positive control is now numerically qualified for
this fixed-graph preparation.** Four corrected BDF continuations pass the
unchanged numerical gates. Both selected profiles reverse G and N under both
opposing-input controls; the classifications are unchanged. There is still no
withdrawal/recovery result, physical cue calibration or biological fate claim.

## What changed

The [original assay](opposing_input_control_assessment.md) failed four strict
positive-log checks while ERK decayed toward zero. Keep its failure and all
artifacts intact. Before executing this correction, the
[protocol](opposing_input_accuracy_protocol.json) fixed exactly four new runs:
bounded/saturated opposing inputs, plus/minus orientations, original BDF.

Only absolute tolerance changed, from 1e-12 to 1e-15. BDF relative tolerance
remained 1e-10, maximum step 0.25, and observation spacing 0.25. The same
initial states, capacities, contacts, full actual ligand dynamics, fixed
kinetics, input occupancies and targets were used over time 190–280. The late
window remains 260–280. Neither the 1e-8 log-eligibility floor nor the 1e-5
log-error limit changed. No dose, duration, target or tolerance sweep followed.

The new root contains four newly integrated trajectories and explicit,
hash-verified links to 28 prior trajectories. All 32 are evaluated together;
there were **four new integrations**, not 32 new runs. The original case key
`BDF_original` is retained for provenance; `solver_overrides` in registration
and result records the corrected absolute tolerance for precisely those cases.
The reused original-BDF native/sham cases retain their original tolerances.

## Numerical result

All 168 targeted tests pass. Four continuations took 6.09 seconds on two
single-thread CPU workers. The composed dataset passes **all 616 original
numerical gates**. An independent saved-array reader passes **3,372 checks**,
including reconstruction of every gate and switching observation, unchanged
scientific protocol, exact four-case execution, source hashes, preserved parent
artifacts and all 56 reused NPZ/JSON links. It performs no extra integration.

| Corrected case | Original positive-log error | Corrected positive-log error | Fixed limit |
|---|---:|---:|---:|
| Bounded, plus | 4.58884e-5 | 8.60030e-7 | 1e-5 |
| Bounded, minus | 4.58884e-5 | 8.60024e-7 | 1e-5 |
| Saturated, plus | 6.38938e-5 | 1.57604e-6 | 1e-5 |
| Saturated, minus | 6.38951e-5 | 1.57370e-6 | 1e-5 |

The largest corrected log discrepancy is 1.57604e-6, approximately 40.5 times
smaller than the original assay maximum. Across the composed dataset, maximum
invariant-bound-normalized physical path difference is 2.17e-9, maximum internal
ligand-budget residual 1.01e-14 and rotation discrepancy 2.28e-10. Native/sham
paths remain bitwise identical and reproduce their accepted native references
exactly. Physical bounds, occupancy bounds, intervention locality and signed
opposing initial ERK drives pass.

![Original and corrected BDF errors](images/opposing-input-accuracy.png)

## Scientific interpretation

Every switching classification agrees with the original assay. Both G and N
cross their dynamic native-reference midpoints in the opposite direction by
more than 0.01 of their activity bounds, and the full G/N/R/E profile remains
opposite-nearer by more than 0.01 normalized RMS throughout time 260–280.
Both targets meet these criteria under the bounded and saturated interventions
in all four variants and both orientations (32 nested forced-target readouts).
Native/sham do not switch. The primary tighter-Radau trajectories were reused
without alteration; their reported endpoint values in the original assessment
therefore remain exact.

This separates a solver-accuracy issue from the observed regulatory reversal:
tighter absolute accuracy resolves the near-zero discrepancy without changing
the scientific classification. It qualifies the **held-input positive control**,
not autonomous identity or recovery after a challenge. Profiles can overshoot
the opposite native reference substantially; opposite-nearer does not mean
exact adoption of that reference.

The imposed high input from the closed-pool bound (occupancy 0.0634542) is an
input ceiling, not proven attainable delivery by the dynamic ligand pools.
Saturation (occupancy 1) is an ideal pathway limit. Actual ligand production,
loss and exchange remain dynamic, but the intervention overrides the natural
ligand-to-ERK input at the targets. Neither intervention is an experimentally
calibrated treatment. This is one engineered post-cleavage preparation and one
selected pair; solvers, orientations and cells are nested controls. No moving
geometry, further division, fresh developmental history or external prediction
is tested.

## Next decision

The gate now permits a separately registered **maintained-versus-withdrawn
opposing-input experiment** with full ligand dynamics and native/sham controls.
Start both branches from the same challenged state, restore natural inputs only
in the withdrawn branch, and measure return toward original profiles versus
retention of the switched profiles. Fix challenge duration, recovery window and
readout before integration. Such a test can assess finite-window regulatory
recovery; it still cannot by itself establish biological lineage commitment.
No withdrawal simulation was run as part of this correction.

Artifacts: `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/opposing-input-accuracy-v1/`.
