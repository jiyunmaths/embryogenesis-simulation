# Material feedback strengthens division-associated contact correlation in a second history

**The registered history 1203 comparison passes aggregate numerical acceptance
and resolves a positive feedback contribution to family-level contact
organization.** This repeats the direction found in history 1202. Both feedback
states form the same endpoint chemical profiles at the same observed onset.
Sorting, an additional tissue axis and autonomous identity remain unestablished.

[Prospective protocol](division_feedback_history1203.md) ·
[Explicit optimized continuation](division_feedback_optimized_resume.md) ·
[Independent final review](../archive/study-reviews/2026-11-06-division-feedback-h1203-final/review.json) ·
[Review provenance](../archive/study-reviews/2026-11-06-division-feedback-h1203-final/manifest.json) ·
[Independent endpoint calculation](../archive/study-reviews/2026-11-06-division-feedback-h1203-final/endpoint_review.py).

## Matched intervention and primary result

All arms share history 1203's complete t=16.2 developmental state: 32 cells,
intermediate regulatory profiles and no active furrows. Retain N-dependent
tension and adhesion with c_gamma=0.25 and c_A=0.35, or set both coefficients
to zero. Cross that intervention with no further division or a complete
32-to-64-cell wave. Polarity tension contrast stays zero. Earlier development
under feedback is inherited in every arm, so this is withdrawal at a common
entry, not feedback-free development from the zygote or a polarity test.

The primary metric groups descendants into their 32 entry maternal families.
It volume-weights family N concentrations, sums between-family conductances
and excludes the same original sister-family contacts in all arms. Moran's I
measures whether strongly connected families have similar log N concentrations.
It can change through concentrations or contact weights without cell sorting.

| Sister-excluded family Moran's I at t=24 | Fine timestep | Refined timestep |
| --- | ---: | ---: |
| Feedback ON, no division | 0.037532 | 0.037619 |
| Feedback ON, division wave | 0.231585 | 0.231602 |
| Feedback OFF, no division | -0.037856 | -0.037788 |
| Feedback OFF, division wave | 0.096372 | 0.096143 |
| Feedback-by-division interaction | **0.059826** | **0.060052** |

The interaction is the ON wave-minus-no-division difference minus the same
difference after feedback withdrawal. Both estimates exceed the registered
threshold **0.01**, with the same positive sign. Conservative timestep
uncertainty is 0.000400772, calculated by summing absolute four-arm differences
to prevent cancellation. Conservative solver uncertainty is 1.65230e-8 using
all four independent reference endpoints per arm. Five times the larger
uncertainty is 0.00200386, so the prespecified 0.01 floor sets the threshold.
This is a numerical resolution criterion, not a statistical confidence interval.

An independent explicit double-sum calculation reconstructs all eight online
endpoint values and all 32 ON/OFF reference endpoint metrics. Online Moran
values agree within 8.33e-17; the independently computed solver uncertainty
differs by only 3.5e-17. All 78 registered assessment-input hash checks pass.

| Existing intervention background | Fine interaction | Refined interaction |
| --- | ---: | ---: |
| [History 1202](division_feedback_assessment.md) | 0.079217 | 0.079340 |
| History 1203 | 0.059826 | 0.060052 |

The same signed contribution is now resolved in two independently generated
developmental backgrounds. These are two existing histories reused for the
intervention, not new zygotes, eight independent arms or a population rate.

## Formation, allocation and shape

In every arm and both clocks, primary sustained coexistence starts at t=17.55
and confirms at t=18.60, at the 0.15 observation interval. Both wave arms have
active cytokinesis at onset and confirmation and ten new births in that window.
Every starting mother divides exactly once; all counts 32–64 are visited,
the final new birth is at 20.5003125/20.5001953 and no endpoint furrows remain.
Strict and loose classification thresholds also show formation during cleavage.

No-division endpoints contain 16 N-high/16 G-high cells; division endpoints
contain 32 N-high/32 G-high cells. All three thresholds give the same allocation.
Matched ON/OFF endpoint addresses have no category disagreements. Feedback
therefore changes contact-weighted organization without changing the observed
final profile allocation or primary formation time in this preparation.

| Refined endpoint | ON, no division | ON, wave | OFF, no division | OFF, wave |
| --- | ---: | ---: | ---: | ---: |
| Axis ratio | 1.146009 | 1.072066 | 1.145263 | 1.070024 |
| SD(log N) | 2.896225 | 2.947062 | 2.896225 | 2.945880 |

Both wave arms are rounder than their no-division controls. The ON/OFF wave
axis difference is about 0.19%. This does not establish additional shape
symmetry breaking, physical sorting or a new axis. The correlation result
also does not identify whether contact weights or chemical values account for
most of the interaction.

## Numerical acceptance and retained exclusions

The service finished successfully at 19:28:48 EST on 6 November 2026, after
6 h 38 min 53 s. All four OFF paths and 16 new CPU references are complete;
four accepted ON paths and 16 references are reused by hash. One completed
OFF control is reused from the interrupted execution; the refined control
resumes at t=20.7 and both wave paths use the explicitly recorded faster
implementation from t=16.2. Original interrupted outputs remain unchanged.

Both OFF branch audits pass native-state conservation, independent solver,
full-history aggregate timestep, lineage/event, occupied-field and checkpoint
checks. All 22 production replay/original-arithmetic probes pass. The resumed
control agrees exactly in the registered measurements with all seven retained
original-backend observations through t=21.6. Its uncheckpointed prefix
mechanical extrema remain explicitly conservative passing-screen bounds,
not measured extrema. This acceptance covers the declared scientific windows;
it does not establish whole-development backend equivalence or an end-to-end
speedup against a matched original-backend run.

| New-path check | Maximum | Registered limit |
| --- | ---: | ---: |
| Native solver/tolerance log discrepancy | 9.27236e-7 | 1e-5 |
| Online/reference log discrepancy | 1.51736e-6 | 0.001 |
| Independent reference ligand-budget residual | 7.71546e-14 | 1e-8 |
| Aggregate clock log-distribution discrepancy | 0.00672427 | 0.01 |
| Aggregate clock contrast discrepancy | 0.00341317 | 0.005 |
| Relative transport-spectrum discrepancy | 0.00312268 | 0.01 |

**Individual-cell trajectory qualification remains false in three of four
arms.** OFF/no-division has homologous log error 0.00960683 and two transient
threshold-disagreement records. OFF/wave has error 0.00973098 and seven such
records. The reused ON/wave failure also remains; only ON/no-division qualifies.
Endpoint agreement does not repair those transient failures. Descriptive
daughter-retention counts must not be promoted to qualified general inheritance
or autonomous commitment.

Close this bounded replication. Continued material feedback strengthens
division-associated contact correlation in both tested intervention backgrounds,
while formation and endpoint allocation survive withdrawal. Physical sorting,
polarity necessity, a new axis and autonomous identity remain separate questions.
No additional run is queued by this review.
