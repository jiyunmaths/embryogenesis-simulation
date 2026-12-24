# Fresh regulatory reference confirmation: aggregate qualification passes

Reviewed 30 October 2026. **All four new integrations and the independent
saved-array audit complete successfully.** The full refined-geometry comparison
passes its prospectively fixed accuracy criterion. Together with the preserved
fine-geometry reference ladder and original physical/mechanical timestep checks,
this permits scoped acceptance of aggregate measurements in **one fresh history,
1201, with mechanical feedback off**, over t=0–24. It does not qualify individual
cell trajectories or establish biological identity, inheritance or polarity
causality.

[Fixed design](fresh_regulatory_reference_confirmation.md) ·
[Resume scope](fresh_regulatory_reference_confirmation_resume.md) ·
[Independent audit](fresh_regulatory_reference_confirmation_assessment.json) ·
[Verified results summary](../archive/study-reviews/2026-10-30-fresh-regulatory-confirmation/completed-summary.json)

## Completion and provenance

The two missing Radau integrations were relaunched under a user service at
12:24 EDT and completed in 15.4 and 15.5 minutes. The comparisons and audit
finished at **12:40:46 EDT**, 16 min 17 s after resume verification. The service
exited successfully and has no remaining workers. The two earlier completed
BDF results were reused byte-for-byte; interrupted progress files and stale
status remain archived. No GPU trajectory was rerun.

The independent audit verifies **206 files**, including the original 192
protocol pins and the completed results. This review rechecks those hashes,
the protocol and audit-script hashes, identical local/study audit copies, the
coordinator's final audit hash, and the resume manifest's preserved results,
sources and interrupted artifacts. It confirms that the original pilot still
has status `failed` and the prior reference recovery `failed_reviewed`.
The new acceptance is separately scoped; neither earlier failure is erased.

## Numerical result

The refined-geometry design compares eight references: Radau and BDF, two
maximum steps, and rtol=1e-12/1e-13 with concentration-scaled atol=1e-14/1e-15.
Every pair is compared at all **204,832 native geometry knots**, across the
31 division maps. The full passing fine-geometry ladder is reused without
discarding any of its settings.

| Check | Result | Unchanged limit |
| --- | ---: | ---: |
| Refined geometry, all 28 reference pairs | 28/28 pass; maximum 4.182e-6 | 1e-5 |
| Fine geometry, all 28 previously audited pairs | 28/28 pass; maximum 6.832e-6 | 1e-5 |
| New 1e-13 references only, six pairs (diagnostic subset) | 6/6 pass; maximum 1.278e-7 | 1e-5 |
| Refined online/reference concentration agreement | maximum 4.024e-6 | 0.001 |
| Refined native-knot ligand-budget residual | maximum 5.271e-14 | 1e-8 |
| Refined division-amount residual | maximum 3.940e-16 | 1e-10 |
| Refined birth concentration log discontinuity | maximum 1.862e-9 | 1e-7 |
| Refined event-volume adjustment | maximum 1.862e-9 | 1e-7 |

All eight refined references remain positive and finite. The audit reconstructs
the division maps, inherited secretion/uptake capacities, budgets and 223
observation/event samples per reference. Sample reconstruction error is zero.
The largest comparison still involves the two reused 1e-12 references, in G of
cell 32 near t=22.603. Among the new references, Radau and BDF differ by at most
1.278e-7. This supports adequate reference accuracy for this bounded trajectory;
it does not prove the earlier errors arose from one particular knot-crossing
or accumulation mechanism.

For each solver at 1e-13, the two maximum-step settings give identical output.
Adaptive tolerance control evidently makes that cap change ineffective for
these solves. Those duplicate outcomes are not an independently realized
step refinement, and none of the numerical repeats increases the history count.
Acceptance uses the entire declared comparison and the independent audit,
not only the finest subset.

## Developmental interpretation

The qualified aggregate readout is **expression-profile formation from an
initially homogeneous zygote preparation**, with continuously active N/G/F
regulation and no imposed high/low categories or regulatory partition noise.
Both GPU clocks reach 32 cells after 31 divisions and finish with **16 N-high
and 16 G-high cells, with no intermediates**, at all three registered thresholds.
These categories are measured after simulation; they are not biological lineage
assignments. The new references preserve every observation's profile labels
for their corresponding GPU path. Final SD(log N) is about 2.81393 on the fine
geometry and 2.81527 on the refined geometry.

| Profile thresholds | First sustained coexistence | Persistence confirmed |
| --- | ---: | ---: |
| Loose, 0.25/0.75 | t=17.70 | t=18.75 |
| Primary, 0.20/0.80 | t=18.15 | t=19.20 |
| Strict, 0.15/0.85 | t=18.60 | t=19.65 |

The last division occurs near **t=15.35**. Thus threshold-resolved coexistence
appears **after the 32-cell division cap is reached**, although chemistry was
active during cleavage. Every dividing mother remains intermediate at all
three thresholds. There are **zero eligible resolved maternal profiles for an
inheritance estimate**, not a measured failure of inheritance.

The original aggregate timestep comparison passes for concentration
distributions, contrast, transport spectrum, geometry and whole amounts.
However, maximum homologous-cell log discrepancy remains **0.03252**, and
seven transient profile classifications differ between GPU clocks. CPU agreement
with each clock's own geometry does not remove that cell-specific limitation.

Only the feedback-off branch is represented. This result neither demonstrates
polarity-dependent differentiation nor attributes tissue shape to chemical
feedback. Formation-onset attribution also remains open: the planned small-input
control is needed to assess sensitivity to weak seeds before interpreting the
observed symmetry breaking as robust selection by developmental geometry.
Spatial sensitivity and physical extracellular-route validation remain separate
questions. No evidence of autonomous identity, functional specialization,
mechanochemical sorting or a history-level success rate is added.

## Next test

Return to the registered **tiny-input sensitivity control**: a single relative
1e-6, amount-conserving N redistribution between the first two daughters,
compared with the zero-noise baseline. Pin its event/reference accounting and
measurement criteria before execution. This asks whether a very small controlled
seed changes onset, composition or which cells occupy the expression profiles;
it does not impose differentiated cell identities.

Then proceed through matched material-feedback/polarity branches and reserved
independent histories 1202/1203. A separate inheritance experiment must arrange
division while maternal profiles are already resolved rather than silently
extending this capped pilot. No next simulation was launched by this review,
and manuscript files remain unchanged.
