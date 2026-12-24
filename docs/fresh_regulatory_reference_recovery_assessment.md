# Fresh regulatory CPU reference recovery: completed, not fully accepted

Reviewed 30 October 2026. **All sixteen integrations completed; the fixed
recovery ladder fails its registered accuracy criterion.** The separate saved-data
audit succeeds as an integrity check and confirms the numerical failure. The
original GPU pilot and this recovery remain unaccepted as complete studies.
No new GPU trajectory or independent developmental history was run.

[Design](fresh_regulatory_reference_recovery.md) ·
[Interruption/resume](fresh_regulatory_reference_resume.md) ·
[Saved-array audit](fresh_regulatory_reference_recovery_assessment.json) ·
[Readout summary](../archive/study-reviews/2026-10-30-fresh-regulatory-reference/completed-summary.json) ·
[Original pilot assessment](fresh_regulatory_pilot_assessment.md)

## Completion and verification

The four resumed cases finished, and their queued review completed at 11:01 EDT.
The resumed computation and review took 9 min 14 s after input verification.
Twelve completed integrations were reused; four interrupted progress-only folders
and the stale coordinator status were archived. Their interruption cause remains
unknown. All completed original files retain their hashes.

The audit verifies 182 files, including the 132 pinned source/input files and
all new result arrays. It reconstructs all 56 pairwise comparisons on every
native geometry knot, as well as recorded amounts, ligand budgets, division
transfers, capacity maps, concentrations and profile readouts. Its output hash
matches the completed coordinator record. All sixteen individual integration
checks pass: chemistry stays positive and finite, and event, budget and
online/reference discrepancies remain below their respective limits.

Maximum online/reference log discrepancy is 1.312e-5, below the separate 0.001
limit. Maximum reconstructed ligand-budget residual is 5.23e-14, event-amount
residual 5.90e-16 and birth concentration log discontinuity 1.86e-9. These checks
do not replace the stricter 1e-5 agreement required between reference solutions.

## What fails, and what improves

The fixed design crossed two geometry clocks, two solvers, two tolerance levels
and two maximum steps. Its acceptance rule requires every pair within each
geometry to have maximum absolute log concentration difference below 1e-5.

| Saved geometry | Passing comparisons, all settings | Largest difference | Outcome |
| --- | ---: | ---: | --- |
| Fine GPU clock | 28 / 28 | 6.832e-6 | Pass within this geometry |
| Refined GPU clock | 19 / 28 | 2.386e-5 | Fail |
| Both geometries | 47 / 56 | 2.386e-5 | Full ladder fails |

All nine failing comparisons involve **BDF at rtol=1e-11, concentration-scaled
atol=1e-13, on the refined geometry**. The largest difference is between its two
maximum-step settings, 0.01875 and 0.0046875. It occurs in G of cell 32 near
t=22.6023, after the last division. Solver disagreement at the smaller step is
1.695e-5; BDF tolerance refinement at that step changes the result by 1.522e-5.
Thus simply reducing the maximum step is not sufficient at this tolerance.
Errors do not decrease monotonically across every solver setting.

The finest reference level, **rtol=1e-12, concentration-scaled atol=1e-14**,
is more encouraging:

| Saved geometry | Passing finest-level pairs | Largest finest-level difference |
| --- | ---: | ---: |
| Fine GPU clock | 6 / 6 | 5.971e-6 |
| Refined GPU clock | 6 / 6 | 4.182e-6 |

These six pairs per geometry include both solvers, both maximum steps and their
crossed comparisons. On the refined geometry, finest-level BDF step sensitivity
falls to 1.953e-6 and Radau step sensitivity is 4.694e-7. This localizes the
remaining failure to insufficient reference accuracy at particular settings.
It does not identify the exact contribution of knot crossings, accumulated
early error or later dynamical amplification; the maximum-error location alone
cannot distinguish them.

**Finest-level agreement is a diagnostic result, not retrospective acceptance
of a selected subset.** The declared full ladder contains failed solver,
tolerance and step comparisons. Retain those failures and confirm a new finer
comparison before giving the reused GPU trajectories scoped acceptance.

## Scientific readouts are unchanged across references

Each of the sixteen references reproduces all three profile classifications at
every saved observation of its corresponding GPU trajectory. Additional checks
of the saved event samples confirm that every dividing mother remains
intermediate at all three thresholds.

- All endpoints have **16 N-high and 16 G-high cells**, with no intermediates,
  at every threshold. Final SD(log N) ranges from 2.8139256 to 2.8152744 across
  the two geometries and numerical settings.
- Both profiles first coexist at t=17.70, 18.15 and 18.60 under the loose,
  primary and strict thresholds; the one-unit persistence condition is confirmed
  at t=18.75, 19.20 and 19.65. These readouts agree across all sixteen references.
- The final division remains near t=15.35. Resolved profile coexistence therefore
  occurs after proliferation stops in this capped pilot.
- All 31 mothers are intermediate at division: there are no eligible resolved
  maternal profiles from which to estimate inheritance.

This is reassuring **outcome-level agreement**, despite failure of the declared
full trajectory-accuracy ladder. It is still one history and one feedback-off
context. The original seven transient classification differences between the
two GPU clocks and maximum homologous-cell log discrepancy 0.03252 remain;
agreement with each clock's own CPU reference does not remove them. No new claim
of cell-specific trajectory reproducibility, sorting or biological identity is
accepted here. Manuscript Results are not promoted by this review.

## Recommended next test

Use one **bounded finer confirmation on the refined geometry only**: four new
CPU integrations at rtol=1e-13 and concentration-scaled atol=1e-15, crossing
Radau/BDF and the same two maximum steps. Compare them with the four completed
1e-12 references on all native knots under the same 1e-5 limit. Preserve the
failed 1e-11 results and the original failed studies. The fine geometry's full
passing comparison can be reused; no GPU rerun is needed for this reference
question. This confirmation is recommended, **not launched by this review**.

If that confirmation passes, separately document scoped aggregate acceptance
and return to the planned tiny-input control and matched mechanical branches.
If it fails, stop automatic tolerance escalation and test integration across
individual geometry intervals to distinguish interpolation/step handling from
accumulated error. Do not relax the gate or claim that a passing reference
alone resolves the separate cellwise, inheritance or developmental-timing limits.
