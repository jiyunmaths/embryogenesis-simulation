# Finer regulatory reference confirmation: interrupted, partially reviewed

Reviewed 30 October 2026. **Two of four new integrations finished; the
coordinator and study workers are no longer running.** The saved `running`
status is stale. The termination cause is unknown: neither unfinished case
has a failure file, and the coordinator log contains no exception. This is
an incomplete execution, not a demonstrated numerical failure of this
confirmation design.

[Fixed design](fresh_regulatory_reference_confirmation.md) ·
[Partial saved-data review](../archive/study-reviews/2026-10-30-fresh-regulatory-confirmation/interrupted-partial-review.json)

## Completed and missing work

Both BDF integrations at rtol=1e-13 and concentration-scaled atol=1e-15
finished t=24, with all 31 division maps and 204,832 native geometry knots.
They took 7.0–7.1 minutes and finished around 11:19 EDT. Their saved
individual positivity, budget, event, birth and online/reference checks pass.
Both Radau cases have only progress records, last saved around 11:18 EDT
after the 31st of 32 integration epochs, at t=15.3530859375. Their last
interval ends at t=24; progress records do not contain restartable chemical
states. The interruption time itself was not recorded.

The full assessment and automatic independent audit were never reached.
No final `assessment.json` or `review.json` exists in the study root.
There is no meaningful remaining wall-clock estimate while the jobs are
stopped. This review does not relaunch them or modify the original output.

## What the available data support

The review verifies the protocol hash, all **192 pinned files**, and hashes
of both completed runs' saved arrays and samples. Direct reconstruction on
the native arrays checks positivity, geometry/time correspondence and ligand
budgets. All **15 available pairwise comparisons** among the four reused
1e-12 references and two new 1e-13 BDF references pass the unchanged
maximum absolute log-concentration limit of 1e-5. The largest difference is
**4.18172e-6**. Thirteen of the required 28 comparisons remain unavailable
because the new Radau references are missing.

Both new BDF outputs are byte-identical at the two maximum-step settings,
including identical function-evaluation counts. This is consistent with
adaptive error control making the step-cap change ineffective here; it does
not supply an independent step-size refinement or a new independent history.
Their maximum recorded online/reference discrepancy is **8.48769e-7**,
below the separate 0.001 limit. Reconstructed native-knot ligand-budget
residuals are below 1e-8. The registered complete event/sample audit remains
pending; this partial review does not replace it.

For both new references, all 161 saved observation classifications match
the corresponding refined GPU trajectory at all three registered thresholds:

- Final profiles: **16 N-high, 16 G-high, zero intermediate** cells.
- Primary-threshold coexistence begins at **t=18.15**, with its persistence
  criterion confirmed at **t=19.20**. The loose/strict onset times remain
  t=17.70/18.60.
- Final SD(log N) is **2.8152742313**.
- All 31 mothers remain intermediate at division under all three thresholds.
  There are **zero eligible inheritance observations**, not zero inheritance.

Thus the partial numerical evidence is encouraging and preserves the
previous outcome-level readouts. It does not yet qualify the full reference
confirmation. This is one fresh history, 1201, with mechanical feedback off.
The profiles resolve after the last division near t=15.35; their appearance
does not establish inheritance during pattern formation, autonomous identity,
or a polarity effect. The separate GPU cell-specific trajectory discrepancy
and seven transient classification disagreements remain unresolved. Both
earlier failed studies retain their original status.

## Next action

Preserve the two completed BDF results and archive the two incomplete Radau
folders and stale execution status. Rerun only the missing Radau integrations
from their prescribed initial state, with the same equations, tolerances,
maximum steps, native geometry and acceptance limits. Then collect all 28
comparisons and execute the registered independent saved-array audit. No GPU
rerun or new cohort branch is needed. If the completed confirmation fails,
retain the fixed stop rule: diagnose integration across individual geometry
intervals instead of automatically tightening tolerances again.
