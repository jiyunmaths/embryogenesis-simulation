# Settling after the matched ERK depletion experiment

November 22, 2026. Follow-up specified after the 600-unit results and before extending the paths. The primary comparison is variable ERK sensitivity versus the uniform gain matched to the surviving cells' mean.

## Which trajectories to extend

Use the three preparations containing exceptions in the parent study: original starts at spread index 1, histories 2 and 8, and the adapted start at spread index 0, history 23. Extend **every feasible branch** of these preparations to the same time. This includes both two-cell removals, variable and uniform gains, the gain-one comparator and each matching intact sham. History 2 had zero GATA6-high cells to deplete. It contributes a NANOG depletion and its controls but is ineligible for a two-way outcome. There are 26 physical paths in total.

Continue BDF from the entire saved time-600 state, including accumulated ligand production and loss. Independently replay all 26 paths with Radau from the original operation and continue from their own time-600 endpoints. Keep original states, indices, gain assignments, equations, solver settings and five-unit sample spacing. Pin the selected parent files, the score and the per-preparation rows.

## When to stop

Advance all physical paths in common 200-unit blocks from time 600. At each block endpoint, inspect all 21 samples of the final 100 units. Each solver and path must satisfy three conditions:

- Every cell retains its marker class throughout the window.
- The maximum absolute physical rate, normalized by the parent model's variable scales, is at most 10⁻⁶ at **every** sampled time in the window.
- The peak-to-peak change of each physical variable over the window is at most 10⁻⁶ of its scale. Production and loss integrals enter the budget and are excluded from the settling measure.

Stop after two consecutive blocks pass for the entire panel. These checks use only numerical settling, without looking at which arm has the larger response. Check finite states, normalized physical-bound slack and relative cumulative/individual-block ligand-budget residuals (limits 10⁻⁹). Require normalized BDF–Radau disagreement at most 10⁻⁶ and identical endpoint classes. Use the parent solver-comparison scales for agreement. Report the first passing checkpoint for each flagged path as well as the common stopping time. This is a finite-window test of numerical settling.

## How to score

Reuse the registered marker, sham-adjusted replenishment and gap-closure rules. Keep the initial marker tags, removed cell IDs, initial displacement, sham matching, eligibility and original 24 history IDs. Recompute the treated and sham endpoints together for all three preparations. Compare every affected row and every marker class with its time-600 counterpart. Verify that the time-600 reconstruction reproduces the original analysis before substituting the new rows.

Report the affected preparations' outcomes and the updated cohort estimates. The cohort combines the newly settled rows with the other preparations at their already screened time-600 endpoints. Preserve the original 600-unit results in their own record. Report both the original-share gap and the gap to the final intact sham, and calculate median variable-minus-uniform differences within preparations using the original history-cluster resampling. The follow-up adds observation time to existing preparations.
