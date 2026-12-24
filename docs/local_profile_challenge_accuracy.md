# Numerical confirmation of the localized instruction challenge

The [original registered assay](local_profile_challenge.md) completed all 480
cases but failed its unchanged path-agreement gate. BDF and Radau differ by
at most 2.2278734423e-6 in normalized G/N/R/E/F, above the 1e-6 limit. The
independent reader reproduces this sole numerical failure. Every saved
accepted and sampled state is finite; all window and categorical comparisons
pass. The failed run and its complete 519-file inventory remain immutable.

The discrepancy occurs in both inherited source clocks of preparation 18,
under the maintained high cue. The largest difference is G in unchallenged
cell 0 at elapsed 119; the directly instructed target is cell 1. It concerns
a delayed network transition rather than direct target selection. The three
SciPy BDF internal warnings remain in the original log; their exact case-linked
cause has not been demonstrated.

The [new registration](local_profile_challenge_accuracy_protocol.json) fixes
one complete 480-case numerical confirmation. It uses the exact same source
arrays, initial augmented states, targets, five arms, two source clocks, doses,
150-unit horizon, observation windows and physical equations. Both solvers
now use rtol=1e-11 and atol=1e-13, versus 1e-9 and 1e-11 originally. **No
acceptance limit changes.** The normalized path and window limits remain
1e-6, and every categorical decision must agree between solvers within each
source clock. No preparation or successful path is selected for replacement.

The new reader reconstructs the complete numerical and scientific report,
compares all refined paths and window/category/response results with the
original, and retains inherited-source sensitivity separately. Original and
refined trajectories are numerical repeats of the same 24 reused chemical
preparations, not additional samples. The original remains failed even if the
confirmation passes. No dose, target, horizon, kinetic or cohort expansion
follows this battery, and another failed confirmation is reported as such.

Any eventual restoration claim still requires an effective opposing switch,
stable matched sham and recovery at both later windows from both source
clocks. Recovery with an intact communicating neighborhood would not establish
autonomous identity or a biological lineage. The earlier global assay used
different 16-cell shared-pool endpoints and is not a matched localization
control for this 32-cell local-ring assay.
