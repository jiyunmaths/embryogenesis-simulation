# Research priorities

Determine which aspects of chemical differentiation, shape organization and
inheritance follow from an activator–inhibitor system coupled to deformable
cells. Treat these as separate outcomes. Chemical bistability in a small tissue
is an established model behavior, not the project's final objective.

Historical implementation/status narration is frozen in the
[lab notebook archive](lab_notebook/2026-10-26-historical-implementation-plan.md).
Run dates and progress belong in the [notebook](lab_notebook.md); this plan
contains decisions and next experiments.

## Ordered tests

1. **Kinetics robustness: the first decision is resolved.** The
   [accepted CPU screen](kinetics_robustness_assessment.md) finds finite low-branch
   folds with positive basal production. Stronger-coupling coexistence survives
   over part of the tested range; arbitrary weak-supply retention is specific to
   the zero-basal model. Saturation also changes which contexts are bistable.
   Do not expand another target-only memory grid; the full network is now checked.
2. **Theory and existing-data predictors: bounded analyses complete.** The [full-network continuation
   study](network_continuation_assessment.md) resolves two bounded slices:
   positive basal production and global withdrawal at rho=0.001. It finds finite
   tracked-branch folds, plus confirmed alternative patterns after some branch
   losses. The [finite-network argument](network_weak_coupling.md) resolves the
   limiting positive steady-state question. Do not expand the memory grid or
   claim that all attractors/basins have been mapped.

   The [early-predictor analysis](cell_role_predictors_assessment.md) uses t=18
   attributes and leaves entire histories out. A scaled initial-chemistry/contact-
   graph forecast predicts later relative roles; individual geometric/polarity
   attributes have near-zero held-out amplitude R². No attribute consistently
   improves the initial-chemistry regression in all three histories. Sisters
   tend to develop opposite roles, but compensating division noise and shared
   context are confounded. These are exploratory associations, not causal
   selection or a biological identity rule. Do not expand the predictor grid.
3. **Transport sensitivity: the bounded comparison is complete.** The [accepted frozen screen](contact_law_comparison_assessment.md)
   compares area/distance exchange with membrane-limited g=P A using one fixed
   initial trace calibration. Early formation and mature inherited retention
   survive in all three histories. Mature initiation increases from 2/12 to
   7/12 nested contexts; history 1103 polarity/full regain growing modes. The
   all-history loss of those modes is therefore specific to the current law.

   The [accepted moving comparison](moving_contact_law_assessment.md) tests
   history 1103 polarity with both laws and matched near-uniform/inherited
   starts for 240 elapsed units. All eight paths and four same-start timestep
   pairs pass. Both laws retain inherited patterns and both moving probes fail
   to form. Membrane transport loses its last growing mode at elapsed 40.5,
   before frozen onset at 137.5. The initiation/maintenance distinction survives
   this constitutive change in one selected history; passive, polarity and
   dilution effects remain confounded. Axis ratios decrease by only about 1%.
   The calibration and separate polarity graph are fixed; no default changes.
   Full development under membrane exchange and general area accuracy remain
   untested. Carry this limitation into later cohort work; do not expand this
   mature-state persistence comparison before addressing shape and inheritance.
4. **Next: moving mechanics and shape.** The
   [completed local mechanical-response screen](mechanics_shape_screen_assessment.md)
   passes all 288 evaluations on three mature feedback-off histories at both
   source clocks. Adhesion increases contact-weight I in all three; tension
   also increases I but gives large initial volume responses and mixed shape
   effects. The selected modest-volume candidate is c_gamma=0, c_A=0.9,
   chi=0.35: both I and axis-ratio rates increase beyond passive relaxation in
   all three histories. These are initial tendencies, not persistent sorting
   or new axes. The [registered bounded moving test](moving_mechanics.md) uses
   passive, adhesion-only and polarity-only controls, retained chemistry,
   a six-unit physical-integrity screen and full-window timestep comparisons
   before extension to sixty units. The constant-adhesion optimized backend
   cannot run this intervention unchanged. A separately named adapter retains
   its spatial kernels with the existing general PyTorch attraction matrix;
   actual-state CPU/original-GPU prefixes and paired windows gate its use.
   No qualified cheap mechanics surrogate currently exists; a surrogate must
   still be separately qualified before a large sweep.
   Check constitutive positivity, volume error, boundary clearance
   and physical integrity before interpreting strong couplings. Measure Moran's
   I against label-permutation controls, axis ratio and orientation persistence,
   plus matched feedback-off controls. A positive I indicates spatial clustering;
   tracking neighbor exchanges is needed to distinguish sorting from chemical
   relabeling. Stop or report a null region if no extra axis/sorting is found.
5. **Inheritance through 16 -> 32 -> 64 cells.** Resume divisions after a pattern
   forms. Track daughters relative to their mothers, unrelated matched cells and
   changing neighborhood. Distinguish passive chemical partition at birth from
   recovery and persistence after a declared post-division interval. Use local
   per-cell fields or a cheaper mechanics representation, then audit selected
   trajectories against the 120-cubed implementation where feasible. The current
   compensating daughter-noise rule already favors sister differences before
   patterning; separate partition-noise effects from neighborhood effects and
   inherited patterned states with matched controls.
6. **A larger cohort.** Use the qualified surrogate for 30–50 independent fresh
   histories with matched controls; reserve the 120-cubed solver for a prespecified
   subset including difficult/failed cases. Report history-level rates, effect
   sizes and intervals, surrogate disagreement and censoring. More branches,
   cells or source clocks do not increase the number of histories.

## Working rules

- Use the parameterized [frozen assay framework](../embryo/frozen_assays.py) for
  new CPU assays; extend it for full-network continuation instead of creating a
  new solver module for each experiment. Historical pinned modules remain
  reproducible; migration/deprecation proceeds after equivalence checks.
- Use the qualified optimized GPU backend for selected moving audits. New
  simulation data go under
  `/mnt/data4/Documents/Python/embryogenesis-simulation/output`.
- State expected discriminating outcomes, numeric gates and stopping rules
  before each run. Prefer inexpensive theory/data checks before long runs.
  Do not launch another memory refinement unless it changes one of the decisions
  above. Reuse validated small inputs instead of repeatedly rehashing unrelated
  large archives; pin the exact inputs actually consumed.
- Lead the README with fresh-origin evidence, about five core claims and open
  failures. The historical no-carry ledger remains visibly separate. Manuscript
  updates should follow accepted results and distinguish conditional behavior
  from autonomous identity, lineage inheritance and biological validation.
