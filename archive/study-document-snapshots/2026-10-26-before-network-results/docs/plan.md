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
   Do not expand another target-only memory grid; proceed to the full network.
2. **Full-network theory and existing-data analysis.** Continue steady states
   of the full 32-variable chemistry system on the frozen 16-cell graphs,
   using uniform, inherited-pattern and exchanged-pattern seeds. Follow stable
   and unstable branches with pseudo-arclength continuation, track the full
   Jacobian, and locate folds/Hopf candidates. Validate selected branches by
   integration. Recompute the homogeneous equilibrium and dispersion relation
   for each kinetic law; (1,1) is not the modified model's uniform equilibrium.
   Target-only held-neighbor roots do not substitute for this.
   Distinguish attractor loss from rate-dependent basin escape; continuation
   alone does not determine basins or response amplitudes.

   In parallel within this scientific stage, analyze what selects high cells
   using existing data: weighted/unweighted degree, relevant Laplacian-mode
   loadings, exposure, volume, sisters and polarity. Use predictors measured
   before classification/onset where available. Standardize eigenvector signs
   or use invariant subspace loadings for near-degenerate modes. Compare simple
   prespecified models, leave one history out, and cluster uncertainty by
   history; three histories support exploratory associations, not population
   inference. Avoid fitting seven predictors to 48 cells as independent samples.
3. **Transport interpretation before expensive new runs.** Compare the current
   area/distance surrogate with membrane-limited conductance g=P A. Declare
   units, estimate contact area consistently, and match a reference transport
   timescale rather than silently changing transport strength. Repeat frozen
   spectra/formation screens and a small moving audit. Neither choice repairs
   unvalidated curved-interface area estimates by definition.
4. **Mechanics and shape.** Sweep activity-dependent adhesion c_A, tension c_gamma
   and polarity-tension contrast chi, first on a cheap qualified mechanics
   surrogate. Check constitutive positivity, volume error, boundary clearance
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
   trajectories against the 120-cubed implementation where feasible.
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
