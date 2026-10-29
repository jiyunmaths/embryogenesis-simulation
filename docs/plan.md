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
4. **Moving mechanics: the selected candidate gives a bounded negative outcome.**
   The [completed moving comparison](moving_mechanics_assessment.md) accepts
   all 24 paths and twelve full-window timestep pairs in three mature histories.
   The candidate c_gamma=0, c_A=0.9, chi=0.35 and its adhesion/polarity controls
   change contact weights while retaining chemical heterogeneity. None passes
   the sorting or additional-shape screen over sixty units. The one lost
   contact in history 1103 combined is timestep-reproducible, with no gained
   contact. The favorable [local response](mechanics_shape_screen_assessment.md)
   therefore did not establish finite-window sorting or a new tissue axis.
   Record this tested parameter point; do not automatically extend the horizon
   or sweep stronger couplings. Other parameters and intervention during
   development remain open. The general-adhesion GPU adapter has scoped mature
   acceptance and rejects division. No qualified cheap mechanics surrogate
   currently exists; one is still needed before a large sweep or cohort.
5. **Inheritance through 16 -> 32 -> 64 cells.** The registered
   [16-to-32 pilot](inheritance_pilot_assessment.md) finds persistent contrast
   with partial, threshold-dependent maternal-role retention in one existing
   feedback-off history. Its controls include
   no-division, zero-partition-noise and standard-partition-noise controls,
   paired timesteps and frozen post-cleavage geometry. Generality across histories,
   kinetics and ongoing division during formation remains open; this result
   does not establish autonomous identity. Execution status belongs
   in the [lab notebook](lab_notebook.md). Resume divisions after a pattern
   forms. Track daughters relative to their mothers, unrelated matched cells and
   changing neighborhood. Distinguish passive chemical partition at birth from
   recovery and persistence after a declared post-division interval. Retain the
   full 120-cubed fields for this bounded pilot; local per-cell fields or a
   cheaper mechanics representation still require qualification before scaling
   to 64 cells and a larger cohort. The current
   compensating daughter-noise rule already favors sister differences before
   patterning; separate partition-noise effects from neighborhood effects and
   inherited patterned states with matched controls.
6. **Population regulation and a biological identity comparator.** The
   [completed frozen composition assay](population_regulation_assessment.md)
   finds no compensation after the selected high/low cell removals in any of
   three mature histories, at either rho=0 or rho=0.01. Particular high-cell
   additions restore composition only in history 1101; chemical contrast
   persists throughout. Persistence therefore does not establish regulation
   of population composition. Keep the explicit graph-attachment convention
   and absence of progenitors visible. The first
   [intracellular regulatory comparator](regulatory_comparator_assessment.md)
   is now complete with partial scoped acceptance: global reception gives
   some early compensation in all three histories and none after maturation;
   contact reception gives uneven recovery, including mature switching.
   Opposing signal challenges reverse all N-high profiles. One source-clock
   comparison is excluded, one endpoint is scientifically unsettled, and no
   irreversible biological identity is established. The
   [finite extracellular comparison](extracellular_regulation_assessment.md)
   now retains some early compensation in all three histories with broader
   conservative transport, including slower response times. Mature recovery
   persists in selected cases in two histories; intermediate profiles and
   threshold sensitivity limit binary composition claims. Eleven of twelve
   weaker-transport preparations fail the stage/reference requirements rather
   than failing to form chemical differences. One trajectory comparison is
   excluded; no tolerance or horizon was changed. The completed
   [retained-space control](retained_space_assessment.md) now shows that the
   broader-transport mature recovery depends on deleting extracellular space
   along with cells. Retention removes that recovery; some early recovery
   persists, with timing/history dependence. Continuous profile measurements
   reveal responses hidden by unchanged counts. Residual ligand selects
   different locally stable endpoints in eight selected early contexts, nested
   in two histories. All new comparisons pass; the parent exclusion remains.
   The [completed mechanism controls](extracellular_mechanism_assessment.md)
   separate those effects in the mature fast-response setting: removing vacant
   decay restores four selective recoveries in history 1101; preserving indirect
   routes alone removes two in history 1103. History 1102 gains a categorical
   restoration where deletion already gave continuous but unresolved recovery.
   All 72 new pairs pass. Zero-decay full and reduced networks reach identical
   occupied-cell endpoints in all 36 contexts, despite different transients.
   The [split-clearance extension](extracellular_clearance.md) now separates
   bulk degradation from per-cell uptake. It proves that intact frozen dynamics
   cannot identify the split under the matched reference parameterization.
   All 108 [intermediate-mixture comparisons](clearance_split_assessment.md)
   pass: only two categorical restorations and three continuous improvements
   remain across the new nested cases. No physiological fraction is fitted.
   The [amount kernel qualification](extracellular_amount_assessment.md) now
   passes frozen recovery, closed exchange, conservative remapping/division,
   cell-associated secretion/uptake inheritance and second-order coupling under
   prescribed geometry. These are numerical reference problems, not validation
   of extracellular geometry or new developmental evidence.
   The [bounded recorded-geometry replay](extracellular_geometry_replay_assessment.md)
   now preserves those budgets through history 1101's 16-to-32 schedule, and
   its division-only controls reproduce frozen chemistry. It remains failed
   as a whole: both patterned-start midpoint paths miss the finest timestep
   target, and both starting states are sensitive to 0.3-versus-0.6 snapshot
   spacing. Original mechanics-clock agreement does not resolve this.
   The [completed event-resolved refinement](extracellular_geometry_refinement_assessment.md)
   now passes its registered screens: both GPU paths reproduce exactly,
   0.075/0.15 sampling comparisons pass with measured event graphs retained,
   and the finest 0.0046875 chemistry-geometry step passes. The independent
   concentration and budget audit also passes. All 32 patterned-start daughters
   retain their initial maternal profile class over twelve units; near-uniform
   starts develop contrasting profiles. This remains one reused history with
   prescribed geometry, not a regulatory developmental trajectory from a zygote.
   The original failed study remains failed, and the coarser 0.15/0.3 sampling
   differences still exceed 0.01. The [registered online integration test](online_regulation.md)
   has [completed with a reference-consistency failure](online_regulation_review.md).
   Both patterned starts pass; both near-uniform starts exceed the independent
   Radau–BDF limit despite passing online timestep and conservation checks.
   Exact source mechanics reproduction passes. The separate
   [native-boundary reference check](online_reference_check_review.md) also
   remains failed: both near-uniform original-tolerance BDF comparisons and
   their tolerance refinements exceed 1e-5. Tighter solver pairs pass, and
   Radau changes by less than 7e-10. The subsequent
   [independent amount reference](online_amount_reference_review.md) passes all
   eight cases, both solvers, both tolerances and the separate concentration
   comparisons. This accepts the bounded online division window under the new
   reference method; prior failed audits stay failed. A division-map execution
   recovery preserves the original attempt and requires exact map matching.
   The [completed regulatory-mechanics comparison](regulatory_mechanics_review.md)
   accepts all twelve paths and six timestep pairs in this same division window.
   Continuous N-dependent tension/adhesion changes contact organization, including
   after sister contacts are excluded, but leaves endpoint profile assignments
   unchanged. Near-uniform starts yield 16/16 profiles; patterned starts retain
   all 32 maternal profiles. Family Moran I remains negative and all branches
   become less elongated. Polarity reduces endpoint conductance by about 7%
   without preventing formation. This is one reused history and a declared
   material law, not biological identity or established tissue sorting.
   Next, complete the [regulatory checkpoint qualification](regulatory_checkpoint.md),
   then register the [draft post-division response/common-context comparison](daughter_response_draft.md)
   with matched no-division controls. Separate copied birth concentrations from
   retained behavior. Do not
   automatically lengthen the horizon or sweep stronger couplings. Fresh-zygote
   regulatory development and independent histories remain open.
   Keep clearance uncertainty and continuous measurements explicit; numerical
   refinement alone cannot validate physical extracellular routes.
   These mature results do not qualify early or slower-response interventions;
   do not expand another long memory grid.
7. **A larger cohort.** Use the qualified surrogate for 30–50 independent fresh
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
