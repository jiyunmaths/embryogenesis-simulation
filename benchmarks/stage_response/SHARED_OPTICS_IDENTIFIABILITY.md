# Does shared calibration reduce synthetic forecast ambiguity?

## Registered question and scope

Test the next question from the [single-trace study](SYNTHETIC_IDENTIFIABILITY_RESULTS.md):
can joint observations of several cells constrain a common fluorescence
calibration sufficiently to narrow the found set of compatible futures?
Keep the same fixed N/G/F circuit, full evolving ligand, self reception,
instantaneous affine reporters and prehistory-only inference. No experimental
arrays, cohort labels, production-model edits or GPU simulations.

This tests information sharing, not new chemical interactions. Cells evolve
independently with W=I. A common unknown physical clock is present in **both**
optical conditions, so the matched comparison changes optical sharing only.
State initialization remains unknown separately for every cell. Future daughter
concentrations continue without a division jump as in the preceding test.

## Panel and controls

Sixteen cases: four/eight cells, heterogeneous/repeated-identical trajectories,
hourly aligned/offset schedules, and shared/unshared optics. The eight-cell
heterogeneous set retains the four original cells and adds four declared
different states. Repeated controls use identical copies of one trajectory;
they are not independent biological replicates and contain no independent noise.

All initial states are specified at -2 h. Aligned predata are at -2,-1,0;
offset predata at -1.75,-0.75. Forecasts are evaluated at +0.5,+1,+1.5,+2.
Use the same synthetic clock, gains and backgrounds as the prior transient test.
Heterogeneous initial N, G and F vary; this does not prescribe fate identities.

| Cells | Prepoints/reporter | Observations | Shared unknowns | Unshared unknowns |
| --- | ---: | ---: | ---: | ---: |
| 4 | 2 | 16 | 17 | 29 |
| 4 | 3 | 24 | 17 | 29 |
| 8 | 2 | 32 | 29 | 57 |
| 8 | 3 | 48 | 29 | 57 |

Shared unknown count is 3n+5 (initial states, common clock, two gains/backgrounds).
Unshared count is 7n+1 (same states/clock, cell-specific optical coefficients).
Enough observations alone does not establish global or practical identifiability.

Fixed state/clock/gain bounds match the preceding broad ranges. Background caps
are fixed at 60/20 intensity units for N/G across *all* cases, cell counts and
both optical conditions. These are arbitrary synthetic bounds, not estimates.
They ensure that optics sharing changes equality constraints rather than the
physical coefficient domain. Compare first-four-cell forecast envelopes as
well as whole-group envelopes when adding cells.

## Parameterization and search

Optimize log initial states, clock and gains. Scale background coordinates by
the pooled median prebaseline of each reporter; divide each residual by its own
fixed cell/reporter prebaseline. This is an invertible fixed row scaling, not
future normalization. Use analytic state sensitivities and the autonomous
clock derivative. Save local singular values/ranks at 1e-8 and 1e-6.

Each model has an explicitly labeled oracle plus six fixed multistarts: two
weak-direction perturbations and four truth-centered random starts. This is an
optimistic synthetic search, not blinded inference. State counts and seeds are
not developmental histories. Keep fixed solver/optimizer budgets and report
termination separately from feasibility.

To explore compatible sets beyond zero-residual minima, probe the four weakest
oracle sensitivity directions in both signs. For each declared pre-residual
budget (1e-6 and 1%), halve a fixed unit step up to twenty times, accepting the
first in-bounds candidate satisfying the *complete joint predata* budget. No
future value enters proposal selection or backtracking. These local probes
also use oracle information and do not exhaust the compatible set.

Finish the shared search first, then embed all its physical candidates into the
unshared model. Map its oracle to the unshared oracle and record the mapping;
other embeddings preserve states, clock, gains/backgrounds exactly. Thus the
searched unshared candidate set includes the shared candidates. This prevents
different random searches from falsely making the shared envelope wider.
Unshared searches also retain their own fixed multistarts and local probes.

Write/hash all sixteen fit ledgers and a fit-freeze manifest before future
calculation. Forecast every saved candidate after this boundary. Preserve all
attempted optimizer outcomes; classify feasibility using maximum normalized
pre-residual, not solver termination or future truth error.

## Outcomes and interpretation rules

For each residual budget, report found candidate counts, min/max prediction
envelopes and maximum pairwise difference divided by the cell/reporter baseline.
Report whole-group and first-four-cell widths, witness IDs and whether width
exceeds 1%. Compare shared/unshared widths within the same group and the first
four cells across counts. These are bounded-search widths, not confidence
intervals or measured prediction error. The 1% budget is illustrative; no
experimental noise distribution is inferred.

An admitted pair separated by >1% demonstrates conditional forecast ambiguity.
No admitted pair is a search negative, not uniqueness proof. Shared constraints
mathematically nest within unshared constraints; a narrower found envelope
supports their usefulness but is not a global bound on uncertainty reduction.
Report nullity and singular values separately from forecast agreement.

For identical trajectories, repeat structure predicts local shared ranks
3n+1 with two points and 3n+3 with three points (assuming full initial-state
block rank). This leaves four/two null directions regardless of n. Test this
analytic control, with cutoff dependence reported, rather than claiming that
repeated noiseless copies create new dynamical diversity.

## Verification and stopping rule

Before execution, pin config, this protocol, code, tests, independent reviewer
and the accepted previous result/review. Test analytic Jacobians, common-clock
and shared-optics constraints, exact embeddings, bounds, prehistory isolation,
repeated-control rank and an oracle-only end-to-end case. Separate scalar-Radau
equations reconstruct every oracle and all candidates within the 1% budget.
Require state and normalized observation discrepancies <=1e-7, as previously.
Rebuild all compatible sets/envelopes, embedding identities and paired bounds;
verify the fit-freeze hashes and all source/artifact pins.

Complete the panel once; do not expand starts, bounds, windows or thresholds
after seeing effects. Report positive witnesses, bounded negative searches and
failed numerical checks separately. Do not infer population rates, actual
embryo identifiability, physically correct reception or missing ICM eligibility
from these synthetic cases. No empirical fit or held-out evaluation follows
automatically. The decision is whether shared calibration is worth incorporating
into a subsequent experimental initialization protocol and what ambiguity remains.
