# Finite extracellular signaling: assessment

**Some early population regulation survives explicit conservative signaling and slower response times, but it is conditional on transport and preparation.** This is a result on three reused frozen geometries, not new embryos or an established identity mechanism.

The study has **partial scoped numerical acceptance**: 579/580 population pairs pass; one trajectory comparison remains excluded. All formation, autocrine and matched-sham numerical comparisons pass. Stage eligibility and scientific interpretation are separate from numerical agreement.

[Prospective protocol](extracellular_regulation.md) · [Machine-readable assessment](extracellular_regulation_assessment.json) · [Separate saved-data audit](../archive/study-reviews/2026-10-28-extracellular-regulation/review.json)

## What changed

The N/G regulatory equations, observation thresholds and intervention rules are retained. The signal now occupies finite extracellular compartments with production, decay and conservative exchange. The exchange operator is volume weighted. Two fixed transport ranges and four regulator/signal timescale pairs are tested. The stationary signal kernel is unchanged by the timing perturbations. The live GPU model is unchanged.

## Broader transport: recovery by history

Each entry is **improved / numerically qualified selective interventions**, followed by the number of improvements supported at **all three threshold choices** in parentheses. Improvement combines restoration and partial improvement relative to the matched-sham counterfactual. Denominators include scientifically unresolved primary outcomes; the one numerical exclusion is removed. These are nested interventions, not independent embryos or recovery probabilities.

### Early

| History | Fast G, fast F | Slow G | Slow F | Both slow |
| --- | --- | --- | --- | --- |
| 1101 | 6/14 (4) | 4/9 (3) † | 5/10 (4) | 6/14 (5) |
| 1102 | 5/10 (5) | 8/10 (8) | 4/10 (4) | 10/10 (10) |
| 1103 | 5/10 (5) | 5/10 (5) | 6/10 (6) | 7/10 (7) |

### Mature

| History | Fast G, fast F | Slow G | Slow F | Both slow |
| --- | --- | --- | --- | --- |
| 1101 | 4/16 (1) | 4/16 (1) | 4/16 (1) | 4/16 (1) |
| 1102 | 0/16 (0) | 0/16 (0) | 0/16 (0) | 0/16 (0) |
| 1103 | 2/16 (2) | 2/16 (2) | 2/16 (2) | 2/16 (2) |

† History 1101, slow-G early removal of cells [18,21], is excluded: maximum source-clock log discrepancy **0.018264 > 0.01**, despite agreeing final labels and primary outcome. No gate was relaxed and no horizon extended.

Some early improvement survives every timing setting in every history, including the stricter and looser expression thresholds. The original fast-response assumption is therefore unnecessary for this bounded qualitative observation. Recovery counts still change with timing. Stage times and eligible cell pairs also change under the registered selection rule, so these panels are not identical-cell intervention comparisons.

Early recovery is not exclusively mediated by progenitor-like cells: some successful cases also change already classified original cells. Added cells do not change their sham-predicted roles in the improved selective cases. With broader transport, mature recovery occurs after selected G-high removals in histories 1101 and 1103, and is absent among the tested selective interventions in history 1102. Only one of the four primary mature improvements in history 1101 survives all threshold choices; both in history 1103 do. A general claim that regulation disappears after maturation is unsupported.

## Weaker transport and unresolved profiles

All 24 preparations have positive uniform-state growth modes and develop heterogeneous expression over the fixed 120-unit window (final SD(log N) 1.776–3.070). Zero-exchange controls finish with all sixteen cells intermediate. Heterogeneity does not guarantee binary resolution or a usable mature assay.

Eleven of twelve weaker-transport families are ineligible for the population comparison under the fixed stage/reference requirements: they lack a qualifying early window, retain intermediate sham profiles, or fail the mature endpoint requirements. These are not failures to form chemical differences. The exception is history 1103 with slow signal and fast regulator. Its eligible early and mature panels show no qualifying selective improvement, with 5/10 and 9/16 primary outcomes unresolved, respectively.

Across the 580 fine-clock population cases (including shams and mixed interventions), **42 primary outcomes are unresolved**: 41 end in stable stationary states with intermediate profiles, and one is also nonstationary. Thus most unresolved classifications reflect the two-profile observational definition, not slow numerical convergence. **94/580 cases change outcome classification** under the alternate threshold choices. These cases must not be forced into two identities. The tables retain primary results and expose threshold-robust improvements separately.

## Verification and scope

Forty targeted tests pass. The six-worker run took 203.5 seconds and saved 217.8 MB on data4: 1,160 population paths, formation/autocrine and matched-sham references, and 2,544 solver integrations. The separate audit checks all 1,324 saved path files, protocol/source hashes, initial states, generalized spectra, both endpoint Jacobians, conservative balances, compartment surgery, deterministic pair selection and sham-derived outcomes. It does not import the simulation model.

Maximum solver log discrepancy is 2.15e-06 (limit 1e-5); maximum source-clock discrepancy is 0.018264 (limit 0.01; excluded case above). Maximum intervention amount-accounting discrepancy is 4.67e-15. Twenty-three of 24 families pass every numerical gate. Raw execution status remains `completed_pending_review`; this separate assessment records the partial acceptance.

These extracellular compartments still follow the cell-contact graph. Their capacities, secretion rates and exchange coefficients are not fitted to embryo measurements. Removal deletes the assigned extracellular fluid together with the cell; addition imports a compartment and its ligand. Changing that physical convention could change recovery. Conservative exchange does not establish extracellular spatial accuracy, autonomous memory, lineage commitment, inheritance or shape organization.

## Decision

Retain the conditional early-regulation result and the mature exceptions. Do not add this circuit to the moving 3D model yet or expand another long memory grid. A bounded next control should remove cells while retaining the extracellular space and residual ligand, with dead-cell production disabled. Score continuous expression and response distributions alongside the registered labels, using existing trajectories first. This separates a physical removal assumption from the apparent inability of some states to fit two profile categories.

Protocol SHA256: `43e00f4544b4cf482c8775b46ea00255342788b98da94e7ecca797a4e13eca02`.
Summary SHA256: `cef9358667988bf1bea31dd242352abdea8b8f830820328d960621fb617a21a1`.
