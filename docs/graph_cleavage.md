# One conservative 16-to-32 graph cleavage

## Question fixed before execution

The [crossed transfer](ligand_state_transfer_assessment.md) established that
the inherited intracellular block determines retention across the two initial
ligand conditions tested. This pilot asks whether the retained profile survives
one cleavage, and whether preserved ligand context can reconstruct a profile
when intracellular contrast is erased. The [protocol](graph_cleavage_protocol.json)
fixes the mapping, graph laws, timing, limits and bounded budget before outcomes.

This is a cleavage-only **growing compartment graph**, not 3D development or
net tissue growth. Take each variant's own accepted local time-100 endpoint
with both intracellular and ligand donors from the shared-cue history. All
source cells already have resolved opposing profiles. Both cue orientations
are included; no new prefix or fresh zygote is simulated. No mechanics or
production GPU backend changes are required for this small CPU experiment.

## Division and transport controls

One synchronous division maps mother i to adjacent daughters 2i and 2i+1:

$$
V_{i,0}=V_{i,1}=\frac{V_i}{2},\qquad
q_{i,0}=q_{i,1}=\frac{q_i}{2},\qquad
x_{i,0}=x_{i,1}=x_i,
$$

where q is ligand amount, V is effective pool capacity, and x=(G,N,R,E) contains
dimensionless activities. Hence F=q/V remains continuous. Total capacity stays
16 and total ligand is unchanged. Cumulative secretion/loss budgets are copied
unchanged from the source and checked against its original time-zero amount
16 times 0.066. Secretion scales with capacity in the existing full-ligand law.
There is no growth between events and therefore no additional dilution term.

| Branch | Count / capacity | Transport and initial activity |
|---|---|---|
| Undivided | 16 / 1 each | Original ring, edge g=0.0825; native state |
| Exact lift | 32 / 0.5 each | Every parent edge becomes four daughter edges g/4; sister edge 2g; copied activity |
| Ring, inherited | 32 / 0.5 each | Ordered ring, edge 2g; copied activity |
| Ring, erased | 32 / 0.5 each | Same ring; all G/N/R/E replaced by capacity-weighted population mean, ligand inherited |

In the exact lift, identical sisters follow the parent's chemistry and
transport exactly. This provides a test of state partitioning, capacity-scaled
production and integration independently of physical contact rearrangement.
Its all-to-all daughter contacts between adjacent families are an algebraic
control, not a prediction about real cleavage geometry.

The new ring uses a declared one-dimensional finite-volume law: length equals
capacity, cross-section is one, and edge conductance is D divided by center
distance. Halving length doubles g. This avoids keeping an arbitrary unchanged
exchange coefficient while refining compartments. It does **not** establish
that a ring is an embryo or that this is the correct membrane/medium law.

Record the spectrum of the positive operator M^-1 K, with M=diag(V). The
mother-alternating motif has eigenvalue 0.33 in the parent and exact lift but
0.66 in the new ring. Even this consistent finite-volume law changes the
near-Nyquist motif substantially: it was not spatially resolved on 16 cells.
Consequently, a ring result tests cleavage plus a declared transport remapping;
it cannot alone establish resolution-independent biological inheritance.

## Inheritance versus context reconstruction

Activity copying is an imposed initial condition. The experiment tests its
subsequent persistence, not spontaneous creation of daughter identities.
The erased branch keeps the same capacities, ligand and budgets as the inherited
ring branch but removes intracellular differences. The uniform replacement
preserves capacity-weighted activity totals. Those totals are bookkeeping
surrogates, not measured protein or RNA amounts; ERK is an activity fraction.

Continue all branches from absolute time 100 to 190, with equal reception and
full dynamic ligand. Assess time 170–190 using the previous contrast rule:
both box-normalized G/N ranges above 0.001 and negative centered covariance
at every observation. For inherited branches, require both family-level
alternating projections to keep their source signs to claim retention. Report
resolved reversals separately. Families are capacity-weighted daughter averages.

Erased cells have no inherited intracellular split to retain. A later split
is therefore reconstruction, classified as donor-aligned, donor-reversed or
other, or no resolved reconstruction. Preserved ligand is a continuing input,
so this is a context control, not a test of memory in isolated cells. Report
continuous ranges, family projections, sister differences and ligand contrast.
Symmetric sisters remaining identical is expected here, not independent evidence
of lineage-specific inheritance.

## Qualification and execution

Manufactured tests cover amounts/capacities, unchanged F and budgets,
capacity-weighted activity totals, exact lifted RHS/Jacobian projection,
independent hybrid RHS/Jacobians, conservative exchange, uniform fixtures and
the parent/refined spectra. Then run **32 continuations**: four branches ×
two orientations × four Radau/BDF variants on two single-thread CPU workers.
Use maximum step and observation spacing 0.25, with 361 observations per branch
and accepted internal states retained. Preserve source arrays and model files.

Require physical bounds, full-history ligand balance, exact initial mapping,
path/log agreement across variants, rotation, sister symmetry and agreement
between exact-lift family trajectories/budgets and the undivided control.
The lift is an algebraically required check; the inherited-ring outcome is
not forced to match the parent. An independent saved-array reader reconstructs
gates and outcomes without new integration or assay-analysis imports.

This is one engineered patterned preparation, not an embryo cohort or an
experimentally calibrated identity assay. No stochastic partitioning, polarity
inheritance, mitotic transcription dynamics, ongoing asynchronous cycles,
mechanical cleavage, 3D growth or net resource-dependent growth is represented.
Stop after this pilot; do not tune time, dose, graph or division number to rescue
an outcome. A failed gate is preserved before any scientific interpretation.

```bash
python -m embryo.graph_cleavage --execute --output /new/immutable/root
```
