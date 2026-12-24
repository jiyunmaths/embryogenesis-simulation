# Maintenance after a common newly formed state

This bounded assay separates transport during formation from transport during
maintenance. It uses every one of the 24 preparations from the homogeneous-start,
Omega 100, shared-pool arm of the [formation study](progenitor_formation_assessment.md).
No preparation is selected by its pattern outcome. The
[registration](progenitor_transport_crossover_protocol.json) fixes the entire
comparison before its results are opened.

The raw fine-step G/N/R/E activities and ligand concentration at time 100 seed
all three recipient contexts and both new timesteps. Parent 90–100 marker means
define donor bands only. They are not dynamic initial states. The continuing
shared pool is a replay sham; ring and degree-six exchange are the interventions.
The same uniform starting ligand is copied into equal unit-capacity compartments,
preserving total capacity, amount and cumulative secretion/loss counters.
All intracellular variables and ligand remain dynamic. There is no further
noise, cue, external reservoir, kinetics change, motion or division.

In local contexts each cell secretes into its own compartment and ligand moves
conservatively between neighbors. In the shared context secretion is immediately
mixed. Thus this is a **transport-context intervention**, including source
mixing, rather than an isolated effect of changing edge conductances. Matching
total outgoing exchange on the two local graphs does not match mixing spectra.

Continue for 100 model-time units at steps 0.00125 and 0.0025. Both start from the
same fine donor; the new coarse trajectory is not the parent's coarse trajectory.
The fine shared trajectory must replay its accepted parent suffix. Every
preparation/context also receives full BDF and Radau reference integrations,
including continuous marker and ligand-budget quadratures.

The primary continuous measure is the per-preparation RMS distance of normalized
G/N profiles from the matched shared continuation, using the last 10-unit mean
at elapsed 50 and 100. Report all distances, full raw G/N/R/E displacements,
fixed donor-group separation and strict-band transitions. A contextual effect
requires a mean distance at least 0.03 and greater than two paired standard
errors at both timesteps. These are model-unit criteria, not fluorescence
thresholds. Cells and solver variants are nested observations; the evidence
unit is a reused random preparation, not an independent embryo history.

Strict opposing profiles require at least two N-band and two G-band cells.
Retention requires this at the source and both later readouts. Late formation
has a nonopposing source and an opposing final state. All 24 remain the primary
denominator; the source-pattern subgroup is explicit and descriptive. Leaving
the strict G band for Other can preserve a G-biased profile, so it is not
automatically chemical erasure. Neither retention nor switching establishes
autonomous biological identity or irreversible commitment.

The protocol specifies numerical gates, reference coverage and a stop rule.
No additional seed, graph, noise amplitude, horizon or outcome-driven refinement
is allowed in this study. No reserved experimental outcomes are used.

[Completed assessment](progenitor_transport_crossover_assessment.md): one coarse
transient reference-error gate fails. The original study remains unqualified;
the profile outcomes are provisional despite reference-solver agreement.
