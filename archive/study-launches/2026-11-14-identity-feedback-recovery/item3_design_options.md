# Next design option: formation, local instruction and two ongoing cleavages

**Design notes only. No registration, parameter choice or new simulation.**
Assess the current formation-history and recovery-factorial results first.
Those results should determine which communication context is scientifically
informative; they should not be used to search for a successful cue or cleavage
schedule. Nothing below qualifies a new implementation or biological identity.

## The question that remains

Can a regulatory profile form while the population expands from 16 to 32 to
64 compartments, survive an effective instruction applied locally across a
division, and then either recover its earlier profile or retain an instructed
alternative after withdrawal? This differs from adding splits to a mature
pattern, and from the previous fixed-32-cell local cue. It is still a changing
compartment graph, not moving three-dimensional cells or fresh zygote development.

## Recommended bound: eight arms, initially one direction

Use shared versus local endogenous ligand, undivided versus two cleavages,
and sham versus one cell-family-local pulse followed by withdrawal: **2×2×2
= eight scientific arms**. Follow all original preparations in every arm.
Use both paired timesteps and matched noise controls; neither creates extra
preparations. Start with the G-to-N direction, because G support is the
specific unresolved mechanism. The reverse direction can be a separately
registered follow-up, rather than doubling this experiment now.

Every growing arm must complete the second cleavage while formation or the
instruction is ongoing. The intended ordering is first cleavage < two
pre-cue observation windows < pulse onset < second cleavage < withdrawal <
two late observations. Choose exact clocks before outcomes and align them
with both timesteps. Do not move a pulse or division after finding too few
eligible targets. In the matched undivided arm, retain the same pulse and
observation clocks. Noise cessation must also be declared: the noiseless
chase should begin no later than withdrawal, so continued random switching
cannot masquerade as deterministic recovery. The formation prefix still
requires noise throughout a declared portion of ongoing division.

This eight-arm pilot omits a maintained-cue arm. Its efficacy criterion must
therefore be observed at pulse end, rather than inferred from dose. The
previously qualified local low cue, perceived input S=0.25 F, is a candidate
convention, not a newly selected successful amplitude. G/N/R/E, endogenous
ligand production, degradation and conservative transport continue; the
receptor pulse adds no hidden physical ligand. An ineffective pulse is an
unresolved challenge, not resistance or autonomous identity, and is not rescued
with another dose. The earlier high-cue convention is S=F+0.12; do not introduce
both directions in this first eight-arm battery without reducing another factor.

## Prefix eligibility, and what a response can establish

Freeze target selection from pre-cue information only. A candidate algorithm
is the lowest original-ancestor index whose current descendants are strict G
at both pre-cue windows in both source clocks. Apply the pulse to that entire
family, including descendants born during exposure. Preserve every preparation
that has no target in the denominator and explain its failure to reach the
challenge stage. Stable shams after withdrawal must never determine inclusion.

At pulse end require an actual opposite strict band and resolved directed G/N
changes against the matching sham, in every challenged descendant. After
withdrawal report separately:

- **Recovery:** every descendant recovers the original band at both late windows,
  approaches its corresponding sham profile within a registered continuous
  distance, and regenerates the marker from new production.
- **Persistent instruction:** every descendant instead retains the instructed
  opposite band at both late windows. This alone is a cue-induced switch;
  it is not automatically adoption of a neighborhood.
- **Context adoption:** use this stronger label only if a predeclared external
  neighbor set supports the opposite profile and the target becomes closer to
  that measured profile than to its matched original-profile sham. One local
  candidate risk set is a strict-G ancestral family flanked by strict-N families
  at both pre-cue windows. The flank set excludes sisters and descendants of the
  target. If the flanks cease to support that interpretation, report a context
  change rather than silently redefining the neighbors or excluding the case.
- **Mixed/unresolved:** sisters differ, coexpression persists, neither reference
  is close, the cue is ineffective, or the native sham loses its profile. Keep
  these categories and continuous trajectories visible.

Shared signaling has no unique local neighborhood. It is a collective-support
comparator, not a literal neighbor-adoption control. Different contexts or
division arms may generate different prefix risk sets. Their unconditional
formation-to-recovery yields can be compared across all preparations, but
conditional target responses must not be treated as a pure context/division
effect. An intersection of common prefix-eligible ancestral targets can be a
secondary matched analysis; an empty intersection remains unestimable.

## What to reuse, and what needs a new gate

`embryo/growing_local_formation.py` supplies conservative V-weighted ligand
transport, `ring_geometry`, the first-cleavage event structure and the existing
maternal/branch Brownian rotation. Extend those ideas in a new module, preserving
the qualified files. The current kernel permits only one cleavage, so it cannot
be used unchanged. Compose the spatial Brownian rotation through two ancestry
levels and verify that it commutes with the temporal fine/coarse bridge.

Use **concentration copying** at cleavage as in growing formation: daughter
amounts divide with their capacities, total capacity stays 16, and uniform
chemistry remains uniform without noise. This avoids silently introducing the
deterministic concentration perturbation of the mature-memory equal-amount
partition. Report explicitly that these conventions differ. Cleavage adds cells
but is not continuous tissue growth or cytokinesis.

Retain capacity-dependent concentration noise from the declared formation
law. `division_mechanism` already shows that this and transport remeshing both
affect formation; a second cleavage is not a clean inheritance-only intervention.
Do not add another full noise-by-transport sweep in this pilot. If attribution
is needed, reuse that study's parent-rate-preserving transport and fixed-noise
controls later, with a new two-event qualification.

Mandatory pre-science gates are conservative mapping of every amount/counter
at both births, exact ancestry and pulse inheritance, no input step straddling
events, capacity-class projection statistics, conservative exchange/CFL on
all 16/32/64 graphs, matched h/2h stochastic readouts, and independent noise-free
BDF/Radau checks. The smallest second-generation capacities may make previous
global projection summaries inadequate. Preserve and report every failed gate;
do not shorten exposure or alter noise afterwards.

For formation use capacity-based opposing fractions, not raw counts inflated
by cleavage. For inheritance compare all descendants with the matched
undivided sham and retain within-family dispersion. Subtract inherited
production counters at withdrawal and at the last birth, normalize by actual
marker amounts at those checkpoints, and map the origins conservatively.
Persistence of inherited stock, shared surroundings and active regeneration
are distinct observations. Start a new independent cohort only after this
bounded comparison is interpretable and numerically qualified.
