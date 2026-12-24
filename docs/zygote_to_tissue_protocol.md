# Zygote-to-tissue mechanochemical pilot

Can a single early fluctuation bias which descendants develop N-high
and G-high profiles, and can those profiles produce a persistent
tissue-scale shape change through their effects on mechanics?

## Frozen design

Start history 1307 from one uniform zygote on the 120³ grid with the
qualified phase-carry solver and mechanical step 0.000234375. Use the
fixed N/G/ligand kinetics, conservative contact transport, and
lineage-seeded, shape-directed cleavage from the
[fresh spatial cue study](fresh_spatial_cue_inheritance_protocol.md).
Use the same one-time, amount-conserving first-cleavage transfer
projected from either of the two reflected weak zygote patches, plus
a zero-transfer control. Save the actual signed inherited doses.
There is no additional regulatory partition noise or prescribed
tissue axis.

Branch from the common first-abscission checkpoint, immediately after
the cue transfer. In the feedback-off tissue, all three chemical cue
preparations share the same geometry. In the feedback-on arm, evolve
a separate tissue for each cue so its own chemistry drives its forces.
Use the existing continuous tension law and pairwise adhesion law.
Writing $s_i=\tanh[\log(N_i/N_*)]$, with $N_*$ the uniform zygote
reference, the two coefficients are

$$
\gamma_i=\gamma_0(1+0.25 r s_i),\qquad
A_{ij}=A_0(1+0.35 r s_i s_j)\quad(i\ne j).
$$

The ramp $r$ rises smoothly from zero to one over 0.3 time units after
branching. Adhesion favors neighbors with similar departures from
the reference. Directional polarity tension is zero in both arms.
Tension and adhesion are tested together as a bounded material-law
intervention. Their individual contributions would require additional
branches. Neither gain is an experimental calibration.

At t = 16.8, require a complete 32-cell tree before scheduling the
last wave. Use the same ordered mothers and due times in all arms,
starting at t = 17.1, spaced by 0.1 time units with schedule seed
1301064. Actual abscission times and planes follow the mechanics.
Continue to t = 27. Stop and report a failed developmental gate if
any branch lacks the required tree, fails connectivity or conservation,
or has an unfinished cleavage at the start of the late shape window.

## Matched readouts

- **Signaling.** Record across-cell ligand and marker contrast,
  conductance and marker coexistence. Record first-cleavage and
  endpoint lineage maps, and count direct N↔G reversals between cue
  directions at the same endpoint addresses. Hold chemistry and
  thresholds fixed across arms.
- **Identity.** Use the established N-high, G-high and intermediate
  classification. Record birth and endpoint profiles for each family,
  and whether both daughters of each resolved mother retain that
  profile at the sampled observations. Keep each founder's mixture and
  intermediate-origin outcomes visible. Independently replay the
  chemical amounts on the saved moving geometries at steps 0.001875
  and 0.0009375 before making a chemistry qualification claim.
- **Shape.** Record the diffuse-union shape tensor every 0.075 time
  units from the zygote, using effective phase and phase carry.
  Record individual cell shape at the endpoint. Compare the tissue
  axis ratio and principal direction at matched times, and relate the
  direction to the first cleavage axis. Record contact mixing alongside
  shape. An increase in contact correlation alone does not demonstrate
  physical sorting.

Apply the existing [shape thresholds](shape_persistence.md) to the
last three time units, t = 24 to 27. A candidate chemically driven
tissue axis requires a ratio of at least 1.20, an identifiable axis
at every sample, rotation of at most 15° from the first late sample,
relative ratio range at most 5%, and at least 0.05 excess axis ratio
over the cue-matched feedback-off control throughout the window. Score
each cue arm independently. Report continuous effect sizes even if an
arm misses a threshold. Examine cue dependence using the zero-cue
geometry and both signs, recognizing that the two signs can produce
the same unoriented axis. A candidate joint result also requires
sustained coexistence, retention in resolved families of both
profiles, and an address-level effect of cue reversal.

This is a feasibility study in one independent developmental history.
A shape-positive result requires mechanical grid and timestep
refinement and fresh-history replication before it supports a
reproducible joint explanation. A shape-negative result bounds this
registered feedback law, geometry and observation window.

## Workspace qualification

The first launch reached first cleavage, but a separate feedback-on
smoke check exposed an unmodulated-adhesion restriction in the
compact workspace. Retain that attempt under `zygote-to-tissue-v1`.
Restart from the zygote under `zygote-to-tissue-v2` with the same
scientific design. The new workspace adds a response-weighted sum
of the squared phase-field shells, then constructs the same pairwise
adhesion forces one cell tile at a time. The zero-modulation path
continues to use the existing compact update. Compare the modulated
force against the existing dense calculation in quiet and active
cytokinesis fixtures before running the pilot.
