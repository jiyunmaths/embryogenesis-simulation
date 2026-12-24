# Static graded subdivision at a shrinking contact rim

This is a post-result exploratory test on the two saved high-tension doublet
states. It does not alter either saved trajectory or claim detachment.
The proposed operation splits every free-surface edge from an interface-rim
vertex to a non-interface vertex. One new vertex lies a fraction `t` of the
way from the rim along each edge; adjacent faces use the same vertex. Each
affected free triangle is triangulated inside its own original plane, with
the better of two diagonals selected by its minimum triangle quality. Rim
and interface vertices and faces stay fixed. No physical time or forces are
advanced.

Before evaluating the two saved endpoints, test `t` in
`[0.025, 0.05, 0.1, 0.2, 0.4]` and select the candidate with the greatest
global minimum triangle quality (ties choose the smaller `t`). Require on
each endpoint: global minimum quality at least 0.055 and improvement at
least 0.005; each absolute relative volume and total surface-energy change
at most 1e-10; shared interface unchanged; every inserted point within
1e-12 of its parent edge; every face consistently oriented and nondegenerate;
each cell closed and oriented; and no nonlocal triangle intersection in
the sampled candidate under the exact IEEE-coordinate predicate and a
conservative spatial broad phase. Input and source hashes are recorded before
and after. Record all proposals, including failures, and save the selected
mesh only in the analysis output, never in the parent data. The inherited
original mesh must also pass the same sampled intersection check before an
improvement can be considered admissible.

The geometric energy jump is recorded as an instantaneous mesh-operation
jump, not physical work or dissipation. Exact-arithmetic intersection results
apply only to the two stored endpoints. This is neither a physical evolution
nor a clearance or continuous-time guarantee. The five fractions and bounds
are engineering screens, not calibrated physical thresholds. A failure is
informative but applies only to this finite family of graded subdivisions.
