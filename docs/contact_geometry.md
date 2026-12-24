# Curved contacts: explicit shared-interface representation

## Decision and question

Do not extend the global cylinder fit by adding more shape parameters. Instead,
qualify a **supplied shared-interface representation** that can measure curved
membranes without assuming a global cell shape. The question is whether curved
area and direct-contact exchange can be computed accurately once material
adjacency and interface geometry are explicitly available.

This is a representation/measurement benchmark, **not reconstruction from phase
fields**. The existing phase-field solver supplies neither the shared meshes nor
their topology. Production integration remains blocked. This bounded test makes
the missing information explicit before any decision to change the solver.

## Input contract and area

Each pair record supplies two different cell owners, two oriented triangular
patches with matched vertex correspondence, and a material relationship:

- **shared**: both cell sides refer to the same registered material interface,
  have coincident vertices, matching triangle sets and opposite orientation.
- **medium_layer**: a registered medium region lies between matched graph
  patches. The two sides differ by a resolved constant translation, consistent
  with opposed orientations and graph normals.
- **unknown**: no shared/separated material relationship is asserted, even if
  the independent meshes happen to be coincident or nearby.

Relationship identifiers are supplied assertions. This test checks local
consistency, **not external provenance or correctness of the topology provider**.
It does not infer adjacency from distance. A future mechanical representation
must create and maintain these relationships during movement and division.

For a shared patch, count each triangle only once:

$$
A=\frac12\sum_t\left\|(
\mathbf v_{t,2}-\mathbf v_{t,1})\times(
\mathbf v_{t,3}-\mathbf v_{t,1})\right\|,\qquad g=PA.
$$

This measures membrane area, including curvature, rather than its projection.
Permeability P is unchanged and unfitted. Shared and separated relationships
produce CONTACT and GAP respectively; a registered medium layer gives zero
**direct-contact** conductance, not zero extracellular communication.

Validate finite coordinates, indices, distinct owners, nondegenerate and
nonduplicate triangles, opposed side orientation, consistent internal edges,
connected patches and local manifold topology. Holes are allowed; convexity and
star-shaped contours are not required. Global self-intersections, complete
cell closure, arbitrary mesh matching and topology discovery are not qualified.
Geometric roundoff tolerance is 64*machine_epsilon times the coordinate/mesh
scale, not a biological proximity cutoff. A registered medium-layer separation below that tolerance,
unknown relationships or failed checks return UNRESOLVED with null area and
conductance/P. Exchange conversion must reject unresolved input even at P=0.

## Independent geometry references

The [configuration](contact_geometry_config.json) fixes five surfaces over
circular, elliptical or annular footprints. Surface parameters and reference
areas are withheld from the measurement function; it receives only mesh and
topology records.

| Surface | Height and footprint | Independent area |
| --- | --- | --- |
| Flat disk | z=0, radius a=0.2 | pi*a^2 |
| Spherical cap | z=R-sqrt(R^2-r^2), R=0.32, a=0.2 | 2*pi*R*a^2 / (R+sqrt(R^2-a^2)) |
| Saddle disk | z=k*x*y, k=3, a=0.2 | 2*pi*((1+k^2*a^2)^(3/2)-1)/(3*k^2) |
| Elliptic paraboloid | z=2*(x^2+2*y^2), semiaxes 0.2/0.13 | Surface quadrature |
| Annular saddle | z=3*x*y, radii 0.08–0.2 | Difference of saddle-disk areas |

Independent 128- and 256-point Gauss–Legendre surface quadratures evaluate
the area element sqrt(1+f_x^2+f_y^2), including the footprint Jacobian.
Require relative quadrature agreement and analytic-formula agreement at most
1e-10. Neither quadrature uses the measured triangle areas. These surfaces
are open interface patches, not complete simulated cells.

Use three triangulation levels: radial/angular counts (8,64), (16,128) and
(32,256). Disk meshes have one center vertex; annular meshes preserve the hole.
Three fixed rigid poses include two rotations/translations. At each surface,
level and pose, test vertical gap/epsilon ratios 0, 0.25, 1 and 4, with
epsilon=0.0425. A positive **vertical** gap is not the minimum normal distance;
its zero direct-contact exchange follows the supplied medium relationship.
This gives 180 core cases. Fifteen unknown-topology controls use coincident
patches at the middle level across all five surfaces and three poses.

## Acceptance fixed before execution

Require all 180 core cases to resolve with correct statuses. All shared areas
must agree within **1%**, retaining the existing supplied-geometry reference
limit. This is separate from the earlier 5% diffuse-field extraction limit.
Every positive-gap area must be at most 1% of its matched touching estimate.
Require all fifteen unknown controls to remain unresolved with null outputs;
an exception does not count as successful abstention.

Require rigid-pose area differences at most 1e-10 relative, and nonincreasing
area error under each refinement, allowing 1e-12 absolute relative-error
roundoff slack. Report coverage separately; all-unresolved core output fails.
Use unequal compartment volumes 0.02/0.05 and initial concentrations (1,0.2)
to compare conservative matrix-exponential transport with the independent
two-compartment amount-conserving formula. Concentration and relative amount
errors must be at most 1e-12. No physical time or permeability is calibrated.

Report the difference between actual curved area and flat projected area,
including the exchange half-time bias if projection were used at fixed P and
volumes. Do not tune shape parameters or the mesh after looking at scores.
A failed gate stays failed; changing a representation requires a new protocol.

## What samples cannot establish without assumptions

Include one exact nodal-equivalence demonstration, without optimizer fitting.
For continuous simplex phases, introduce a smooth bump psi that vanishes at
every sampled z coordinate and is one at the unsampled midplane:

$$
\phi_m'=\phi_m+\psi(\phi_i+\phi_j),\qquad
\phi_i'=(1-\psi)\phi_i,\qquad
\phi_j'=(1-\psi)\phi_j.
$$

A compact bump supported strictly between adjacent voxel planes preserves
all nodal arrays exactly while introducing a medium-rich layer between them.
Verify nodal equality, bounds and the simplex, and show the changed midpoint.
The construction has no calibrated gradient, energy or profile bound. It can
violate the profile assumptions of the previous fit. It demonstrates ambiguity
among **unrestricted continuum embeddings of samples**, not two distinct
discrete simulation states, ambiguity under a fixed interpolant, or evidence
that the current solver secretly produces such films. Knowing epsilon alone
does not supply the missing regularity or topology guarantee.

## Stopping and verification

A pass qualifies curved-area bookkeeping and exchange **under supplied material
topology**. It does not qualify deriving meshes or adjacency from evolving
fields, maintaining topology through division, closed-cell mechanics, or
extracellular ligand transport. Do not launch another global inverse-fit sweep
or promote this reference to developmental mechanics.

After this benchmark, the representation decision is explicit: keep phase fields
and independently specify/validate their surface-location and contact law, or
adopt shared-interface tracking with the additional topology machinery. A mesh
area result alone cannot decide that tradeoff or remove existing moving-material
failures. Preserve unknown relationships rather than fabricating zero flux.

Before scoring, the runner writes an immutable protocol receipt containing
source/configuration hashes. Four CPU workers may evaluate the fixed panel;
all outputs go to the designated data4 directory. Save geometric input hashes,
reference values and gate outcomes; regenerate meshes from pinned recipes
instead of duplicating large arrays. Independent saved-result review must
recompute geometry references, area/coverage and transport without importing
candidate measurement functions. Focused tests cover corrupt topology,
unresolved exchange, hole support, owner swaps and serialization order.
