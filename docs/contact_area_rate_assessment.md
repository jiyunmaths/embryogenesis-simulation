# Does residual motion change chemical contacts?

The bounded saved-state diagnostic passes its arithmetic and provenance checks.
The dominant late velocity changes shared contact areas very little at first
order. It does **not** qualify the free four-cell mechanics or establish that
all transport is insensitive to this motion.

## Preparation and calculation

This is one reused, fixed-topology, engineered four-cell preparation, with
three mesh resolutions. The mesh labels 6, 9 and 12 are subdivisions, not cell
counts or independent histories. The input is the completed full-clock panel
at `output/benchmarks/free-four-cell-full-clock-refinement-v1/` on data4.

The [protocol](contact_area_rate_protocol.json) freezes nine force/velocity
reconstructions: times 170, 175 and 180 at each mesh. Shared-interface areas
are read from 129 saved geometries, with two further pre/post-map states. The
only late mesh map is measured separately. There are no new trajectories,
physical steps, chemical integrations or root searches. Fifty-four small
virtual coordinate perturbations check the area derivative; they do not
advance mechanics.

For each of the six cell–cell interfaces, the rate is

$$
\dot A_{ij}=\nabla_X A_{ij}\cdot\mathbf v.
$$

Here $X$ contains the surface vertices and $\mathbf v$ is the complete
volume-constrained mechanical velocity. The partition keeps free-patch and
interface-interior tangent/normal motion, rim and internal-triple
tangent/transverse motion, and the full motion at multicurve junctions.
Component rates sum to the full rate. Tangential components are not separately
volume-preserving; pressure work is retained. In particular, the complete work
identity is $\nabla E\cdot\mathbf v-P=-D$, with pressure work $P$ and
mass-weighted dissipation $D$.

For a fixed-permeability diagnostic, $g_{ij}=P_0 A_{ij}$ with $P_0=1$, and
$\Delta=-\operatorname{diag}(V_i^\star)^{-1}K$. Here $K$ is the symmetric
weighted graph Laplacian and $V_i^\star$ are the fixed target volumes. Relative
conductance changes are independent of a common fixed $P_0$. No biological
permeability is inferred, and this calculation does not test cell–medium or
free-surface exchange.

## Result

| Mesh subdivisions | Tangential fraction of weighted squared speed, time 180 | Largest physical relative contact change, time 170–180 |
| --- | ---: | ---: |
| 6 | 99.496% | 0.005390% |
| 9 | 99.939% | 0.003669% |
| 12 | 99.984% | 0.004163% |

The tangential contribution to relative area rates is at most
$1.47\times10^{-12}$ per model-time unit across the nine states. Full rates
are of order $10^{-6}$. Tangential motion dominates squared speed but is almost
neutral to these shared areas at first order. It can still change free facets,
energy and individual component volume rates; it is not an exact geometric
gauge that can simply be removed from the solver.

The finest mesh has one late map. Its largest relative area jump is
0.0000264%, measured independently and subtracted before physical drift and
saved finite-difference comparisons. Including the map, the maximum saved
edge excursion is 0.004190%. Maximum late relative operator excursions are
0.002160%, 0.002932% and 0.003541% for the three meshes.

At time 180, the medium/fine shared-area discrepancy is **1.606%**, much larger
than the late temporal drift. Rate trends are not monotone with mesh.
Consequently, neither spatial convergence nor chemical harmlessness is
established. A relative area change is not interchangeable with the 0.01
normalized chemical-response floor in the coupled assay.

![Shared-interface area rates and separate physical/map changes](figures/contact-area-rates-20261109.png)

[Vector figure](figures/contact-area-rates-20261109.svg). The figure separates
saved net changes, physical changes and map jumps; maxima are not stacked.

## Verification, decision and limits

Twelve static tests pass. Analytic directional area derivatives agree with the
three-scale finite differences to a maximum normalized error of
$1.33\times10^{-11}$. An independent saved-output audit verifies all 16 input
pins, three executable/protocol/test pins, component sums, pressure-aware
virtual work, map subtraction, 18 saved finite-difference rows and operator
arithmetic. It performs no additional force or geometry evaluations. Its
initial incorrect pressure-free helper guard is preserved alongside the
corrected audit; no production data or acceptance gate changed.

The calculation takes 0.986 seconds before plotting; whole-process reported
peak RSS, including figure creation, is 109.5 MiB. The completed evidence,
source copies, independent helper and receipt are archived at
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/contact-area-rate-diagnostic-v1/`.
The [runner](../benchmarks/contact_area_rate_diagnostic.py) and
[tests](../tests/test_contact_area_rate_diagnostic.py) remain source-pinned.

**Decision:** park further full free-four-cell runs. Another timestep-only
panel has little support from these data. General mechanics remains
unqualified: original raw rim-force, finer-mesh settling and fitted-angle
spatial failures remain. Continue experimental observation work and use the
qualified confined preparation for any later bounded chemistry comparison.
This diagnostic does not isolate the spatial error's cause, validate contact
rearrangement, prove continuous collision safety or establish shape symmetry
breaking.
