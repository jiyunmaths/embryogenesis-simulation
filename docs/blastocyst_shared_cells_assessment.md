# Does hydraulic competition survive when pockets share cells?

**Yes, if the exterior can deform easily enough. A stiff exterior reversed the effect.** In the compliant fixture, a small volume imbalance nearly doubled over 20,000 model time units. The largest pocket grew from 33.667% to 34.002% of the fluid. With a stiffer exterior, the same initial imbalance shrank. Both fixtures used the same fluid routes, surface tensions and entry volumes. [Frozen protocol](blastocyst_shared_cells_protocol.md) · [Results](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/blastocyst-shared-cells-v1/summary.json)

## What changed when two pockets shared a cell

Three wedge-shaped cells meet along a common axis. Each cell borders two lenses and has one deformable cap on its outer surface. As a lens grows, both bordering cells bulge outward to preserve cellular volume. A growing lens therefore changes the cap pressure that its neighbor also feels.

At fixed rim radius, fluid added to a lens makes it more curved and raises the pressure. A mobile rim lets the lens spread, which lowers its pressure after the rim relaxes. The shared outer cap raises pressure as it bulges. The relative strength of these effects determines whether fluid moves toward the larger or the smaller pocket.

| Exterior support radius | Pressure slope with rims fixed | Pressure slope with rims relaxed | Volume difference at 20,000 relative to entry |
|---|---:|---:|---:|
| Stiffer exterior, 0.62 | +11.99 | +0.89 | 0.77× with mobile rims |
| More compliant exterior, 1.08 | +8.71 | −2.39 | 1.99× with mobile rims |

The slope measures pressure change per unit water volume for small redistributions at fixed total water. A positive slope drives fluid toward smaller pockets. A negative slope amplifies the imbalance. The compliant fixture's observed growth rate was $3.45\times10^{-5}$ per model time unit, in close agreement with the relaxed pressure slope and the entry aperture. This is a doubling time of roughly **20,100 model units** for the difference between the largest and smallest pockets. The approximately 1% starting volume perturbation, dimensionless material coefficients and uncalibrated clock apply to the entire panel. [Trajectories](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/blastocyst-shared-cells-v1/shared_cells.png)

## How much did it move and did the gaps stay open?

- In the compliant mobile fixture, the largest share gained **0.00037 percentage points by time 36** and **0.336 percentage points by time 20,000**. Both directions of the initial bias and the cyclic permutation agreed. All three branches stayed open in the tested interval.
- In the stiffer mobile fixture, the largest share fell to **33.590%**. Fixing the rims in either fixture returned the shares closer to one third. The equal-volume and exchange-blocked controls preserved their starting volumes.
- The registered 1-percentage-point gain and 80% dominance thresholds were never reached. The rate estimate applies near equal volumes. The later behavior at much larger contrasts remains unmeasured.

## Geometry and scope

The walls deform as spherical caps inside a fixed prismatic scaffold. The lens gaps determine the hydraulic resistance along each branch. The sealed junction and its connections are prescribed as ideal access through the ports. The cell surfaces resolve the three pockets and their adjoining cells. The runs test whether sharing a deformable cell changes the direction and timescale of competition. Formation of liquid paths at a biological triple junction remains an open part of the model. These runs also leave the embryo's outer shape and clock uncalibrated. [Dynamics](../benchmarks/blastocyst_shared_cells.py) · [Surface reconstruction](../benchmarks/blastocyst_shared_cell_mesh.py)

All **121 registered checks passed** across 13 preparations. Both independent BDF trajectories matched the fine Radau endpoint shares within $2.3\times10^{-12}$ of the total water. Relative water and solute residuals stayed below $4.4\times10^{-15}$, and the energy residual stayed below $9.6\times10^{-15}$ of initial energy. The finest closed surfaces matched cell volumes within 0.0041% and lens volumes within 0.131%. At every saved mesh, the nearest unintended boundary lay at least 0.646 model length units from a lens under the conservative clearance test. Code tests also checked nonuniform solute mixing at the junction and recovered the pressure slopes by finite differences. [Verification tests](../tests/test_blastocyst_shared_cells.py) · [Meshes and trajectories](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/blastocyst-shared-cells-v1)
