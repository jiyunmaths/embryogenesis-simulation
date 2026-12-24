# Fixed-wall transverse test

The source is level 5 from the [axial flow study](../2026-12-04-axial-slit/assessment.md), with the [same four physical triangles and force definitions](../2026-12-04-wall-traction/method.md). The previous joint-refinement sequence began from a different triangulation of the same walls. No changes from that sequence enter the present two-step test.

## Subdividing an existing slit

The upper and lower surfaces beside each outer lip have the same triangular footprint. Denote the three projected vertices by A (the wet corner on the port), B (the closed corner on the port), and C (the closed corner in the interior). Write their barycentric coordinates at a given horizontal position as $\lambda_A$, $\lambda_B$ and $\lambda_C$. The walls lie at $z=\pm h_A\lambda_A$, with $h_A$ the half-height at A. At a fixed axial position the local fractional width and depth are

$$
w=\frac{\lambda_A}{\lambda_A+\lambda_B},\qquad
s=\frac{1}{2}\left(1+\frac{z}{h_A\lambda_A}\right).
$$

Here $w$ runs from the outer rim toward the inboard edge and $s$ from floor to roof. Where the width or gap collapses, its fraction is undefined and no nonzero width or depth is assigned there. At fixed $w$ or $s$ the cut equation is linear in physical coordinates. We intersect the original tetrahedra with these planes, split crossed edges at their intersections, and subdivide every incident tetrahedron required for conformity. Existing vertices retain their coordinates. Only cells under the target footprints and their immediate neighbors can be split. All other parts of the channel still participate in the full pressure-driven solve. The width and depth scans are nested. There is no independent sweep in the longitudinal direction.

For each grid an independent pass checks oriented tetrahedral volumes, face connectivity, total wall and port geometry, and the width and depth spanned by every fluid tetrahedron in each wedge. A face belongs to a target if its three vertices lie on and within the original triangle and its normal is aligned. We additionally check the area, centroid and integrated normal. Arbitrary cuts across all axial intervals check end-to-end flow conservation.

## Two estimates of force

As in the previous test, positive force is exerted by the fluid along the outward surface normal. The primary estimate is the reaction from virtual work on the strongly constrained normal velocity. The second integrates the pressure minus the normal viscous term on the same wall, using the existing vector-Laplacian convention. A unit-pressure check tests the face mass and sign. We independently recompute the normal derivative of normal velocity using the value at the opposing tetrahedron vertex and the affine face value at its perpendicular projection. This provides an arithmetic check on the direct stress integration. A perfect sum or pressure control cannot guarantee that the discretized traction is physically accurate.

The factorization uses the symmetry of the same indefinite mixed velocity-pressure system. Sparse factors are written to disk to limit resident memory. We verified the end flow and both patch force estimates against an archived in-memory solve before interpreting new levels. No moving-wall or biological simulation was launched.

## Reproduce

Run from the repository root in a new directory. The local science environment handles meshes and audits. The FEniCSx environment handles the flow solves.

```bash
D=archive/study-reviews/2026-12-04-transverse-lip
A=/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks
S=$(mktemp -d)
F=/home/sji/miniforge3/envs/fenicsx-env/bin/python
P=/home/sji/miniforge3/envs/deeplearning/bin/python
export UCX_TLS=self OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2
mkdir "$S/control"
cp "$A/blastocyst-wall-traction-v1/n4_mesh.npz" "$S/control/check_mesh.npz"
cp "$A/blastocyst-wall-traction-v1/patches.json" "$S/control/patches.json"
"$F" "$D/flow.py" "$S/control" check
"$P" "$D/meshes.py" "$S"
"$P" "$D/audit.py" "$S" --geometry
"$F" "$D/study.py" "$S" "$A/.blastocyst-transverse-lip-v1-factors"
"$P" "$D/audit.py" "$S"
"$P" "$D/report.py" "$S"
```
