# Measuring force on the same material wall

The source is the positive-volume fluid mesh from the threefold end-refined unloading run at synthetic time 16. It is the polyhedron used for every level of the [preceding flow study](../2026-12-04-axial-slit/assessment.md). We restart this refinement sequence at its original triangulation so that we can subdivide elements across the width and thickness as well as along the opening. The walls and gauge are identical on every level. The reservoir pressures are +0.5 and −0.5 Pa, giving zero mean and a 1 Pa difference.

## Patches and meshes

Each port spans two columns at the outside of the transverse grid. In the first axial interval (0.05556 µm), each column has two triangular facets on the roof and two on the floor. An **edge** patch shares an edge with the port plane. A **vertex** patch meets the plane at one vertex. **Outer** denotes the column closer to the free rim. These names identify 16 different physical triangles. The new mesh inherits subdivisions of their faces. The analysis independently recovers them using vertex containment, coplanarity and agreement of outward normals. It verifies the area, first moment, oriented area and expected number of subtriangles on every mesh.

At either end, refine all tetrahedra beneath the two port columns and one adjacent inboard column throughout the local gap. A parent tetrahedron is split into m³ tetrahedra on a barycentric lattice with m pieces per parent edge. Sorting the global vertex identifiers makes the subdivisions agree across shared facets. Neighboring transition cells use the same facet triangulation. Axial spans, transverse widths and wall-normal layer thicknesses are refined together. Each new simulation solves the original BDM1/DG0 Stokes problem. The volume, exterior area, both ports and the face-connected component count are checked against the source mesh.

## What the two force measurements mean

We measure the scalar normal force of the fluid on a wall. A positive value pushes along the normal pointing out of the fluid. A pressure of 1 Pa integrated over 1 µm² gives 1 pN. A uniform change in reference pressure would therefore add the pressure change times each patch's area. No reference-pressure shift is applied between meshes.

For the primary measurement, test the finite element momentum residual with a boundary velocity whose outward normal component is one on the patch and zero on all other faces. The negative residual gives the force that the fluid exerts on the constrained wall. The normal no-penetration condition is enforced strongly. Before recovering its reaction we remove the normal part of the wall consistency term that is used for tangential no slip. This preserves the solved equations on admissible test functions, whose normal trace already vanishes. The lift is assembled from the face degrees of freedom of the three Cartesian unit-vector interpolants. This permits each triangle to retain its own local normal. A constant-pressure reference and an independent manufactured pressure gradient check the sign, the physical face measure and the lifting.

The second estimate integrates the adjacent cell's stress directly on each planar boundary face. For the vector-Laplacian viscous form used by the inherited solver, it is

$$
F_{\rm trace}=\int_{\Gamma} \left[p-\mu\,\mathbf n\cdot (\nabla\mathbf u)\mathbf n\right]\,dA .
$$

Here $p$ is the cell pressure, $\mu=0.02$ Pa s, $\mathbf u$ is velocity and $\mathbf n$ points out of the fluid. The affine velocity and cellwise constant pressure make the integrand constant on each face. Both the pressure and the viscous terms are saved. A solver built with the symmetric Cauchy stress would need the corresponding viscous expression. Changing that operator was outside this test.

The percentage change uses the magnitude of the preceding signed patch force in the denominator. We check all 16 on the same two intervals. The separate estimator comparison uses the magnitude of the fine weak reaction in the denominator. The central section pressure and the net flow are diagnostics. Neither enters the patch-force acceptance rule.

## Reproduction

Run from the repository root with a fresh staging directory. The installed FEniCSx environment is used for the flow and residual, and the project science environment suffices for the independent reconstruction and report.

```bash
D=archive/study-reviews/2026-12-04-wall-traction
A=/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks
S=$(mktemp -d)
F=/home/sji/miniforge3/envs/fenicsx-env/bin/python
P=/home/sji/miniforge3/envs/deeplearning/bin/python
export UCX_TLS=self OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cp "$A/blastocyst-conservative-slit-v1/end3_mesh.npz" "$S/source_mesh.npz"
cp "$S/source_mesh.npz" "$S/n1_mesh.npz"
PYTHONPATH="$D" "$P" -c 'import sys; from pathlib import Path; from patches import register; register(Path(sys.argv[1]))' "$S"
"$F" "$D/flow.py" "$S" n1
"$P" "$D/grids.py" "$S" 2 4 6 8 10
"$F" "$D/run.py" "$S"
# If a large in-memory solve stops, run the matched storage control and resume.
# "$F" "$D/storage.py" "$S" control "$S/check_factors"
# "$F" "$D/recover.py" "$S" "$A/.blastocyst-wall-traction-v1-factors"
"$F" "$D/control.py" "$S/control"
"$F" "$D/replay.py" "$S" "$A/blastocyst-axial-slit-v1"
"$P" "$D/score.py" "$S"
"$P" "$D/report.py" "$S"
```

All scientific runs hold the walls fixed. No wall displacement, time of closure or biological wetting parameter was inferred.
