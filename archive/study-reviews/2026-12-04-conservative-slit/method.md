# Distinguishing a flow calculation from a contact-line prediction

## Stationary fluid

We solve the steady three-dimensional Stokes equations on the connected, positive-volume tetrahedra of the saved junction. The pressure difference is 1 Pa and the viscosity is 0.02 Pa·s. The wall has zero normal velocity. A symmetric interior-penalty formulation enforces tangential no slip weakly. The open ends use the same pressure traction and vector-Laplacian viscous operator as the previous test. The solution uses linear Brezzi–Douglas–Marini velocity on each tetrahedron and a separate constant pressure in each element (BDM1/DG0, DOLFINx 0.9 with PETSc/MUMPS). The penalty coefficient is 12, scaled by the inverse element height normal to each face.

In this space, velocity normal to an internal face is single-valued and the divergence within each element is a constant. Testing incompressibility with each element's own pressure therefore forces that element's divergence to zero up to algebraic and arithmetic error. These properties allow arbitrary internal cuts to agree without imposing their rates. Agreement verifies local conservation. Errors in the viscous resistance can still change every section's rate together.

For each axial slab we intersect the tetrahedra with planes at 17%, 43% and 79% of its length, away from the mesh faces. We interpolate the solved velocity to the intersection polygon, triangulate it, and integrate its axial component. This quadrature is exact for affine fields up to roundoff. We also repeat the saved primary solve and measure the exact halfway planes from the earlier study. The reported relative discrepancy is the largest difference from the mean end rate divided by its absolute value. We give absolute rates as well because several positive numerical responses lie below the previous study's reporting floor of 10⁻¹² µm³/s.

The wide and narrow elliptical ducts have known rates under pure pressure loading. For a duct of length $L$ with semi-axes $a$ and $b$, the reference is

$$
Q=\frac{\pi a^3 b^3\,\Delta p}{4\mu L(a^2+b^2)}.
$$

There is also an independently specified divergence-free solution on a rectangular taper. Its known end-to-end flow is $0.1\times16\times0.65/9$ µm³/s. Its body force and end tractions are manufactured from that solution. They are used only for this control. A forward, reverse and zero load in the open duct, a real transverse plug, and a side bypass check direction and topology.

## Two different refinements

**Refining the fluid on a frozen wall.** Start with the saved threefold end-refined geometry. Bisect the edges of tetrahedra with a wet end face, subdividing every tetrahedron incident to each bisected edge. The new vertices lie on existing edges. This preserves the original polyhedron even near a collapsed column. Rebuild fluid connectivity from shared faces, and recompute both port areas and total volume independently on each new mesh. An apparent growth in the number of wet samples in this calculation would be interpolation and cannot establish a physically finite slit.

**Refining the moving walls.** Start two more runs from the common loaded state at t=7, before contact. Include the old threefold grid points and insert twofold or threefold subdivisions within the first and last axial intervals and the two transverse intervals nearest each rim. New wet vertices can reach contact during unloading. Keep the 0.025 s clock, finite chambers, sticking rule, elastic supports and swept-volume wall update unchanged. On each resulting t=16 geometry, solve stationary Stokes with the new BDM1/DG0 method. The new solver is not fed back to the moving walls. The inherited trajectory's independent halfway flux budget is reported as a limitation. All runs describe one synthetic junction.

## Reproduction

Use the project's scientific Python environment for geometries and mechanics, and the installed FEniCSx environment for the mixed flow solves. The parent input files on data4 and their checksums are recorded in the receipt. A typical run from the repository root is below. The four-level fixed-wall extension and manufactured taper have their own registrations.

```bash
D=archive/study-reviews/2026-12-04-conservative-slit
S=$(mktemp -d)
P=/home/sji/miniforge3/envs/deeplearning/bin/python
F=/home/sji/miniforge3/envs/fenicsx-env/bin/python
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 UCX_TLS=self
cp "$D/protocol.md" "$S/"
"$P" "$D/setup_case.py" "$S"
"$P" "$D/geometries.py" "$S" open openfine small taper plug bypass base end2 end3 end3_1 end3_2 end3_3 end3_4 front2 front3
"$F" "$D/flow.py" "$S" open 1 -1 0
for l in openfine small taper plug bypass base end2 end3 end3_1 end3_2 end3_3 end3_4 front2 front3; do
  "$F" "$D/flow.py" "$S" "$l" 1
done
"$F" "$D/wedge.py" "$S"
for l in wedge_coarse wedge_fine; do "$F" "$D/wedge_run.py" "$S" "$l"; done
"$F" "$D/matched.py" "$S"
"$P" "$D/verify.py" "$S"
"$P" "$D/figure.py" "$S"
```

The raw archive includes the stationary mesh coordinates and tetrahedra, all plane measurements, the early-to-late wall traces, and the full discontinuous affine velocity field for the matched t=16 comparison. The input hash receipt retains the original solver before the optional manufactured-load hook was added. Neither version puts constraints at sampled sections.
