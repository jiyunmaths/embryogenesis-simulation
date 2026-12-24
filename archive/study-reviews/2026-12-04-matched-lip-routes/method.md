# What the comparison holds fixed

At each end of the t=16 channel, the triangular roof and floor enclose one tapering volume. Together the two volumes are the local region of interest. Element counts alone would be a poor match here. The original joint mesh has a smaller *maximum* axial span than the pressure-refined mesh (0.00556 versus 0.02778 µm), but some joint elements span the entire local width and one sixth of the depth. The pressure-refined mesh concentrates resolution near the port and limits those transverse spans to a quarter of the width and a twenty-fourth of the gap.

We transfer every one of the 45,482 left and 45,813 right pressure-refined tetrahedra, including vertex coordinates and connectivity, onto the background of the joint grid. Both routes therefore have the same distribution of axial, width and depth spans within each physical wedge. Their full channel meshes remain different. There is no interpolation of velocity, pressure or force. We solve the static pressure-driven system on each new whole channel. Archived comparisons use the published fields and forces from the checked source files.

To make the mesh conforming, we join it to the background across a band of original tetrahedra that touch a vertex of the transferred volume. Each face shared with that volume keeps its triangulation. Each face shared with the distant joint mesh keeps the joint triangulation. Faces in between retain the joint triangulation when their boundary edges match. Otherwise, straight segments on their three edges are joined to the original face center. We join these face triangles to the original tetrahedron center. There are no interface boundary conditions or duplicate fluid faces. The same band reconstruction on the original joint grid tests how much this operation alone shifts the measured forces.

We check tetrahedron orientation, connectedness through faces, total exterior and port areas, fluid volume and the coordinates of every copied tetrahedron. A second calculation checks patch areas, normals and centroids in physical space and integrates the independent full-channel section flows. The primary force is the signed weak wall reaction. The second estimate is the integrated normal stress under the solver's vector-Laplacian convention. An independent calculation from the exported fields checks its pressure and normal-velocity gradient. The applied pressure gauge, viscosity, no-slip walls, solver and force convention are unchanged. The study counts four patches from one fixed model slit.

## Reproduce

Use a new working directory. From the repository root run the following commands with the science environment and the installed FEniCSx environment. All four reported patches are required to pass individually. The pressure-refined and joint source meshes must be available in their checksummed data-drive archives.

```bash
P=archive/study-reviews/2026-12-04-matched-lip-routes
S=$(mktemp -d)
F=/home/sji/miniforge3/envs/fenicsx-env/bin/python
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
"$F" "$P/make.py" "$S"
"$F" "$P/solve.py" "$S" r0 r1
"$F" "$P/score.py" "$S"
```

## Checking that the join preserves the pressure-driven flow

The original construction replaces the interior subdivisions in its transition band. The first same-grid control showed a large change in channel resistance. We therefore prepared two sensitivities. One moves the band outward so that the outermost radial strip of the first axial slab is shared at each end. The other keeps the original joint elements in each narrow-band parent, shrunk towards its center by a factor of 0.96. On each parent that keeps 88.47% of its volume in an affine copy of its previous grid. For the thin shell between the copy and the fixed parent faces, corresponding triangles form triangular prisms. Where the face triangulation changes we join its two faces and three matching edge strips to a common interior point. Physical wall and port positions remain fixed. All shared faces and mesh volumes undergo the same geometry checks as the primary comparison.

The additional channel-flow comparison is separate from conservation within a single solve. Positive flux at 48 sections and equality of dissipation with input work can hold on a mesh with substantial resistance error. After observing that problem on the original join control, we require less than 5% control flow change relative to the original joint grid and less than 5% cross-route flow change relative to R2 as safeguards for using the forces.

```bash
"$F" "$P/make.py" "$S/wide" 35
"$F" "$P/make.py" "$S/fine_join" --thin
# For a chosen sensitivity, use an empty directory on a drive with space for factor storage.
case=fine_join
"$F" "$P/sensitivity.py" "$S/$case" "$scratch" 0
"$F" "$P/sensitivity.py" "$S/$case" "$scratch" 1
```

## A join that preserves the original elements

The two narrow wedges meet the rest of the slit on one planar internal face at either end. We intersect the existing triangles from the two routes on these internal faces, place a shared triangle mesh over the intersections and split only the original tetrahedra incident to a divided face or edge. Around the left interface the 3,516 R2 faces and 600 joint faces produce 16,014 triangles. On the right, 3,606 and 600 produce 16,432. The exterior geometry stays fixed. This subdivision never replaces a set of original tetrahedra by a coarser volume.

Three pressure solves isolate the effects of this change. One keeps the R2 interior and exterior, one keeps the joint interior and exterior, and one pairs the R2 wedges with the joint exterior. Both comparison grids have exactly the same elements in the wedges, down to the new interface subdivisions. We independently count shared tetrahedra by matching all four vertex coordinates. Each untransplanted grid supplies its own force and flow control relative to its archive. This comparison can test how much of the force discrepancy persists on distinct exterior grids after matching the local discretization. It cannot identify the separate contribution of changing the axial, width or depth spacing.

```bash
"$F" "$P/overlay.py" "$S/overlay"
"$F" "$P/run_overlay.py" "$S/overlay" "$scratch_interface"
```
