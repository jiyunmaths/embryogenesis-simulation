# How the fixed-slit comparisons were made

The source is the fully archived level-4 fluid mesh from the [previous fixed-wall experiment](../2026-12-04-conservative-slit/assessment.md). All intervals use exactly the same t=16 piecewise-planar wall, two open ports, no-slip condition, viscosity, pressure tractions, finite element spaces and penalty. Each level solves the three-dimensional viscous flow equations again. The mesh transfers no velocity or pressure values as boundary data. We use the previous fields only to choose edges for refinement.

For an interior face of area vector **A**, integrate its normal flow as **A** dotted with the mean of its three vertex velocities. The marking weight is the absolute pressure jump across the face times the absolute integrated normal flow. Give half to each incident cell. A port uses its adjacent pressure trace and the specified pressure traction. Mark at least 65% of the total weight separately on both halves. In each selected tetrahedron, bisect every edge crossing the midpoint of its axial extent and split all incident tetrahedra on the same edge. This leaves every boundary triangle on its old face. The mesh weights rank pressurized conducting regions. Their sum is neither a measured pressure difference nor the viscous energy dissipated.

The flow estimate is the average of the two signed axial port integrals. For the refinement test divide its change by the magnitude of the preceding estimate. An independent verifier uses archived cell fields in original vertex order to repeat both port and all 48 cut integrals. It reconstructs the face-connected components, oriented element volumes and total boundary area. Checks also cover power and the two separate port areas. The strict relative tests stay active even near the earlier absolute reporting floor.

To locate the losses, intersect 43 interior planes with the tetrahedra, using closely spaced planes at both ends. The area mean of the element pressures weights a stagnant region as heavily as a flowing region of equal area. A second measure integrates pressure times axial velocity over the section and divides it by net flow. It emphasizes the fluid carrying flow and is signed if a section includes local reverse flow. The applied end conditions prescribe total normal traction. A fluid pressure trace at a port need not equal the nominal reservoir pressure. Neither section measure alone decomposes the entire 1 Pa load.

## Reproduce from a clean directory

Run from the project root with the FEniCSx environment used for the parent study. The CPU solve is serial. The scientific Python environment is sufficient for the independent checks and plotting.

```bash
D=archive/study-reviews/2026-12-04-axial-slit
A=/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks
S=$(mktemp -d)
cp "$A/blastocyst-conservative-slit-v1/end3_4_mesh.npz" "$S/level0_mesh.npz"
F=/home/sji/miniforge3/envs/fenicsx-env/bin/python
P=/home/sji/miniforge3/envs/deeplearning/bin/python
export UCX_TLS=self OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
"$F" "$D/ladder.py" "$S"
"$F" "$D/extend.py" "$S"
# For the registered level-5 memory ceiling in this run
"$F" "$D/storage.py" "$S"
# Only if local disk was limiting and the matched control passed.
# Use an empty factor directory on a volume with sufficient free space.
"$F" "$D/storage.py" "$S" "$A/.blastocyst-axial-slit-v1-factors"
"$P" "$D/verify.py" "$S"
for file in "$S"/level*_flow.json; do
    level=${file##*/level}
    "$P" "$D/profiles.py" "$S" "${level%_flow.json}"
done
"$P" "$D/pressure_audit.py" "$S"
"$P" "$D/figure.py" "$S" "$S/pressure_and_flow.png"
```

The source mesh hash appears in the registered protocol. The raw archive retains each solved mesh, its velocity at the tetrahedron vertices, the element pressure, the measured rates, the pressure sections and the marking statistics. The report refers to synthetic time and lengths in the model coordinate system.

The registered broad check uses the same marked edges and 303,823-tetrahedron mesh with either storage mode. The [in-memory results](in_core_verification.json) preserve the original decision. The [storage check](storage_control.md) records why the in-memory calculation stopped and how its exact assembled system can be factored with temporary files.
