# Measuring water transport through the unloading junction

All four runs start from the same archived fine-mesh state at second 7. The largest refinement divides the first and last axial interval into thirds and the two intervals nearest each edge of the transverse section into thirds. The end resolution therefore improves in both the axial direction and across the narrow slit. The reference coordinates run from −1 to +1. The contacts, support, finite chamber pressure and thickness resolution are inherited. The refined meshes interpolate the saved surface. Each starts with the original two chamber volumes. The small resulting change in total geometric inventory is reported separately.

## What changed in the equations?

Consider the fluid in one tetrahedron. Its axial coordinates do not move. Its transverse width and height both change during a step. The determinant giving its volume is linear in those two coordinates separately. Its exact volume change therefore has a term proportional to the product of their changes. With start volume $V_0$, midpoint volume $V_m$ along the accepted vertex displacements, end volume $V_1$, and starting geometric rate $\dot V_0$,

$$
V_1-V_0=\Delta t\,\dot V_0+2(V_1+V_0-2V_m).
$$

The second term is the volume missed in the previous study. We calculate it from the two transverse velocities and signed axial edge differences, then independently check it using the three determinants. The fluid velocity and flux quadratures are defined on the start-of-step mesh. We put the geometric correction in the discrete incompressibility equations so that the measured integrated influx minus outflux pays for the actual change in fluid volume. It represents no new source of water. A sparse factorization is reused while the correction and the unilateral wall constraints settle. Pressure changes in the finite chambers and motion of the exterior stay explicit. The wall springs and stiffness terms use end-step wall positions to stabilize the smallest cells of the nonuniform mesh.

The previous continuous linear pressure basis alone did not guarantee conservation within each axial slab. We add an independent constant pressure test in each slab, dropping the redundant last one of each connected fluid component. A constant continuous pressure test supplies the overall balance. These constraints act on the full 3D Stokes and wall solve, so the local pressure reactions can change wall motion. No postprocessing step sets the output section rates equal.

## Which checks are independent?

1. Each chamber is advanced using the measured end flux and change in shoulder storage. We recalculate both volumes independently using middle-section flux and the two geometric half-neck volumes. This checks the implementation of a conservation property the solver enforces.
2. At every mesh section we integrate axial velocity over the triangular section faces. The exact change in storage between that section and the inlet is subtracted when comparing moving-wall fluxes. The stationary 1 Pa probe fixes every wall, so all section rates should be identical without a storage adjustment.
3. Independently, we cut halfway through **each** axial slab. No pressure constraint is placed at those planes. Each intersection is integrated with its share of the tetrahedron volume, its linear velocity and its reconstructed interior velocity bubble. The bubble is zero at mesh faces and generally nonzero at these internal cuts. This checks whether measured flow is locally reliable between the points at which the method enforces conservation. The 2% volume budget and the stationary 5% flow criterion test different quantities.

For a picture of closure we require loss of the continuous wet path plus no stationary pressure response. An isolated dry vertex, very small flux or a solver failure cannot satisfy that definition. A single surviving transverse sample at a port also cannot establish a resolved physical aperture.

## Reproduction

Run from the repository root, with SciPy, NumPy, Matplotlib, and the system METIS library. The standard direct sparse solver in `run.py` also runs the same equations without METIS. Use a fresh directory for each solver.
```bash
D=archive/study-reviews/2026-12-03-swept-neck
S=$(mktemp -d)
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
cp "$D/protocol.md" "$S/"
python "$D/checks.py" "$S"
python "$D/production.py" "$S"
python "$D/score.py" "$S"
```
The registration receipt hashes the complete inputs and model code. The second receipt records the linear solver ordering. The raw NPZ files contain the mesh coordinates, wall snapshots, the signed fluxes at every time step for mesh faces and halfway cuts, the resulting cumulative storage discrepancies, and all stationary flow probes.

## Saved arrays and diagnostic probe

All volumes and lengths are in µm³ and µm. A stationary end rate under 1 Pa also gives the numerical conductance in µm³/(Pa·s). The unit of replication is one synthetic junction.

| NPZ array | Meaning |
|---|---|
| `section_rate`, `cut_rate` | Direct surface integrals of moving fluid velocity on mesh planes and halfway planes. Rows refer to the interval ending at the saved time. |
| `slab_budget`, `cut_budget` | Actual storage change accumulated from the inlet to each plane minus its integrated net influx. |
| `probe_time`, `probe` | Stationary 1 Pa measurement. The first `len(x)` entries are mesh planes. The remaining entries are independent halfway cuts. |
| `h`, `r`, `e`, `shape_time` | Height, left and right rim widths, and outer widths at each saved geometry. |
| `trace` columns 0–10 | Time, chamber volumes (1–2), integrated gross and signed middle flux (3–4), relative total water residual (5), chamber residuals (6–7), largest cumulative mesh and halfway-cut errors (8–9), maximum instantaneous halfway-cut rate discrepancy (10). |
| `trace` columns 11–20 | Geometric cross-term verification and remapping residuals (11–12), final nonlinear iteration change in swept volume (13), number of iterations and factorizations (14–15), linear residual (16), most negative newly active normal reaction if any (17), continuous path indicator (18), dry interior sites and dry projected area (19–20). |
| `trace` columns 21–30 | Minimum outer seal margin (21), wet transverse sites at left and right (22–23), maximum port gaps (24–25), port areas (26–27), maximum gap anywhere (28), total neck volume without shoulders (29), summed finite-step volume correction (30). |

The additional [frozen sensitivity](frozen_protocol.md) leaves the same finest tetrahedral mesh in place. It constrains the velocity integral at one extra interior plane per slab and independently checks its two quarter planes. The added pressure multipliers act on the eliminated interior velocity bubbles as well as on the nodal velocities. Run `python "$D/frozen.py" "$S"` after the primary study. It only evaluates saved shapes. It cannot change the release trajectory.
