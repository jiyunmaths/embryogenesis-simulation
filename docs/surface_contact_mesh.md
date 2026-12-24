# Cartesian mesh refinement of the 2× surface-tension candidate

Registered before production, 2026-11-08 UTC. This is a numerical mesh-robustness
test of the experimental three-phase doublet, not a developmental cohort or a
replacement of the production mechanics backend.

## Question and fixed panel

Does the accepted 2× free-surface-tension doublet remain stationary and recover
the registered elliptical perturbation on a finer Cartesian grid?

Run four new paths at spacing 0.0105 (120 × 120 × 160 voxels), using stretch
1 or 1.08 and timestep 0.0009375 or 0.00046875. Compare each path with its
accepted spacing-0.014 counterpart (90 × 90 × 120). Keep the physical domain,
interface width 0.0425, target radius 0.2, volume stiffness 48, mobility 2,
surface/contact coefficients and supplied-cap initialization unchanged. Each
initial field is volume-matched independently. There is no baseline rerun,
parameter fitting, or extension beyond time 30. Record every 0.3 time units;
save complete phase fields at all eleven samples in the late window [27,30].

The existing float64 PyTorch/custom-CUDA solver and worker are reused without
editing pinned sources. Independent NumPy checks run on the actual refined grid
before production and on each saved endpoint: eight steps, maximum phase error
≤1e-10 and exactly matching reconstructed-GPU restart. Both timesteps and both
preparations are checked in preflight. One GPU worker runs sequentially.

## Acceptance, fixed before observing refined trajectories

- Retain existing per-path gates: relative volume error ≤0.05, boundary
  occupancy ≤1e-8, simplex error ≤1e-12, phase undershoot ≤1e-14, and no sampled
  energy increase exceeding 1e-10. CPU/GPU and restart checks must pass.
- Paired timesteps: throughout the late window, maximum phase difference ≤0.01,
  relative volume discrepancy ≤0.005, separation/radius discrepancy ≤0.01 and
  resolved contact-angle difference ≤1 degree.
- Matched meshes: throughout the late window, maximum phase difference ≤0.03,
  relative volume discrepancy ≤0.005, separation/radius discrepancy ≤0.03,
  resolved contact-angle difference ≤3 degrees and ellipticity difference
  ≤0.005. These are bounded agreement criteria, not a fitted convergence order.
- Evaluate phase differences after trilinear interpolation of the refined
  field onto coarse cell centers, with no extrapolation. This is a comparison
  operator, not conservative transport; compare volumes independently on each
  native grid. No alignment, rotation or amplitude fitting is allowed.
- On both meshes require intact cell cores, resolved late-window angles and
  projected stationary rate ≤1e-4. Perturbed preparations must meet the existing
  initial ellipticity ≥0.05, late ellipticity ≤0.01, ≥90% contraction and
  azimuthal angle spread ≤1 degree. Refined perturbed/unperturbed late fields
  must agree within 0.02, separation/radius within 0.02 and angle within 1 degree.

The machine-readable [configuration](surface_contact_mesh_config.json) carries
all limits. Source hashes, source-artifact hashes, tests, binary and GPU
qualification are pinned before launch. The final audit reconstructs every
saved refined late field and verifies all expected samples and comparison
pairs. Stop on a numerical failure; record a physical/mesh failure without
changing parameters or thresholds. No implicit restart or output overwrite.

## Interpretation

A pass supports bounded mesh robustness for this supplied doublet and one
elliptical perturbation. It does not establish formal convergence order, general
3D stability, spontaneous symmetry breaking, experimental calibration or
developmental cell identity. A failure identifies a resolution or relaxation
limitation to resolve before transport coupling or biological claims expand.
Both the baseline and candidate recovered ellipticity in the preceding audit;
recovery is not evidence unique to the 2× tension setting.
