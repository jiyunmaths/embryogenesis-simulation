# Short moving-cap mechanics screen

The mechanics runs completed, and their per-frame safety and absolute-comparison screens passed. The study **failed both prespecified response-relative mesh gates**: the contact-area response to the same 5% axial stretch differs by about a factor of two between the two meshes. Therefore the result does not qualify the moving mechanics for a small deformation response or for coupling to chemistry.

## Test and outcome

The [registered protocol](rim_moving_balanced_cap_protocol.md) used a manufactured two-cap equilibrium, with free-surface tensions 1 and interface tension 1.2. The analytic spherical caps satisfy the continuum contact-rim vector balance. The sampled polyhedral rims retain a finite facet error; they are different approximations of the same smooth geometry. A conforming shared disk replaced the earlier central fan. It used triangular-lattice interior vertices and Delaunay triangles whose minimum initial quality was at least 0.687. The disk was not constrained to remain planar during motion.

We ran an unperturbed control and a 5% axial stretch at 16- and 32-sector resolution, with two fixed maximum timesteps. Because the stretch changes each cell's volume by 5%, this is a **shape-and-volume perturbation**, not an isolated shape perturbation. Each discretization conserves its own starting volumes. Each of the eight paths reached the common time `1/128` using `dt=1/512` or `dt=1/1024`, without backtracking.

The table shows final contact-area change relative to that path's starting area and the paired stretch-minus-control effect. Values use the finer timestep; the other timestep gives practically the same numbers.

| Rim sectors | Unperturbed fractional area change | Stretched fractional area change | Paired effect |
|---:|---:|---:|---:|
| 16 | `+6.56e-6` | `−7.64e-5` | `−8.30e-5` |
| 32 | `+3.93e-6` | `−1.66e-4` | `−1.70e-4` |

The difference between the two paired effects was `8.72e-5`, about **105% of the smaller effect**. The preregistered limit was 50%; both timestep versions fail. The effect exceeds the declared `1e-6` response floor. Its timestep discrepancy was `3.89e-8` at 16 sectors and `2.22e-7` at 32 sectors, satisfying the response-relative timestep checks. Absolute cross-mesh area-change differences, though below their declared limit of `2e-4`, were too large compared with the measured effect. This is why the signal-relative check matters.

The fractional energy loss ranged from `2.12e-7` to `2.60e-6` across the eight paths. The largest difference in energy-loss fraction across the two timesteps was `1.43e-9`; across the two meshes it was `1.05e-6`, below the respective `1e-6` and `1e-5` absolute limits. This short interval is not a finite-time or asymptotic convergence demonstration, and absolute acceptance on these small values should not obscure the failed relative-response gate.

Initial raw facet rim RMS for the unperturbed control fell from `0.2465` to `0.1172` with refinement, as expected from the earlier static screen. It changed only slightly over the short interval. The stretched meshes started at `0.2822` and `0.1544`, respectively; their final RMS values were `0.2819` and `0.1537`. These are facet-based estimates, not direct continuum contact angles. Neither the origin of the residual response nor the complete reason for its spatial sensitivity has been established.

## Numerical checks and limits

All 48 accepted steps and 56 saved initial/accepted frames passed the declared path gates: energy accounting and nonincrease, volume conservation, minimum triangle quality, positive geometry and sampled-frame intersection checks. Worst reported volume error was `1.19e-14`; the minimum accepted triangle quality was `0.3183`. No clipping, symmetry projection, contact rearrangement, chemistry, or division was applied. The nonlocal intersection check is performed only on saved frames and does not rule out an intersection between them. The runner catches step failures but does not checkpoint the current path if initialization or an audit raises an unexpected exception; all eight paths completed here, but failure recovery must be hardened before longer runs. Positive mesh quality on these two fixtures is not a proof of shape-regularity over an unlimited refinement sequence. The per-path timestep comparisons use identical starting meshes, whereas the cross-mesh comparisons have distinct starting polyhedral geometry and targets.

The [runner](../benchmarks/rim_moving_balanced_cap.py) and [focused fixture tests](../tests/test_rim_moving_balanced_cap.py) accompany all eight trajectories, each accepted-state array, frame audits, attempts, clocks, parameters and source pins in `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/rim-moving-balanced-cap-v1/`. `result.json` SHA-256 is `24dfd6f5865ebb4d4340be2221c3f0c1034da2a4f202ba8307a7272ebc5aa057`. All eight fixture and earlier force tests passed. The [independent audit](../archive/study-reviews/2026-11-15-smooth-young/rim-moving-balanced-independent-audit.json) reconstructed all eight saved paths and 48 steps, including the sampled-frame intersection checks, and confirmed that both response-relative mesh gates failed (discrepancies `1.053` and `1.051` times the smaller effect, versus the `0.5` limit).

A relevant next step is to diagnose spatial error in the measured perturbation response, with a declared additional resolution or a controlled refinement of the same fixture, before choosing a correction. It would be premature to attribute the mismatch solely to the contact rim, or to use the current test as evidence for biological deformation or tissue organization.
