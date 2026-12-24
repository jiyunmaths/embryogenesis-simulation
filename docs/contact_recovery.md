# Prospective strong-contact relaxation and perturbation assay

This is a new passive-mechanics study following the [completed contact calibration](contact_calibration_assessment.md). It does not extend or reclassify that panel. The question is whether the favorable finite-time pair energy at adhesion amplitude $A=32$ and repulsion $r=3$ corresponds to a reproducible, locally restoring pair state.

## Fixed scope and schedule

Use grid 160, interface width 0.0425, surface coefficient 2, mobility 2, target radius $R=0.2$, volume stiffness 12, and the existing physical timesteps 0.001875 and 0.0009375. Reconstruct the six accepted source endpoints at $t=3$: two doublet preparations (originally tangent or overlapping) and their isolated controls, at both timesteps. Validate the source hashes, fixed configuration, phase precision carry, physical clock, and newly computed observations before advancing.

| Paths | Number | Schedule |
| --- | ---: | --- |
| Undisturbed doublets | 4 | Continue from $t=3$ to $t=21$; save a complete passive checkpoint at $t=15$ |
| Isolated controls | 2 | Continue from $t=3$ to $t=21$, with the same checkpoint time |
| Compressed doublets | 4 | Load the corresponding $t=15$ checkpoint, compress once, evolve to $t=21$ |
| Separated doublets | 4 | Load the corresponding $t=15$ checkpoint, separate once, evolve to $t=21$ |

There are **14 deterministic paths and seven timestep pairs**, not 14 independent histories. Division, growth, chemistry, polarity and material feedback are disabled. The full-ligand policy for chemical studies remains unchanged. Horizons and thresholds are fixed before execution; there is no adaptive extension to obtain a favorable result.

The undisturbed $t=15$–$21$ continuation is the time-matched sham reference for its own preparation and timestep. A zero-displacement checkpoint reconstruction must reproduce an undisturbed continuation exactly in the short qualification test. This avoids computing an identical sham trajectory twice. Perturbations still run if the source has not passed the equilibrium screen; recovery toward a moving reference is reported separately from equilibrium.

## Controlled displacement

Translate each cell by one grid voxel along their separation axis, in opposite directions. Shift **both** the visible float32 phase and float64 precision-carry arrays. Newly exposed boundary voxels are zero-filled. No fractional interpolation, projection or additional noise is applied.

At this grid, $\Delta x=0.014$. Moving each cell changes the separation by $\pm 2\Delta x=\pm0.028$, or $\pm0.14R$. This is a finite mechanical displacement, not an infinitesimal perturbation or a simulated biological force pulse. Compression and separation have opposite signs; neither changes the target volumes or material parameters. Record the displacement, occupancy-volume loss, centroid shift and injected energy. Reject the preparation if relative discarded occupancy exceeds $10^{-10}$ or centroid displacement error exceeds $10^{-8}R$. A zero shift copies the complete phase state exactly.

## Observation and numerical qualification

Observe every 0.15 model-time units. Assess complete five-observation windows $t=14.4$–$15$ and $t=20.4$–$21$. Save phase/carry checkpoints at all doublet observations in those windows, reusing the main $t=15$ checkpoint and $t=21$ endpoint. This permits independent field comparisons throughout each window without storing every trajectory frame.

Retain the previous numerical gates: finite fields, zero clipping, occupancy-volume error below 5%, connected $\phi\geq0.5$ cores, occupancy-equivalent radius at least four voxels, boundary occupancy below $10^{-8}$, and interface-width/grid-spacing ratio at least 2.25. Apply volume, radius and clipping checks every step. Timestep-pair effective-field discrepancy must be at most 0.01, relative volume discrepancy at most 0.005, centroid discrepancy at most $0.01R$, and phase-peak discrepancy at most 0.01. Check both source and endpoint states where applicable.

Use the frozen, previously qualified passive Numba kernel, two threads per worker, with single-thread BLAS. This new study has its own immutable registration and a bounded engineering check: exact source-observation reconstruction, eight-step native/Numba comparisons on unperturbed and displaced fields, and exact checkpoint/no-displacement continuation. The earlier backend authorization is not rewritten to expand the completed study.

## Separate physical questions

**Candidate equilibrium.** Keep the physical phase-field RHS threshold at $10^{-4}$, on both visible and carry-reconstructed representations throughout the complete late window. Require less than 1% drift in volume, phase peak, separation and energy. Individual high-phase interiors must remain present and connected, with no overlap between $\phi\geq0.9$ cores. High-core loss is a physical outcome to report, not a reason to hide an otherwise numerically valid run. A finite screen is not proof of asymptotic equilibrium.

**Common state.** Compare the two preparations at the same timestep throughout each late window. Require separation and contour-gap differences at most $0.01R$, total-energy difference divided by twice the matched isolated-cell energy at most 0.001, and maximum effective-phase difference at most 0.01. Keep cell labels and coordinates fixed; do not align or permute states after seeing the results.

**Recovery.** Compare each displaced path with its own undisturbed reference throughout $t=20.4$–$21$, using the same geometric, energy and field limits. Also report at least 90% contraction of the initial separation discrepancy. The absolute separation tolerance is already more restrictive for this perturbation size, so contraction is not independent evidence.

**Finite stationary bound-pair candidate.** Require candidate equilibrium at the $t=15$ sources and at the $t=21$ sham and displaced states, common-state agreement, recovery in both directions, and negative excess pair energy relative to continued isolated controls. The energy advantage must exceed five times the paired-timestep discrepancy throughout the assessed window. This is a numerical resolution screen, not a confidence interval or a global-minimum proof. Report late settling at $t=21$ separately if the $t=15$ sources were not stationary.

Both timesteps must support the corresponding classification. Disagreement is unresolved; failure to recover at both timesteps means **not recovered by $t=21$**, not proof of instability or the absence of binding. Grid-160-only continuation does not establish spatial convergence or an experimental contact-tension law.

## Execution and audit

The data destination is `/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/contact-recovery-20261107`. Use two low-priority workers, two Numba threads each, a 400% CPU quota and a 12 GiB memory cap. Verify the completed source protocol, final audit and backend qualification before preparing the new root. Pin the new design, configuration, source files, tests and engineering evidence. Never overwrite an existing case or resume an incomplete one silently.

An independent saved-field audit follows all paths. Numerical acceptance, finite recovery, late settling, and a stationary bound-pair candidate remain separate outputs. No new cell-identity, sorting, embryo-axis or developmental-history claim follows from this assay alone.
