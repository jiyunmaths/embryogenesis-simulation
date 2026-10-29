# Moving-neighbor withdrawal: numerical qualification

This is the next gate after the accepted finite, evolving-neighbor assay. It tests whether the live intervention is numerically reliable before a longer experiment asks whether distinct chemical states survive shape changes. It is not a new result about cell identity.

## Design

Three independent histories (1101–1103), their polarity-only mature t258 geometries, both qualified source clocks (dt=0.00375 and 0.001875), two prepared target states (low/high), and three contact schedules give 36 numerical paths. Selected target IDs remain 23, 15, and 15 respectively. Schedules are intact contacts, abrupt reduction to 1%, and a linear ten-unit reduction to 1%. Each qualification lasts six model-time units; the ten-unit ramp is deliberately incomplete. No persistence or endpoint-coexistence claim can be accepted from this screen.

Chemistry starts exactly as in the finite-neighbor assay: the settled untouched network state from the frozen response preparation, with the selected target replaced by its full-coupling low or high local equilibrium. This is an intentional chemical reset on a mature geometry, not uninterrupted development. Phase-field carry, mechanical state, polarity, lineage and random state are inherited from the qualified maintenance endpoint. Chemical arithmetic correction resets to zero because concentrations are deliberately replaced. Original checkpoints are never overwritten. Reactions still assume sustained biochemical activity; there is no finite nutrient budget.

## Intervention

At every step, measure physical contacts and volumes using the existing PyTorch/custom-CUDA backend. After the established geometric contact cutoff, multiply each target incident conductance in both directions by s(t). Rebuild Delta=(G-diag(G1))/V using current volumes. Neighbor-neighbor conductances remain measured normally. Chemical permeability changes do not directly alter contact geometry, adhesion, or the separate polarity alignment graph. Mechanics and polarity respond through the existing equations. The polarity-only branch has zero activity-dependent isotropic tension/adhesion contrast; chemistry can still affect polarity dynamics.

Store target ID, absolute origin, duration, and final scale inside every intervention checkpoint. A restored run must resume the same schedule rather than restarting the ramp. The new adapter subclasses the qualified backend; historical solver files are unchanged.

## Gates fixed before launch

* Every actual start: eight steps against independent NumPy development mechanics/geometry/chemistry, using the inherited prefix tolerances (phase and effective phase 2e-5; chemical log, polarity, relative volume and transport 1e-5).
* Exact GPU checkpoint restart at the prepared start and after three units, including eight continued steps and preserved intervention schedule.
* Every-step inherited physical limits: volume error below 5%, radius at least four voxels, no clipping, dilution amount error at most 2e-14. Positive finite chemicals; no new divisions or lineage/RNG changes. Boundary occupancy below 1% and connected cells at observations.
* Matched 0.15-unit observations: inherited homologous limits (chemical log 0.01, polarity 0.01, relative volume 0.005, transport 0.01), no unmatched cells or observation times. Conservative transport residual and row-sum errors below 1e-10.
* For every path, independent frozen DOP853/Radau controls with identical prepared chemistry, initial measured geometry, schedule, and six-unit horizon; maximum log disagreement below 1e-5. These are short controls, not the earlier 960-unit endpoints.

Stop on the first failed gate and preserve the failure checkpoint. No tolerance widening or automatic longer scientific run. Output status remains pending review after completion. Pinned inputs include the finite-neighbor acceptance, maintenance acceptance, original endpoint hashes, prepared chemistry sources, and all current Python sources. Use the previously qualified GPU UUID and CUDA binary.

## After qualification

Review actual-start and timestep errors, restart checks, physical validity, and moving-versus-frozen transients. Then register a longer matched window that completes the ten-unit ramp and provides a common post-ramp observation period. Report finite-time separation or convergence separately from stationary bistability. A successful mature intervention cannot establish formation from a zygote or autonomous biological identity.
