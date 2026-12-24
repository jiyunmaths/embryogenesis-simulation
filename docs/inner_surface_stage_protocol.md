# Where original inner cells reach the surface during early filling

Replay the standard early-opening histories 1313 and 1314 at the archived timestep of 0.125. For each history use full and half pump capacity, unchanged division orientation, polarity, tension, hydraulics, and gene dynamics. Both arms open at the same stage. Start from each zygote to reconstruct the same dry 32-cell state at time 9.125. Follow the original inner families through both division rounds to time 27. The runs are paired within history.

## Measurements

Capture cell addresses and exterior face area at the boundaries of the native mechanics operations.

1. Read the starting fit and the fit immediately after division. A dividing cell's post-division fit can include an enclosure correction if an explicit cavity would otherwise reach the outer surface.
2. Read the fit after rebuilding contacts for the divided cells. This operation can promote a lens to an explicit cavity or merge cavities.
3. Read the geometry in place before growth and record the new water target. The hydraulic update advances water and pressure using the existing geometry. A collapsed cavity is removed from the geometry at the next fit.
4. Read the first geometry fit after carrying sites with the expanding envelope and applying lens traction. Read any additional fit that moves an exposed cavity back inside.
5. Read the fit after the guarded relaxation, then the final fit after contacts are rebuilt again.

Use the model's operational definition of an inner cell, exterior face area at most 1e-7 in raw geometry units. Retain continuous exterior area in square micrometres. Sum explicit cavity–cell face areas for each cell. Before there is an explicit cavity, that sum is zero by definition. Contact lenses lack cell-to-fluid faces in the fitted geometry. Use cell volume divided by exterior face area as an outer-layer thickness proxy, in micrometres, where the cell has exterior area above the inner cutoff.

Attribute a newly exposed daughter to the stage where her exterior face first appears relative to her mother. Record transient exposure during a step separately from exposure held through the final fit. Score a sustained loss when a previously fully covered original family has at least one exposed descendant at each saved time for at least one model time unit. Record the transition that starts the final uninterrupted incomplete-coverage spell within the onset step. The exposed cell can change during a family-level spell. At each milestone, also trace each exposed descendant's current exposure back through its ancestors until its last gain of exterior surface. Several descendants can share one onset.

## Checks and interpretation

The instrumented geometry must reproduce the archived addresses, NANOG/GATA6 profile labels, inner flags and crossing flags at every completed step. The maximum difference in archived water is 1e-5 pL. Require the native water and ligand budget checks. The strict enclosure gate also includes the native hydraulic crossing counter, which covers the pre-move geometry as well as saved frames. A crossing in an otherwise archive-matched run is reported alongside the stage measurements and fails strict enclosure. Raw stage rows are streamed as a recoverable trace. Early scoring from those rows is provisional until the replay and archive checks finish.

Compare the onset stages within each trajectory, and compare the arms at the first 64-cell frame, first 128-cell frame and time 27. These times match chronological age and cell count, while the fill volumes differ. The first growth fit combines expansion, site displacement due to lens traction, and geometric refitting. Assigning onset to that boundary locates the event in the update. Separating the contributions of those three operations requires a perturbation. The experiment inspects the coarse-timestep path. The saved fine-step trajectories can check the age and volume of exposure onset, but lack the within-step geometry.

## Replay and scoring

Use `python -m benchmarks.inner_surface_stage_replay --seed 1313 --arm full` with the selected CUDA device. The two histories use the same command with `--seed 1313` or `--seed 1314` and `--arm full` or `--arm half`. Each worker records a native-solver and reference audit with its raw trace. Run `python -m benchmarks.inner_surface_stage_score <study-output-folder>` after all four recordings exist. The scorer checks the archived-trajectory match and reports strict containment separately.
