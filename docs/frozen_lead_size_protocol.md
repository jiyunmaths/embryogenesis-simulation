# Matched 4-of-8 and 8-of-8 development

## Intervention

Run the frozen coupled blastocyst configuration (`k2/layer_combo`, control) in histories 1501–1505 at `dt=0.0625` through `t=27`. The eight-cell stage begins at `t=4.5`. At the first subsequent integration boundary, `t=4.5625`, retain one daughter from each of the four preceding mothers. A SHA-256 hash of the history and mother address selects the daughter without using any measured marker or geometry. This balances the initial subsets across the four mothers and samples one subset per history.

The half-size arm retains the four cells' physical volumes, NANOG and GATA6 amounts, extracellular ligand per cell compartment, secretion and uptake capacities, polarity and commitment. Recenter their sites, scale the site spread by the cube root of their retained dry volume fraction, and re-fit the power cells in a dry envelope with that same radius ratio. This models a virtual reduction and compact fit at the eight-cell stage. The experimental dissociation and reaggregation process itself is outside the model.

All retained lineages divide on their original model clock. The original absolute-time and cell-count gates remain in force, so the reduced embryo reaches cell-count gates later. The dry radius and water-per-unit conversion follow the retained volume. Tensions, wall and membrane laws, physical seed radius, global pump cap, signaling and feedback settings keep their frozen values. The pump cap is a whole-embryo limit in this model, so its contribution to the size effect is part of this first comparison. The legacy resource-loading scaffold keeps its fixed reference radius.

The control comes from the five complete, registered full-secretion branches of the late-dose study. These branches use the untreated frozen model, including the original cell count and embryo size, and their stored scoring frames cover all three nominated ages. Each archived output and its registration are hash-checked. The half-size branches run with moving 3D mechanics and native live signaling on the same GPU as their paired control.

## Scoring

Compare the paired branches at `t=22, 24, 27`. The primary age is `t=27`, when the 8-of-8 control is at 128 cells and the 4-of-8 arm is at 64 cells. Count NANOG-high (EPI proxy), GATA6-high (PrE proxy) and unresolved cells among ICM-class cells. Count the same marker states among geometrically internal cells as a secondary readout. Report paired percentage-point shifts. Use a five-point band on each cohort-mean marker-fraction shift as a descriptive definition of stable proportions and show the individual histories.

PrE coverage is the summed cavity-face area of GATA6-high ICM-class cells divided by the summed cavity-face area of all ICM-class cells. Also report the area fraction of the entire cell-facing cavity, both areas separately, and total water in the cavities and smaller fluid pockets. Use the mean over the five history-level relative coverage changes. The geometry-only reference is a 20.63% relative drop, from halving PrE cell number at fixed per-cell facing area and scaling interface area by `0.5^(2/3)`. Use a five-percentage-point band around that reference as a descriptive comparison. Report missing cavity or ICM surface explicitly. Mark partial or numerically unqualified cohorts as such.

The five histories are the paired units. Apply the frozen ligand and water conservation tolerances and report any cavity solver flags and surface crossings. This single-clock comparison is an initial model prediction.
