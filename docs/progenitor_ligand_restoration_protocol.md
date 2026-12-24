# Can restoring ligand recover the GATA6-high state after a partial reduction?

Registered November 23, 2026 before computing any restored trajectories. Use the settled 87.5%, 75% and 100% dose checkpoints of all 23 post-pulse tags (13 histories) in the [ligand retention study](progenitor_ligand_retention_assessment.md). A percentage refers to the final extracellular ligand concentration of that tag's intact-control preparation. Preserve the entire intracellular state, gain, kinetic parameters and tag identity. Restore ligand by a single step, without restarting the intracellular signaling clock or changing ERK activity at the step.

## Paired copies

For each of the two reduced doses, restore one copy to 100% and keep a matched copy at the reduced dose. Continue a never-reduced copy at 100%. Apply these operations to the previously GATA6-high copy of each tag and to its two matched copies from the intact and NANOG-depletion trajectories. This gives 15 paths per tag. The 87.5% primary comparison follows the 17 previously GATA6-high copies that settled outside the three marker classes; also report the four still GATA6-high and the two that had become NANOG-high. At 75% all 23 had become NANOG-high. Pair each tag across the two depths and report contributing histories.

## Recovery criteria

Count GATA6-high recovery when a copy outside that class at restoration settles GATA6-high. Report maintenance separately for those already GATA6-high and tabulate all marker endpoints. For each restored GATA6-high endpoint, measure the first sampled time from which it stays GATA6-high. Also test recovery of the original continuous state: the maximum absolute difference from the tag's own four pre-reduction concentrations, normalized componentwise by the model bounds, must be ≤1e-6. Compare the formerly GATA6-high copy with its two matched copies at the restored common input. Compare the three groups using descriptive counts; cells within a history share a preparation.

## Verification

Use the qualified parent BDF endpoints as identical starts for both solvers, verify the parent Radau checks, marker labels, input levels, tag identity and data hashes. Reuse the parent BDF/Radau implementation and its tighter retry. Sample every 0.5 model units through 100 and then every five. Require trajectory agreement ≤1e-6 normalized units, identical terminal classes and two settled final 100-unit windows ending 200 units apart. Normalized spans and rates must be ≤1e-6 and physical bounds respected to 1e-9. Each reduced-dose hold and never-reduced control must retain the starting class and concentrations within 1e-6. Confirm the four-component restoration call and sampled recovery time in both solvers. Keep any discordant case unresolved. Independently reconstruct classes, recovery, paired comparisons and controls from the arrays. The test measures reversibility after the reduced-dose states have settled, under one restored ligand level.
