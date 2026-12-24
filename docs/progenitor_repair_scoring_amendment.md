# Progenitor depletion and recovery scoring amendment

November 22, 2026. Recorded during the registered run, before inspecting any of its numerical outcomes. The output directory and case filenames had been seen. The simulation, initial pools, interventions, sham controls, eligibility for each operation, marker thresholds, follow-up and solver gates remain those of [the registered protocol](progenitor_repair_protocol.json). The original pooled R4 and its forecast remain on record. This amendment specifies the primary interpretation and a quantitative replacement for that pooled readout.

## Does a tagged cell replenish the depleted state?

The primary tests remove two GATA6-high cells or two NANOG-high cells from a 16-cell preparation in the identical-kinetics arm. Tag each surviving cell classified as coactive immediately before depletion. Compare its final class with the same cell in the unperturbed sham. A directional success requires at least one tagged cell to enter the depleted class, none to enter the opposite class, and a stable matched sham. Report each direction separately among feasible operations with at least one surviving tag. Keep the registered 75% criterion for each direction. Also report the paired count that succeeds in both directions among preparations eligible for both. Cells in this model's coactive band are the operational counterpart of double-positive cells.

Report all tagged cells by final class, and any switches of previously single-high cells separately. Repeat the same readouts for the heterogeneous ERK-gain arm and the four-cell perturbations as secondary comparisons. Additions of one lineage test response to a relative excess and remain separate from lineage removals. Removal of coactive cells is a neutral control for the immediate single-high lineage share.

## How close does the population return?

For each feasible operation, let f be NANOG-high / (NANOG-high + GATA6-high) among all cells present. Use the end share in the matched sham as the target, the immediate post-operation share as the starting point and the treated end share as the outcome. For stable shams the target equals the operation-time share. Require a defined share at all three times. Score these quantities even when there is no tagged cell so the capacity of the whole population remains visible.

- Report median absolute starting and final gaps in percentage points, median paired reduction, and counts closer, equally far and farther. Keep each arm, operation and size separate. Use integer ratios to resolve equality exactly.
- If the immediate gap is positive, report the median fraction of that gap closed, (starting gap − final gap) / starting gap. One is exact recovery, zero is no improvement in distance and negative values indicate deterioration. Count exact recoveries and crossings of the sham share separately. Crossing the target can still reduce the distance to it.
- If the starting gap is zero, report how many keep the sham share and how many move away. Exclude them from fraction-closed and strict-improvement denominators. Exclude undefined shares explicitly. For context also report the distance between the complete N/G/coactive/other fractions and the sham (half the sum of absolute differences), using every cell.

The unit is a preparation under one operation. There are 24 noise histories reused at three initial spreads. Report the spread breakdown and paired histories, without treating cells, operations, solver repeats or the 72 spread–history combinations as independent experiments. The fraction restored is an effect size with no new pass threshold. The depletion assay traces a cell's contribution under these model conditions. Necessity or an experimental prediction would require additional controls or data.

## Verification

Confirm completion and input pins. Reconstruct operation-time tags, kept-cell identities and all band counts from saved states and the prescribed removal rule. Compare with the runner's rows and check every saved sample in the final 100 model units for stability. Report any failed registered gate and describe the corresponding limits before interpreting the trajectories. Preserve the original score and any divergence from the amended score.
