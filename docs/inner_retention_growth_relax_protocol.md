# Can smaller growth updates or faster relaxation preserve the inner cell mass?

Use histories 1313 and 1314, the same corrected-polarity radial division rule, the same division batches through 128 cells, native full-rate early pumping, and the same 0.125 outer timestep. Start from each zygote and run to time 27. Use the archive-matched full-rate runs as controls. They have no original inner descendants fully inside at 450 pL. A comparison at the same model time is a secondary view.

| Arm | Mechanics at each wet outer step |
|---|---|
| Control | One growth update and one guarded relaxation at the native nominal step size |
| Smaller growth steps | Interpolate each water amount halfway between the native hydraulic endpoints. Advance growth, lens traction and relaxation over half a step there, then advance over the second half with the exact final water amounts. Use the native relaxation coefficient and the same total nominal relaxation time. |
| Faster relaxation | Keep the native growth update and perform two consecutive native-sized guarded relaxation passes at the same water volumes and envelope. |

Neither experiment alters the pump source, outer time grid, division schedule, ligand dynamics or rate of polarity updates. Smaller growth steps also split the traction update and refresh the gradient between relaxations. The midpoint is a linear loading approximation based on a single hydraulic call. Contact rebuilding, promotion, merging and ligand integration remain on the native clock. If the hydraulic update deletes a cavity body, perform that full update with the native mechanics to stay consistent with the new body roster. Count these steps. Count the extra relaxation passes that move sites and retain enclosure corrections and hydraulic flags. Two nominal passes do not prescribe twice the realized displacement.

## Scoring

Trace all descendants of the original strictly covered cells in the first dry 32-cell frame at time 9.125. The primary comparison is near 450 pL at 128 cells. Select frames bracketing the same target within 3.6 pL of the target and of one another. Require identical live address sets within a comparison. Score the number of original lineages with every descendant inside, the number with any inside descendant and the count of individual original descendants inside. Secondary reads are near 205 pL at 64 cells and near 270 and 400 pL at matched populations. Keep an unavailable match visible if a trajectory cannot supply a comparable frame around the target. Track one model unit of coverage around the main comparison to distinguish momentary coverage from persistence.

The dry prefix and chronological sequence of division batches must match the reference. Require the usual water and ligand budget checks and report the fitted cavity boundary and saved crossing checks. Report the stricter pre-move hydraulic crossing gate separately. The previous stage replay recorded a crossing flag in the 1313 full-rate reference and zero saved crossings. History 1314 passed both enclosure checks. Results are a two-history intervention test on the native outer clock.

Run `python -m benchmarks.inner_retention_growth_relax register`. For each history select `--arm growth2` or `--arm relax2` with the `run` command and the CUDA device assigned to that worker. The raw study files are written to `output/benchmarks/inner-retention-growth-relax-v1` on the project data drive.
