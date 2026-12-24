# Early cavity filling and inner-lineage coverage

Half filling preserved more descendants of the original inner cells than full filling near 450 pL in both histories and at both timesteps. At the finer timestep, every original lineage had at least one exposed descendant by that volume, including in the half-filling arms. The extra division alone gave no original lineage complete coverage at either timestep.

## Comparison

The pump activates at t = 9.125. All arms first record liquid at the 32-cell stage, at t = 9.375 with timestep 0.125 and at t = 9.3125 with timestep 0.0625. The arms compare full filling at 64 cells, full filling through an extra division to 128 cells, and half filling through the same extra division. Histories 1313 and 1314 were the first two with enclosed archived coarse 64-cell controls. The fine 64-cell controls and all division arms were run anew. The original inner cohort is taken at the first saved 32-cell frame before liquid appears. See [the registered protocol](early_clock_lineage_protocol.md).

A cell counts as inside when its exterior wall measure is at most `1e-7` in model units. A lineage is fully covered when all extant descendants are inside at the matched frame. A sustained exposure requires at least one model time unit of consecutive saved frames with an exposed descendant. The continuous coverage readout requires all descendants to stay inside at every saved frame after the 32-cell anchor.

## Matched results near 450 pL

Both division arms have reached 128 cells. The largest within-comparison volume spread is 1.37 pL. Each matched frame has a single cavity containing all recorded liquid.

| History | Timestep | Arm | Time | Cavity (pL) | Inside cells | Original lineages fully covered | Original lineages with any inside descendant | Inside descendants of original cohort |
|---|---:|---|---:|---:|---:|---:|---:|---:|
| 1313 | 0.125 | 64 full | 25.7500 | 451.496 | 1 | 0/12 | 0/12 | 0/24 |
| 1313 | 0.125 | 128 full | 25.7500 | 451.496 | 0 | 0/12 | 0/12 | 0/48 |
| 1313 | 0.125 | 128 half | 42.0000 | 450.997 | 15 | 0/12 | 6/12 | 13/48 |
| 1313 | 0.0625 | 64 full | 25.7500 | 451.496 | 1 | 0/12 | 1/12 | 1/24 |
| 1313 | 0.0625 | 128 full | 25.7500 | 451.496 | 0 | 0/12 | 0/12 | 0/48 |
| 1313 | 0.0625 | 128 half | 41.9375 | 450.130 | 10 | 0/12 | 6/12 | 9/48 |
| 1314 | 0.125 | 64 full | 25.7500 | 451.819 | 0 | 0/8 | 0/8 | 0/16 |
| 1314 | 0.125 | 128 full | 25.7500 | 451.819 | 0 | 0/8 | 0/8 | 0/32 |
| 1314 | 0.125 | 128 half | 42.0000 | 451.158 | 18 | 2/8 | 5/8 | 12/32 |
| 1314 | 0.0625 | 64 full | 25.6875 | 450.087 | 0 | 0/8 | 0/8 | 0/16 |
| 1314 | 0.0625 | 128 full | 25.6875 | 450.087 | 2 | 0/8 | 2/8 | 2/32 |
| 1314 | 0.0625 | 128 half | 41.9375 | 450.291 | 12 | 0/8 | 5/8 | 11/32 |

In 1313, the same six lineages retain an inside descendant with half filling at both timesteps. In 1314, the count is five at both timesteps and three of those lineages are shared. The two fully covered 1314 lineages at the coarse timestep are `10100` and `11011`. Only `11011` stayed covered continuously through the match. Both had exposed descendants at the finer timestep. Eleven of the 12 arms register sustained exposure of every original lineage by the match. The coarse 1314 half-filling arm registers sustained exposure in seven of eight. At t = 44, the fine half-filling arms still have descendants of five original lineages inside in each history, with zero fully covered.

## Earlier volumes and interpretation

The 128-cell division wave finishes at t = 24.625 in the coarse runs and t = 24.5625 in the fine runs. At that stage the half-rate cavities contain 209–210 pL and the full-rate cavities 419–421 pL. At the 270 and 330 pL matches, the full-rate division arm has only 84 and 100 cells, respectively. Half filling retains complete coverage of one or two original lineages at 270 pL in every comparison. By 330 pL the corresponding range is zero to two.

The 450 pL match shows that cavity volume and final cell count alone cannot explain retention in these two histories. Half filling changes the expansion history, including the volume present while cells divide and the time available for rearrangement. At the matched volume the half-rate embryos are about 16 model time units older. The comparison establishes partial positional retention under that schedule. The exact descendant count and complete coverage are sensitive to the timestep.

## Verification

All four matched comparisons pass the solver, water, ligand and enclosure checks. Each three-arm set agrees before filling on ancestry, interior status and water. The independent recount agrees with the registered scorer on volume selection, lineage coverage and sustained exposure. The raw records, `registration.json`, `summary.json`, `independent_recount.py` and `independent_recount.json` are in `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/early-clock-lineage-v1/`.
