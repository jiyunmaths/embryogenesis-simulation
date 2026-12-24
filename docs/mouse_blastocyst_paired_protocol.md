# Paired full-filling blastocyst replays

Run histories 1313 and 1314 from dry zygotes through model time 27. Use outer spreading at strength 8, near-cortex tangential cleavage, continuous ICM cohesion at strength 0.65 and the adaptive NANOG/GATA6 clock with a fourfold slowdown near coexpression. Retain full pumping, the native ligand dynamics and the same division times. Run both 0.125 and 0.0625 mechanical timesteps on one GPU model. Record a common source manifest and verify the files against it at the start and end of each run.

## Matched opening rule

At each history and timestep run the combined model and a dry-opening clearance variant. The variant first solves the native hydraulic interval on a throwaway copy of solver state. At that interval's endpoint, exclude any would-be wet contact whose fitted lens reaches the current exterior. Recompute the trial after exclusions because pressures and sources can redistribute. Only the accepted native solve contributes to the water ledger. Safe trial openings proceed under the same law and candidate network. The exclusion applies while the geometry is dry and the pump is active. Record affected contacts, attempted water volumes, clearance, actual opening events and subsequent promotion. A solver guard prevents seed opening at an infinite threshold in both arms.

This procedure addresses the sampled frozen-geometry crossing. Event-time clearance with a continuously moving envelope remains a separate numerical question. Larger changes to early growth, cell placement or adhesion are outside this matched comparison.

## Decision measures

- Record all solver and water, ligand and enclosure checks. Require the existing strict sampled enclosure gate and a single enclosed cavity throughout the 128-cell window. Report early crossing times and counts even when all accepted field geometries are enclosed.
- Record the first 64-cell frame, cavity volume, inside cells and absolute distance from 22 inside cells. Use 22 as the approximate imaging reference from four embryos averaging 62 total cells. Compare treatment with its own same-clock control and report the direction again at the finer step. Keep the sampled geometry deviation separate from numerical admission. [Imaging reference and the other experimental anchors](mouse_blastocyst_targets.md)
- Record first 128 cells, the closest saved 128-cell frame to 450 pL, and time 27. Report strict inside counts, largest connected inner component, marker profiles, and the separate marker-defined ICM count. Define full connectivity as at least one strictly inside cell and one component containing every such cell on every saved 128-cell frame. Report the smallest component fraction over the whole window and the stage at which it occurs so partial retention is also visible.
- Check dry-prefix agreement and the division address schedule for matched arms. Use saved traces to recount stage and marker outputs. Component sizes come from the solver's fitted contact geometry. A pair of timesteps tests sensitivity over the chosen refinement. It does not certify convergence or establish an experimental match across embryos.
