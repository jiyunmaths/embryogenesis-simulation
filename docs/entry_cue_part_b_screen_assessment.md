# Does the first cleavage cue select the descendant marker map?

Part B follows one zygote to 32 cells and scores the same 32 lineage addresses immediately after the last division and at model time 24. Each generation divides together, the entry frame and cell shape determine cleavage planes, and every birth transfers chemical amounts without random partition noise. The zero and signed cue arms share the same evolving geometry. The first-cleavage treatment transfers N once from one daughter to the other. The main comparison uses 10% of the mean daughter N amount. [Registered design](entry_cue_part_b.md)

## GPU screen

The 80³ screen uses two orientations of the first cleavage plane. Each orientation is one deterministic simulation. An N-high cell has high N and low G, a G-high cell has low N and high G, and all other cells score intermediate under the registered two-marker rule. A direct reversal means the same five-bit lineage address changes from one high profile to the other when the cue changes sign.

| Orientation | Measurement | Zero cue, N-high / G-high / intermediate | Direct reversals at 10% | Smallest tested cue reversing all 32 |
|---|---|---|---:|---:|
| Aligned | Last cleavage, t = 14.715 | 0 / 0 / 32 | 32/32 | 0.01 |
| Oblique | Last cleavage, t = 14.760 | 0 / 0 / 32 | 32/32 | 0.01 |
| Aligned | t = 24 | 16 / 16 / 0 | 32/32 | 0.0001 |
| Oblique | t = 24 | 16 / 16 / 0 | 32/32 | 0.0001 |

Both orientations completed 31 conservative transfers in five synchronous waves. Without a cue, the spread in log G was already 0.0312 in the aligned frame and 0.0340 in the oblique frame at last cleavage. The uniformity tolerance was 0.00001. By t = 24, both first-daughter lineages contained eight N-high and eight G-high cells. The zero-cue assignments agreed at all 32 addresses across orientations. With the 10% cue, all 16 descendants of the N-receiving daughter were N-high and all 16 descendants of the donating daughter were G-high at both times. Thus the input can select a lineage-wide pattern even when marker differences would form without it. Which mechanical or numerical asymmetry seeds the zero-cue pattern remains open. [Aligned lineage data](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/entry-cue-part-b-screen-v1/aligned/t24.json) · [Oblique lineage data](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/entry-cue-part-b-screen-v1/oblique/t24.json)

## Independent chemistry check

The aligned forward simulation reached t = 24 and passed its mechanical and conservation checks. Its first independent replay failed the positivity check when the explicit fourth-order Runge–Kutta solver took one step per coarse mechanical interval. The replacement replay uses 16 equal steps per interval and linearly interpolates the same saved volumes and conductances. All impulses, birth maps, outcome thresholds and acceptance limits are unchanged. The aligned replay reproduces every marker assignment in all 15 arms at both times. Maximum absolute log-concentration errors are 0.00000305 at cleavage and 0.000000635 at t = 24, below the registered 0.00001 limit. [Original diagnostic](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/entry-cue-part-b-screen-v1/failure.json) · [Screen reference implementation](../benchmarks/stage_response/entry_cue_part_b_screen_replay.py)

The oblique replay also reproduces every marker assignment. Its maximum log-concentration error is 0.0000214 at last cleavage, above the 0.00001 limit, and 0.000000769 at t = 24. The coarse oblique cleavage concentrations therefore fail the registered precision check. The largest discrepancy between one and two GPU chemistry substeps on the recorded states was 0.0000439 aligned and 0.0000591 oblique, both below 0.001. The primary 120³ runs at two mechanical timesteps provide the planned refinement test. [Oblique numerical checks](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/entry-cue-part-b-screen-v1/oblique/result.json) · [Primary run status](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/entry-cue-part-b-v1/status.json)

At oblique last cleavage, the zero-cue error was 0.000000234. Both signs at each dose from 0.001 through 0.3 exceeded the precision limit, including 0.0000213 for the main 10% treatment. Doubling the independent replay to 32 substeps gave the same pass/fail decisions. All 15 arms passed the concentration check at t = 24 in both orientations. [Aligned numerical checks](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/entry-cue-part-b-screen-v1/aligned/result.json)

## First observation on the 120³ grid

At t = 11.85, shortly after the 8→16 wave on the aligned fine clock, all 16 zero-cue cells still scored intermediate. The between-cell log ranges were 0.00365 for N, 0.000754 for G and 0.000498 for ligand. Each already exceeded 0.00001. Switching the 10% cue reversed the high profile in all 16 cells present at that time. These cells still have a division ahead of them. The registered 32-descendant comparisons at last cleavage and t = 24, their independent chemistry replay and the second mechanical timestep remain pending in the primary study as of 1:06 p.m. EST on 26 November. [120³ concentrations and lineage addresses at t = 11.85](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/entry-cue-part-b-v1/aligned_fine/observations/step-050560.json)
