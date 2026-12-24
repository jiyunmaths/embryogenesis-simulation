# Cavity to identity: assessment

Claude session, 7 December 2026. Study `blastocyst-cavity-identity-v1`, registered 08:24:10 EST, run once. [Protocol](blastocyst_cavity_identity_protocol.md). Output: `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/blastocyst-cavity-identity-v1/` (`summary.json`, `verification.txt`, `runs/`).

## Result

**9 of 10 forecasts held, Brier 0.154.** All 30 runs passed the gates. The independent verifier reproduces every outcome.

In the model, a large cavity removes GATA6-high cells, and it does so entirely by diluting the ligand. Without a cavity every cell is decided at t = 30 (32 NANOG-high and 32 GATA6-high in four histories, 24:40 in 1312). With the cavity, 9–24 GATA6-high cells per history have left that class by t = 30, and no NANOG-high cell changes. With the cavity's ligand capacity switched off, no cell changes in any history.

| | Statement | p | Outcome |
|---|---|---|---|
| I1 | All 30 runs pass the gates | 0.80 | held |
| I2 | The cavity changes ≥ 3 cells in every history | 0.70 | held (16, 24, 10, 10, 9) |
| I3 | The small cavity changes ≤ 2 cells in every history | 0.50 | held (0 in all five) |
| I4 | NANOG-high count with the cavity ≥ without, every history | 0.55 | held (+4, +18, +4, +2, +1) |
| I5 | Mean ligand ≤ 0.7 of the no-cavity value, every history | 0.80 | held (0.45–0.63) |
| I6 | Fewer cells change without ligand capacity, ≥ 4 of 5 | 0.65 | held (0 against 9–24 in all five) |
| I7 | Same sign of NANOG change at steps 0.125 and 0.0625 | 0.50 | held (changed-cell counts identical at both steps) |
| I8 | Committed cells hold (< 10% change, pooled) | 0.50 | **failed**: 69 of 320 (22%) |
| I9 | Changed cells more frequent among cells facing the cavity | 0.70 | held (59 of 172 against 10 of 148) |
| I10 | First difference only after the cavity exceeds 10 pL | 0.55 | held (60–81 pL) |

## What the runs show

- **Direction.** All 69 changes are losses of the GATA6-high class: 40 cells become undecided and 29 become NANOG-high. All 153 NANOG-high cells keep their class.
- **Route.** Dilution alone. The `nocapacity` cavity is the same size and moves cells the same way, yet changes no cell and leaves ligand at 0.99–1.00 of the no-cavity value. Cell rearrangement by the cavity has no effect on class at t = 30.
- **Dose.** A 4.6 pL cavity lowers mean ligand to 0.93–0.95 and changes no cell. The first change comes when the cavity holds 60–81 pL (t = 26.9–28.4), where ligand is roughly halved.
- **Where.** A third of facing cells change, against 7% of the others. Ligand itself falls almost as much in the others (0.48–0.65 of baseline) as in facing cells (0.43–0.62), so contacts spread the dilution; facing cells are simply first across the threshold.
- **Step.** Changed-cell counts are identical at steps 0.125 and 0.0625 in all five histories. This result is not sensitive to the unconverged inner or outer status.
- **1312** starts from 24:40 and changes most (18 cells to NANOG-high), beginning earliest (60 pL).

## Limits

- **The end state is not reached.** Changes are still accumulating at t = 30 (for example 7 cells at t = 29 and 16 at t = 30 in 1311). The counts are a snapshot of a transition under way, and the cavity is still growing.
- **The ligand rule is an assumption, and probably the wrong way round.** The model treats cavity water as extra well-mixed capacity for the facing cells, so the cavity can only dilute. From memory of the literature (unverified here), FGF4 accumulates in the mouse blastocyst cavity and cavity expansion supports primitive endoderm, the GATA6 lineage. The model's cavity does the opposite: it erodes GATA6-high cells, and most of all among the cells lining the cavity, where the embryo places primitive endoderm. I read this result as showing that the capacity rule needs replacing, not as a prediction about embryos.
- **I8 was a coin flip that failed.** I did not know where a twofold dilution puts a decided cell relative to its fold. It evidently crosses the lower edge of the bistable window for GATA6-high cells.
- **Cavity size and timing rest on unverified envelope constants** and an unchecked filling rate, which set when the threshold is crossed.
- **Envelope and geometry are otherwise unchanged by this study**; it says nothing about identity acting on shape.

## What follows

The cavity-to-identity link in the model is one rule, and it decides the sign of the effect. Before any further identity result past t ≈ 27 is trusted, the cavity needs a ligand rule with a physical basis: its own ligand compartment, with secretion into it and uptake from it, instead of capacity added to facing cells.
