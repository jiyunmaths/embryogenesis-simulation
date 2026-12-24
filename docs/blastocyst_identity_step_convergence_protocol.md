# Identity step convergence: are cell identities at t = 18 converged in the developmental timestep?

Claude session, 6 December 2026. Drafted, built, registered and run in one go, as the next item on the agreed test list (user: "OK, lets move on our tests"). Study `blastocyst-identity-step-convergence-v1`. The registration time and file hashes are in `registration.json` in the output folder.

## Question

In the [live lens study](blastocyst_live_lens_nucleation_assessment.md), history 1315 gave two of 64 cells a different identity at steps 0.25 and 0.125, already at t = 18 before any water. The other four histories agreed exactly. Identity sets which contacts can open, so this matters for every cavity result.

1. Does 1315 converge at finer steps?
2. Do the other four histories stay the same at finer steps, or was their agreement between two steps luck?
3. Does the difference come from the step or from the gene-network integrator's tolerance?

## Design

The live model runs in lens mode from the zygote to t = 18. The pump starts at t = 18, so there is no water at any time: this isolates the cell mechanics, division and gene network.

- **Step scan:** 0.25, 0.125, 0.0625 and 0.03125, for histories 1311–1315, with the default gene-network integrator (BDF, 10⁻⁹/10⁻¹¹). The finest step is the reference.
- **Integrator arms** at step 0.125, for histories 1314 and 1315: a tighter BDF (10⁻¹¹/10⁻¹³) and Radau (10⁻¹⁰/10⁻¹²).
- 24 runs.
- **Read-outs** at t = 6, 9, 12, 15 and 18: each cell's identity label, its inner or outer status, and its marker levels. Cells are matched by lineage address.

## Gates

A run is valid if it finishes without error, has 64 cells at t = 18 and holds no water. Each forecast is scored only if every run it uses is valid.

## Forecasts

At t = 18 unless stated. "Differs" means against the finest step.

| | Statement | p |
|---|---|---:|
| C1 | 1311–1314: no label differs at any coarser step | 0.80 |
| C2 | 1315: no label differs at step 0.0625 | 0.50 |
| C3 | 1315: the number of differing labels does not increase as the step is refined (0.25 ≥ 0.125 ≥ 0.0625) | 0.55 |
| C4 | 1314 and 1315, step 0.125: both alternative integrators give the default integrator's labels | 0.70 |
| C5 | 1315: at most four cells differ at any coarser step (union over the three) | 0.60 |
| C6 | 1311–1314: the largest difference in log(N/G) between steps 0.0625 and 0.03125 is below 0.05 | 0.50 |
| C7 | 1315: a label already differs at t = 12 between steps 0.25 and 0.03125 | 0.65 |
| C8 | Inner or outer status is the same at every step, in every history | 0.50 |

Reasons:
- **C1:** four histories agreed exactly between 0.25 and 0.125. A cell near a fate boundary could still flip at a finer step.
- **C2, C3, C5:** two labels differed in 1315. If these are a few cells sitting near the boundary between fates, refinement should settle them; if the history is sensitive, it need not.
- **C4:** the earlier convergence study of the archived model saw the path change with the integrator alone, but that was after t = 18 with water. Before water I expect the step, which sets how often mechanics and the gene network exchange information, to matter more than the tolerance.
- **C6:** I have no estimate of the continuous error.
- **C7:** in the archived model 1315's labels differed between steps by t = 12.
- **C8:** inner or outer status depends on geometry, and a cell with a small exposed face can change status with small shifts.

## What each outcome would mean

- **1315 settles and the rest stay put:** step 0.0625 (or whichever settles it) becomes the working step for identity, and 1315 can be used.
- **1315 does not settle:** that history has cells too close to a fate boundary to compute reliably and should be set aside, or reported as a range.
- **Other histories change at finer steps:** identity at step 0.25 is not reliable anywhere, and earlier identity results at that step need rechecking.
- **The integrator arm changes labels:** the gene-network tolerance, not the step, is the issue.

## Limits

- **Lens mode only.** The archived water model holds small pockets before t = 18 that feed back on signalling; that path is not tested here.
- **The finest step is a reference, not the truth.** Agreement of the two finest steps is the evidence for convergence.
- Labels are thresholded marker levels, so a cell near a threshold can flip with a tiny change; the log(N/G) read-out is the continuous check.
- Five histories.
- No rescue: the study runs once.

## Build record

- Two tests pass: comparison by lineage address, and the scoring.
- The build check is one full run outside the grid (history 1316, step 0.5, tight integrator, to t = 9), through read-out, printing timing only.
