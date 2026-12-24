# Cavity enrichment and end state: assessment

Claude session, 7 December 2026. Study `blastocyst-cavity-enrichment-endstate-v1`, registered 11:00:53 EST, run once. [Protocol](blastocyst_cavity_enrichment_endstate_protocol.md). Output: `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/blastocyst-cavity-enrichment-endstate-v1/` (`summary.json`, `verification.txt`, `runs/`).

## Result

**9 of 12 forecasts were on the right side, Brier 0.175.** Two statements failed (N3, N5); the third miss is N6, which came true although I gave it 45%. All 25 runs finished at t = 48 and passed the gates. The independent verifier reproduces every outcome.

Two findings:

1. **The model runs cleanly to t = 48 and the embryo keeps its fates.** The cavity reaches 254–277 pL (about the dry volume of the embryo) at 930–990 Pa, is still growing, lies to one side in four of five histories, and no cell changes class at any time in any arm.
2. **The cavity can be enriched in ligand, but the enrichment does not reach the cells.** Secretion directed at the cavity with slow exchange raises cavity ligand to 1.26–1.40 times its neighbours by t = 48, yet the cells facing it hold slightly less ligand than without a cavity, and no fate changes.

| | Statement | p | Outcome |
|---|---|---|---|
| N1 | `iso`: enrichment 0.98–1.10 at t = 30 | 0.70 | held (1.00–1.01) |
| N2 | `iso_slow` exceeds `iso` | 0.85 | held (1.01–1.04) |
| N3 | `directed_slow`: enrichment ≥ 1.3 at t = 30 | 0.60 | **failed** (1.11–1.25) |
| N4 | `directed_slow`: ≤ 2 cells changed at t = 30 | 0.60 | held (0) |
| N5 | `directed_slow`: facing GATA6-high cells hold more ligand than without a cavity | 0.65 | **failed** (0.95–0.97 of the no-cavity value) |
| N6 | All 25 runs complete | 0.45 | true (I gave it under even odds, so this counts as a miss) |
| N7 | `none`: class counts unchanged from t = 30 to 48 | 0.80 | held |
| N8 | `plain`: one body of 200–450 pL | 0.55 | held (254–277 pL) |
| N9 | `plain`: still growing at t = 48 | 0.75 | held (+5–6% over the last two time units) |
| N10 | `plain`: ≤ 2 cells changed at t = 48 | 0.60 | held (0) |
| N11 | `plain`: to one side in ≥ 4 of 5 | 0.65 | held (4 of 5; 1311 is 6.2 against 14.3 µm) |
| N12 | `directed_slow`: GATA6-high count not below the no-cavity count | 0.60 | held (equal) |

## End state (`plain`, the default model)

| t | Cavity (pL) | Pressure (Pa) | Near tissue (µm) | Far tissue (µm) | Cells facing the cavity |
|---|---|---|---|---|---|
| 30 | 94–103 | 442–474 | 4.3–8.8 | 22.5–27.5 | 31–36 |
| 36 | 157–171 | 652–696 | 3.3–6.7 | 18.9–23.0 | 35–42 |
| 42 | 207–226 | 800–855 | 2.6–6.0 | 16.5–20.9 | 41–48 |
| 48 | 254–277 | 930–987 | 2.7–6.2 | 14.3–18.5 | 47–52 |

- **Growth slows but does not stop.** Filling falls from about 100 pL per hour (t = 30–36) to about 77 pL per hour (t = 42–48) as pressure rises towards half the pump's 1,990 Pa stall. No end state is reached by t = 48.
- **The cavity stays to one side** and takes on more neighbours: by t = 48 three quarters of the cells touch it. The near side thins to under 3 µm in three histories. 1311 remains the least lopsided but becomes more so with time.
- **Fates are untouched.** Class counts with the cavity equal those without it at t = 30, 36, 42 and 48 in every history (32:32; 24:40 in 1312). Mean cell ligand stays at 0.96–0.99 of the no-cavity value and recovers slightly as filling slows.
- Because no fate changes, the cavity's size and position are identical across the four cavity arms to four figures: here identity does not feed back on shape.

## Enrichment

| Arm | Enrichment at t = 30 | at t = 48 | Ligand of facing GATA6-high cells against no cavity, t = 48 |
|---|---|---|---|
| `plain` | 0.99–1.00 | 1.00–1.01 | 0.98–0.99 |
| `iso` | 1.00–1.01 | 1.01–1.02 | 0.98–0.99 |
| `iso_slow` | 1.01–1.04 | 1.06–1.13 | 0.95–0.96 |
| `directed_slow` | 1.11–1.25 | 1.26–1.40 | 0.97–0.99 |

- **Evenly spread secretion does almost nothing** (1–2%), as estimated: exchange with the facing cells is fast.
- **Enrichment needs slow exchange, and slow exchange is what stops it mattering.** The same barrier that lets ligand build up in the cavity keeps it from the cells. In `iso_slow` the facing GATA6-high cells end with the least ligand of any arm.
- **N3 failed on magnitude and timing.** My estimate assumed a filled cavity at rest; the cavity is growing and takes most of a run to fill, so enrichment at t = 30 is about half its t = 48 value and still rising.
- **N5 failed on sign.** I expected ligand routed through the cavity to be handed back to every facing cell. With exchange cut tenfold, little comes back; the ligand is held in the cavity.

## What this means

In this model a cell reads ligand only at its own site. A cavity, enriched or not, can affect a cell only by exchanging ligand with that site, and every setting tried moves cell ligand by under 5%, far inside the bistable window. For the cavity to support the GATA6 lineage as reported in embryos (from memory, unverified), cells would have to sense cavity ligand directly, through receptors on the membrane that faces it. That is a different mechanism from any tested here.

## Limits

- One time step (0.125). Nothing past t = 30 has been checked at another step.
- κ = 5 and exchange × 0.1 are illustrative. The envelope constants and the filling rate are unverified, and they set the times in the table above.
- No end state: the cavity is still filling at t = 48, where it already equals the embryo's dry volume and the near-side tissue is under 3 µm. The mechanics does not stiffen the outer surface with stretch, so shapes at this size are the least trustworthy part.
- The readings of N3 and N5 were formed after seeing the outcomes.
