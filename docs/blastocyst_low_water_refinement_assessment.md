# Does the low-water single cavity survive a finer developmental timestep?

Claude session, 5 December 2026. Assessment of `blastocyst-low-water-refinement-v1`. It was registered at 20:09:36 EST and run once at 20:15, with six new runs, all qualified. [Protocol](blastocyst_low_water_refinement_protocol.md) · [Runner](../benchmarks/blastocyst_low_water_refinement.py) · output in `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/blastocyst-low-water-refinement-v1/` (`summary.json`, `verification.json`, `gate.json`, `runs/`).

## Result in brief

**Neither history converges. Both are unresolved under the registered rule.**

- **1314: the single cavity seen at dt 0.25 does not survive refinement.**
  - At dt 0.125 and 0.0625 the same contact (111100–111111) leads, but it holds only 63% and 58% at t = 36. Two wet pockets persist to t = 48.
  - The leader's share at t = 36 runs 0.94 → 0.63 → 0.58 down the ladder. The last difference, 5.3 points, is just over the 5-point tolerance.
  - The dt 0.25 cavity looks like a step-size artefact. The finer steps approach a stable two-pocket state.
- **1315: at finer steps a contained cavity forms, but at a neighbouring contact.**
  - At dt 0.0625 the leader is 001010–001111, not the 001010–001110 of the coarser runs. It is interior (clearance 0.26–0.27) and dominant in both windows: 93.1% at t = 36, 98.7% at t = 48, the only wet pocket at the end.
  - At dt 0.125 the same contact reaches 79.4% at t = 36, misses the primary window, and passes the secondary one at 80.6%.
  - The exterior breach seen at dt 0.25 does not recur at finer steps.
- **The normal-water control (L0) at dt 0.125 forms no cavity in either history,** as forecast.

**Forecasts: 1 of 5 held, Brier 0.205.**

## Qualification

- **Reproduction check:** passed before any new run. W40, 1314, dt 0.25, rerun to t = 36, matched the archive with the largest difference 0.0.
- **All six new runs completed** with the model's conservation checks. SciPy printed BDF warnings in some runs, as in the comparison.
- **Independent re-scoring** (`reviews/2026-12-05-claude-low-water-verify.py`) reimplements the dominance, winner, containment and classification rules from the raw snapshots. It agrees with the runner on all five forecasts and both verdicts. I wrote it after registration and before the run finished.

## Forecasts

| | Forecast | p | Outcome |
|---|---|---:|---|
| R1 | W40, 1314, dt 0.125 dominant | 0.55 | No (63%) |
| R2 | W40, 1314, dt 0.0625 dominant | 0.50 | No (58%) |
| R3 | W40, 1314 robust cavity | 0.30 | No (unresolved) |
| R4 | W40, 1315: no contained dominant cavity at either new step | 0.60 | **No:** contained and dominant at dt 0.0625 |
| R5 | L0, dt 0.125: no dominance in either history | 0.85 | Yes |

## All W40 and L0 runs

| Run | Dominant 31–36 | Dominant 43–48 | Share 36 | Share 48 | Wet 36 | Wet 48 | First ≥ 80% | Clearance 36 | Winner at 36 |
|---|---|---|---:|---:|---:|---:|---:|---:|---|
| W40 1314 dt 0.5 | no | no | 0.453 | 0.583 | 7 | 4 | — | 0.261 | 010110–100000 |
| W40 1314 dt 0.25 | yes | yes | 0.939 | 0.993 | 7 | 1 | 27.75 | 0.307 | 111100–111111 |
| W40 1314 dt 0.125 | no | no | 0.631 | 0.645 | 2 | 2 | — | 0.334 | 111100–111111 |
| W40 1314 dt 0.0625 | no | no | 0.577 | 0.595 | 2 | 2 | — | 0.302 | 111100–111111 |
| W40 1315 dt 0.5 | yes | no | 0.850 | 0.899 | 3 | 2 | 28.0 | 0.036 | 001010–001110 |
| W40 1315 dt 0.25 | no (crosses exterior) | no | 0.999 | 0.847 | 1 | 3 | 18.0 | −0.001 | 001010–001110 |
| W40 1315 dt 0.125 | no | yes | 0.794 | 0.806 | 3 | 3 | 42.25 | 0.258 | 001010–001111 |
| W40 1315 dt 0.0625 | yes | yes | 0.931 | 0.987 | 3 | 1 | 27.69 | 0.266 | 001010–001111 |
| L0 1314 dt 0.125 | no | no | 0.389 | 0.439 | 11 | 8 | — | 0.325 | 111100–111111 |
| L0 1315 dt 0.125 | no | no | 0.630 | 0.657 | 6 | 5 | — | 0.250 | 001010–001111 |

## What it means

- **The developmental path in this model is sensitive to step size even on the BDF ladder.** Which pocket wins, and whether one wins at all, changes between dt 0.25, 0.125 and 0.0625. Earlier timestep disagreements in this line can't be blamed only on the dt 0.5 integrator switch.
- **The two histories move in opposite directions under refinement.** 1314 goes from one cavity to two stable pockets; 1315 goes from a breaching pocket to a contained single cavity. So the low-water route can produce a contained cavity in this model (1315 at the finest step), but no history gives the same answer across steps.
- **1314's two-pocket ending fits the coexistence rule.** At W ≈ 0.45, half the water (about 0.22) sits inside the v\* bracket of 0.21–0.30, so a two-pocket state can be stable. This is a post hoc reading.
- **Lower water still helps.** Even at the finest steps, W40 leaders (0.58–0.93) sit above the normal-water controls (0.39–0.63).

## Limits

- Two histories. dt 0.0625 is the finest step tested, and there is no evidence the answer has settled there.
- Spatial resolution and the contact-geometry rules are fixed.
- The 1315 winner at fine steps is a neighbouring contact, not the same pocket, so the coarse and fine results describe different events.
