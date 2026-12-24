# Single-cell challenge: assessment (single-cell-challenge-v1)

Claude, 9 December 2026. Registered 13:56 EST, finished 22:13 EST. Protocol: `docs/single_cell_challenge_protocol.md`.
Runner `benchmarks/single_cell_challenge.py`; independent verifier
`reviews/2026-12-09-claude-single-cell-challenge-verify.py` (matches `summary.json`).
Output: `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/single-cell-challenge-v1/`.

Couplings on: moving cells, pocket-body cavity with shell envelope, ligand compartment, one physical clock
(early cavity), seventh division round. GPU: GTX 1080 Ti, 4 workers. 25 of 25 runs complete (5 controls, 20
single-cell runs, 79 min each).

## Result

Qualified. 7 of 10 forecasts on the right side, Brier 0.249 (worse than my recent studies; the three misses
were all about what blocked cells do).

**Pushing one NANOG-high cell to GATA6 works and is inherited.** All 10 boosted cells changed (GATA6 up
113–130 fold, NANOG down to 0.03–0.05 of control), and all 20 daughters stayed GATA6-high after the signal
was restored, while the control daughters stayed NANOG-high. No neighbour changed.

**Pushing one GATA6-high cell to NANOG depends on how far its memory had built.** Seven targets with memory
0.79–1.00 at the pulse start kept their label; their markers did move (GATA6 to 0.36–0.42, NANOG up 30–51
fold), so the challenge reached them. Three targets with memory 0.51–0.55 changed to NANOG-high (NANOG up
1,600–2,500 fold). After the signal was restored, five of their six daughters returned to GATA6-high; one
daughter (1315, 011011) stayed NANOG-high.

**The rest of the embryo did not notice.** No other cell changed label in any of the 20 runs; cavity water
stayed within 0.13% of control (516–530 pL at the end).

| | Forecast | p | Outcome |
|---|---|---|---|
| C1 | all runs complete | .60 | true |
| C2 | boost changes ≥80% of NANOG targets | .75 | true (10/10) |
| C3 | block changes ≥1 and ≤60% of GATA6 targets | .65 | true (3/10) |
| C4 | no committed GATA6 target changes | .80 | **false** (3 with memory 0.51–0.55) |
| C5 | ≥half of changed boosted targets hold | .55 | true (10/10) |
| C6 | ≥half of changed blocked targets hold | .55 | **false** (0/3 in all descendants) |
| C7 | daughters agree in every run | .85 | **false** (one split pair) |
| C8 | ≤1 other cell changes in ≥80% of runs | .65 | true (0 in 20/20) |
| C9 | water within 5% in all runs | .70 | true |
| C10 | controls reach 128 cells, none undecided | .75 | true |

## Reading

1. Identity in the model belongs to the cell: one cell can be switched without its neighbours following, and
   the GATA6 direction is passed to both daughters.
2. The memory is graded, not a switch at one half. My registered definition of "committed" (memory ≥ 0.5) was
   too low: resistance needs roughly 0.8. C4 failed on that definition, not on the idea.
3. The asymmetry is built in. Memory exists only on the GATA6 side, so a cell pushed to NANOG has nothing to
   hold it and returns when the signal comes back. The one daughter that stayed NANOG-high is the only
   evidence of a NANOG-side hold, and it is one cell.
4. The mosaic outcome (a lone GATA6 cell among NANOG neighbours staying put) is the model's prediction, not a
   checked fact. In embryos, single-cell grafts and mosaics show community effects through FGF4; here the
   neighbourhood had no visible effect.

## Limits

Two targets per fate per history; all 20 targets were outer cells (the selection rule never produced an inner
one), so inner cells are untested. One pulse length and one strength each way. Control 1313 ends 78:50 rather
than 64:64. The 0.5–0.8 memory band has three cells in it. The combination of one clock and 128 cells ran
cleanly in all 25 runs, which is the configuration item 5 needs.
