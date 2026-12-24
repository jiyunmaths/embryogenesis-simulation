# Identity step convergence: assessment

Claude session, 6 December 2026. Study `blastocyst-identity-step-convergence-v1`, registered 16:44:28 EST, run once. Protocol: [blastocyst_identity_step_convergence_protocol.md](blastocyst_identity_step_convergence_protocol.md). Output: `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/blastocyst-identity-step-convergence-v1/`. The independent verifier `reviews/2026-12-06-claude-identity-step-convergence-verify.py`, written before the outcomes were read, reproduces every statistic and outcome below. Codex also re-scored it independently (`reviews/2026-12-06-codex-updates-review.md` saw 5 of 24 runs; its later re-scoring matched).

**Result: 6 of 8 forecasts held, Brier 0.171. All 24 runs valid.** Identity labels at t = 18 converge with the step in every history. Which cells are inner or outer does not.

## Scores

| | Statement | p | Outcome |
|---|---|---|---|
| C1 | 1311–1314: no label differs at any coarser step | 0.80 | held |
| C2 | 1315: no label differs at step 0.0625 | 0.50 | held |
| C3 | 1315: differing labels do not increase on refinement | 0.55 | held (3, 1, 0) |
| C4 | 1314, 1315, step 0.125: alternative integrators give the default labels | 0.70 | held |
| C5 | 1315: at most four cells differ at any coarser step | 0.60 | held (3 cells) |
| C6 | 1311–1314: largest difference in log(N/G), 0.0625 against 0.03125, below 0.05 | 0.50 | **failed** (0.023, 0.050, 0.056, 0.054) |
| C7 | 1315: a label already differs at t = 12 between 0.25 and 0.03125 | 0.65 | held (5 labels) |
| C8 | Inner or outer status is the same at every step, in every history | 0.50 | **failed** |

## Findings

1. **Identity labels at t = 18 are converged at step 0.0625.** Histories 1311–1314 give the same 64 labels at all four steps. History 1315 differs from the finest step by 3 labels at 0.25, 1 at 0.125 and 0 at 0.0625.
2. **The step matters, the gene-network integrator does not.** Tighter BDF and Radau at step 0.125 give exactly the default labels in 1314 and 1315. The error is in how often mechanics and the gene network exchange information.
3. **The cells that flip in 1315 are not marginal at the end.** The three cells (011000, 011010, 011011, one small clone) end fully committed at the finest step (log(N/G) 4.8–5.0) and fully committed the other way at step 0.25. The step changes which side of the fate boundary the clone falls on, earlier in the history; by t = 12 five labels already differ at step 0.25. One label still differs at t = 15 at step 0.0625 before agreeing at t = 18, so 1315's convergence at 0.0625 is narrow.
4. **Marker levels are not converged to 0.05 in log(N/G)** (C6): between the two finest steps the largest difference is 0.02–0.06 in 1311–1314 and 0.35 in 1315. Against committed levels of |log(N/G)| ≥ 3.5 this does not change a label.
5. **Inner or outer status is not converged at any step tested** (C8). Cells whose status differs from the finest step, at steps 0.25 / 0.125 / 0.0625: 1311: 5, 6, 1; 1312: 1, 1, 1; 1313: 7, 5, 5; 1314: 7, 7, 5; 1315: 3, 1, 0. In 1313 and 1314 five of 64 cells still differ at 0.0625, with no clear decrease, so the finest step itself is unverified. The finest runs have 12–15 inner cells, so five is a large fraction.

## What this means

- For identity labels, step 0.0625 is enough in these five histories; 0.125 is enough in four. Results that used step 0.25 or 0.125 in 1315 carry up to three wrong labels.
- The larger issue is finding 5. Every site-selection result this week classifies contacts by whether their cells are inner or outer (pump gate, junction barrier, outer–inner site). If five cells change status with the step, those classifications are step-dependent in 1313 and 1314 even though the labels are not. I did not forecast the size of this; C8 at 0.50 was a coin flip.
- Not tested: whether status differences are cells with a tiny exposed face (a threshold artefact of the definition) or real rearrangements. Exposed area per cell at each step would tell.

## Limits

- Five histories, one cue, no water (the pump starts at t = 18).
- The reference is the finest step run, not a converged limit; for inner or outer status it is not shown to be converged.
- Cost to t = 18: about 3, 7, 11 and 24 minutes at steps 0.25, 0.125, 0.0625 and 0.03125.
- The runs used the pinned live model (hash checked at start; workers were forked before the later pocket-body and ledger edits to the working tree).

## Post hoc: are the inner/outer differences a threshold artefact? (6 December, not part of the registered study)

Script `reviews/2026-12-06-claude-identity-step-exposed-area-posthoc.py`; output in `posthoc_exposed_area/` in the study folder. It reran steps 0.0625 and 0.03125 for the five histories, also saving each cell's exposed and total area. The reruns reproduce the registered labels and inner flags exactly at every stage. A cell counts as inner when its exposed area is at most 10⁻⁷.

**Answer: an artefact in two histories, real in two.**

- **1311 and 1312: artefact.** The single differing cell has 0.7% and 0.9% of its surface exposed at the finest step and none at 0.0625. Every other outer cell has at least 8% exposed. Defining inner as "under 1% exposed" removes both differences.
- **1313 and 1314: real rearrangement.** The five differing cells are fully inner at one step and 10–34% exposed at the other. No threshold from 0 to 5% changes the count. The differences start at t = 9–12 with one cell and grow to five by t = 15–18. In 1314 two of the five are sisters that swap places (011010 and 011011).
- **Counts are steadier than names.** Inner cells: 1313 has 12 at the finest step and 13, 13, 11 at the coarser ones; 1314 has 13 against 14, 14, 14. By identity, 1313's inner group is 8:4 at the finest step and 7:6 at 0.0625.

**Reading.** Which named cell ends up inside is not converged at step 0.03125 in two of five histories, although how many are inside is nearly so. Results that depend on counts of contact types are less exposed than results that depend on a particular contact; the composition of the inner group by identity (8:4 against 7:6) is exposed. Whether a still finer step settles it is untested, and at 24 minutes per run to t = 18 for step 0.03125 it is affordable.

## Post hoc, second step: 1313 and 1314 at step 0.015625 (6 December)

Same script with argument `finer`. Forecast written into the script before the run: at most one cell's inner status differs from step 0.03125 in both histories, p = 0.30 — **failed** (1313 has two); labels at t = 18 identical to step 0.03125 in both, p = 0.85 — **held**.

| History | Inner cells differing, 0.0625 vs 0.03125 | 0.03125 vs 0.015625 | Inner count at 0.015625 (by identity) |
|---|---|---|---|
| 1313 | 5 | 2 | 12 (8:4) |
| 1314 | 5 | 1 | 12 (6:6) |

- The differences shrink on refinement but have not reached zero. In 1313 the two remaining cells are sisters (010100 and 010101) that swap places, so the inner count and identity mix equal those at 0.03125. In 1314 one cell (001101, 17% exposed at the finest step, fully inside at 0.03125) differs, changing the inner group from 13 (7:6) to 12 (6:6).
- Against the new reference, step 0.0625 differs by 7 cells in 1313 and 6 in 1314.
- Identity labels at t = 18 are unchanged at every step in both histories; one label differs transiently at t = 12 in 1313.

**Reading.** Position (which cell is inside) converges roughly in proportion to the step and is not yet settled at 0.015625 in these two histories; inner counts are settled to within one cell. Two runs, so the trend is suggestive only.
