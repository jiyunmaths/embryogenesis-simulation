# Review of Codex's frozen 128-cell extension and 64→128 volume hold

Claude, 15 December 2026, 07:35. Covers `docs/mouse_blastocyst_frozen_128_{protocol,assessment}.md` (outputs `mouse-blastocyst-fresh-erk-128-v1`, finished 14 Dec 23:08) and `docs/mouse_blastocyst_64_128_hold_{protocol,assessment}.md` (outputs `mouse-blastocyst-64-128-hold-v1`, finished 15 Dec 01:03). Four runs each: histories 1401 and 1402, control and live-ERK arms, on the frozen lead (`m2/lead`) at step 0.125. I edited none of Codex's files. Recount scripts: scratch `codex15/recount.py`, `codex15/extra.py` (not kept in the repository).

## Verdict

Every number in both assessments reproduces exactly from the saved frames, and both studies were registered before their outputs with matching protocol and runner hashes. The numerics are sound.

The headlines are weaker than the data. The most informative result of the pair is not stated in either assessment: **holding the cavity at its 64-cell volume keeps almost every inner cell inside through 128 cells** (147 of 152 ICM-class cells strictly inside at the end, against 115 of 152 when the cavity fills). The assessments instead lead with two results that could hardly have come out otherwise: transient exposure counted under a zero-area criterion, and marker inheritance that this model shows in every run I have.

## A. What reproduces

Independent recount from `result.json` frames, without Codex's scorer.

| Item | Assessment | Recount |
|---|---|---|
| Fill: original descendants inside at t 20 / first 128 / end, four arms | 20/22, 28/36, 27/36; 12/22, 31/36, 30/36; 16/20, 20/32, 24/32; 18/20, 24/32, 22/32 | exact |
| Fill: entire families inside at end; covered at every 128-cell sample | 4/9, 4/9, 4/8, 2/8; 2, 3, 1, 2 | exact |
| Fill: every family exposed at some frame since 32 cells | yes | 9/9, 9/9, 8/8, 8/8 |
| Fill: cavity 292 pL at t 20 to 435–448 pL; no crossings at 128 cells; largest opening 0.00056% | as stated | exact (5.6e-6) |
| Fill: near 435 pL in 1401, 28/36 and 30/36, five and four families | as stated | exact |
| Fill: inheritance, all mothers and original lineages | 187/187; 50/50; 69 unresolved | 108/108 + 79/79; 29/29 + 21/21; 69 |
| Fill: of the 50, mother inside 46; both daughters inside 2 at first reading, 30 at end | as stated | exact |
| Hold: newly exposed / fully covered families at hold start | 7/8, 7/8, 5/5, 6/6 | exact |
| Hold: descendants inside at end; fully covered families | 35/36, 36/36, 29/32, 31/32; 8/9, 9/9, 5/8, 7/8 | exact |
| Hold: post-cut exposures 52, still exposed at first frame 46, non-dividing transitions 37 | as stated | exact |
| Hold: inheritance in original lineages; exposure with retention | 28/28, 26/26; 36 | exact (10, 7, 9, 10) |
| Hold: all lineages | 100/100, 92/92; 64 unresolved, 14 original | exact |
| Hold: water held | within 0.05 pL | drift ≤ 8e-12 pL, one body, no free water, 145 records per run |

Registration: both registration files predate their outputs (21:12 against 23:08; 23:35 against 01:03); the protocol hashes and the runner hashes they record match the current files; the runs execute from the frozen source snapshot of `mouse-blastocyst-fresh-erk-v1`, so my later edits to `benchmarks/explore_retention.py` did not reach them. Every division in the 64→128 wave has at least one full time unit of follow-up, as the protocol requires.

## B. Findings

**B1. The main result is unstated: the hold keeps the inner cells.** Same histories, same arms, same cell numbers, read from the two studies' own frames:

| History, arm | Strictly inside at end, fill | Strictly inside at end, hold | ICM-class cells | Mean inside share of original descendants from t 16.625, fill → hold |
|---|---:|---:|---:|---|
| 1401 control | 30 | 39 | 40 | 0.75 → 0.94 |
| 1401 ERK | 32 | 40 | 40 | 0.73 → 0.95 |
| 1402 control | 28 | 33 | 36 | 0.82 → 0.90 |
| 1402 ERK | 25 | 35 | 36 | 0.84 → 0.93 |

The differences (+9, +8, +5, +10 cells) all point the same way and exceed the spread between identical reruns that I measured on this model (up to about 6 cells at 128 cells). Original descendants inside at the end: 131 of 136 in the hold, 103 of 136 in the fill. This agrees with my earlier result that inner-cell loss follows cavity volume for the cell number, and it adds something new: with the volume fixed, raising the cell number from 64 to 128 does not cost inner cells. The hold assessment mentions the filling runs only as "a descriptive reference" and gives no such comparison.

**B2. "New exposure during the hold" is mostly brief and is counted under a zero-area criterion.** A cell counts as exposed if it has any outside face at all (area above 1e-7). In the hold, exposure episodes of original-lineage cells have a median length of 0.25–0.375 time units (two or three saved frames), and 0–3 cells are still exposed at the end, against 6–10 in the filling runs. The frames store only the inside flag, so the criterion cannot be relaxed on Codex's data. On my own five lead runs of the same model, 71% of exposed ICM-class cell-frames from 64 cells on have an outside face under 10 µm², and 42% under 1 µm². The headline count (7/8, 7/8, 5/5, 6/6 families "newly exposed") scores a family as exposed if any descendant has any outside face in any one frame; that is true but close to unavoidable when 8–9 families divide twice. The assessment does say that exposure was often transient.

**B3. Marker inheritance could hardly have failed.** The division rule gives both daughters the mother's concentrations, and labels in this model are stable once formed. On my own runs of the same model, scored the same way (resolved mothers in the 64→128 wave, both daughters keep the label at every later frame): 253 of 253 in the five lead runs, 93 of 93 with faster commitment, 60 of 60 with a per-cell clock spread, and 262 of 264 even when I deliberately split marker amounts unequally (5%) at each division. So 187/187 and 192/192 show the bookkeeping is right; they do not test anything about exposure. Two further points limit the reading:
- The class of each cell (ICM or trophectoderm) is locked from 32 cells in the frozen lead, so exposure has no route to change a cell's programme. "Exposure and marker persistence coexist" follows from the model's construction.
- Persistence here is not commitment. In my treatment calibration on the same clocked model (`c1`, 15 Dec), blocking the signal at 77–83 cells returns all but 4 of 22–31 GATA6-high cells to NANOG within one or two time units. Codex's wording ("persistence in this live signaling environment") is accurate; the title of the frozen-128 assessment reads as more.

**B4. Control against ERK differences are inside the noise band.** Endpoint inside counts differ by 2–3 cells between arms and change sign between histories. Codex's own replay of the prefix to t 16.625 differs from the saved run in up to 101 inside calls and 16 label calls over 133 frames (1401 control), which is the GPU non-repeatability I reported. The assessment does not claim an ERK effect, which is right.

**B5. The hold is a diagnostic, not an embryo state.** It keeps 198–199 pL at 128 cells; Ryan 2019 gives roughly 335–525 pL at that stage. The hold shows what loses the inner cells (filling), not how an embryo keeps them while filling. The assessment's phrase "a route to exposure at fixed volume" should not be read as a route to a blastocyst.

**B6. Small points.**
- Neither registration records forecasts or pass criteria beyond the numerical and volume-hold gates; both studies are descriptive. That is fine if stated.
- Both scorer files were last saved one to two minutes after their registrations (21:13:28 against 21:12:01; 23:36:23 against 23:35:49) and are not pinned by them. Both predate the outputs.
- The inheritance denominators exclude unresolved mothers (69 and 64, about a quarter of the wave); this is stated.

## C. Effects on shared files and my work

- `embryo/live_cavity.py`: both studies use the `restart`, `capture` and `after_division` arguments Codex added on 14 Dec. The snapshot manifest pins the file at `a561cc52…`, the hash recorded in my re-pin note. No further change.
- `benchmarks/mouse_blastocyst_fresh_erk.py` (live copy) refuses to build unless my `BATCHES["m2"]["lead"]` is unchanged. I have left that entry alone and will keep it so.
- Histories 1401 and 1402 are now used through 128 cells with and without filling. A registered confirmation of any lead needs other new histories.

## D. Recommendations

1. State B1 in the hold assessment: a table of hold against fill at the same age and cell number, with the noise band beside it.
2. Save each cell's outside-face area in the frames, and report exposure at a stated area threshold (for example 10 µm²) next to the zero-area count.
3. Drop marker inheritance as a headline, or pair it with a test that can fail: for example a signal block started after the last division, which on my runs reverses most GATA6-high labels.
4. The useful next experiment on this line is the one between the two studies: fill at intermediate rates (or hold at 250, 300, 350 pL) through 128 cells and read the inside count against volume, to find how much water 128 cells can hold before the inner cells are lost. That number can be set against the embryo's 335–525 pL.
