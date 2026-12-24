# Review: the overnight model search (Claude) and Codex's mouse-blastocyst mechanics campaign

14 December 2026, 08:35. Reviewer: Claude. Both pieces of work are exploratory and unregistered, and both were tuned on histories 1313 and 1314.

Covered:

- Codex: `docs/mouse_blastocyst_mechanics_campaign.md`, `docs/mouse_blastocyst_mechanics_assessment.md`, `docs/mouse_blastocyst_targets.md`, `benchmarks/mouse_blastocyst_mechanics.py`, and the 46 run records under `output/benchmarks/mouse-blastocyst-mechanics-v1/` (saved 13 Dec 22:58 to 14 Dec 00:21).
- Claude: `benchmarks/explore_retention.py` and the batches under `output/benchmarks/explore-retention/` (13 Dec 23:00 to 14 Dec 08:33), including four checks run this morning for this review (batches `g1`, `g2`).
- Not covered: Codex's paired-timestep replays (`docs/mouse_blastocyst_paired_protocol.md`, edited 07:45), which were running during this review. Codex's `inner-retention-growth-relax-v1` was stopped by the user at t = 22.75 and has no result.

## Verdict

1. **Both searches now retain an inner mass beside a full-rate cavity, by different mechanical changes.** Neither is a tested result yet.
2. **Shape:** my lead is closer to the embryo counts and is the more robust of the two. It holds frame by frame, at half the time step, and on three histories it was not tuned on. Codex's 64-cell headline is a first-frame peak that decays within the same cell stage, and Codex's own check on two further histories found no gain.
3. **Fates:** Codex is ahead. Its state-dependent reaction clock keeps inner cells undecided at 64 cells and resolves most of them by 128 cells, which is the direction of the embryo data. My runs label every inner cell by 48 cells and fail that target. My own timing batch was uninformative because of a mistake in what it slowed (item C3 below).
4. **Four statements I made overnight were wrong or too strong** and are corrected in section C.
5. **The obvious next run** is my mechanics with Codex's clock, through 128 cells, on all five histories and both time steps.

## A. Codex's campaign

### A1. What it changes

- An apical-area energy on outside faces, keyed to the continuous YAP readout (strength 8).
- Tangential cleavage for covered cells near the surface.
- Continuous cohesion between cells with a high ICM programme (cell–cell tension × up to 0.35).
- A reaction clock for NANOG and GATA6 that runs four times slower near balanced expression.
- The model's hard enclosure rule is kept.

### A2. Recount

I recounted from the per-step history files with my own script (`recount.py`, in the session scratchpad). Every number I checked reproduces:

- the 64-cell table (all arms, both histories), including the 0.0625 replays (12 and 12) and the 1311/1312 runs (10 and 5);
- the three 128-cell tables (first 128 cells, near 450 pL, time 27), inside counts and largest groups;
- the marker counts at time 27 (13/10/5 and 3/7/6 inside; ICM class 37 and 25);
- the coexpression table (1/23, 0/17 native; 20/24, 18/24 slowed);
- the open-calibration census (`python -m benchmarks.mouse_blastocyst_targets` rerun; it reads only the three permitted prepared files).

Largest-group sizes are the stored values; I could not recount them (no adjacency is saved). I read the clock's Jacobian terms against the rate law and found them consistent; I did not test them numerically.

### A3. The 64-cell headline is a first-frame peak

The assessment scores the first 64-cell frame. Inside counts over the whole 64-cell stage for the headline arm (strength 8 plus tangential cleavage):

| | Step 0.125, by frame | Mean | Step 0.0625, by frame | Mean | Unchanged model |
|---|---|---:|---|---:|---:|
| 1313 | 17, 11, 9, 7 | 11.0 | 12, 12, 12, 10, 10, 7, 9, 5 | 9.6 | 4 |
| 1314 | 15, 12, 16, 11 | 13.5 | 12, 13, 13, 10, 9, 11, 10, 11 | 11.1 | 7 |

- In 1313 the count falls from 17 to 7 in three steps; at the finer step it ends the stage at 5, one above the unchanged model.
- The mean distance from 22 inside cells is 9.75 on stage means, not the 6.0 quoted for the first frame. At the finer step it is 11.6.
- The assessment notes this decay only for the outer-radial pair. It applies to the headline arm too.

### A4. No transfer to other histories (reported by Codex)

Histories 1311 and 1312 give 10 and 5 inside against 8 and 6 for the unchanged model. Codex reports this plainly. It means the 64-cell gain is specific to the two tuning histories.

### A5. The 128-cell result is the stronger one, in one history

With cohesion and the adaptive clock:

| | First 128 cells | Near 450 pL | Time 27 | Range over the stage |
|---|---:|---:|---:|---:|
| 1314, inside / largest group | 29 / 29 | 24 / 23 | 28 / 28 | 23–29 |
| 1313, inside / largest group | 22 / 20 | 18 / 10 | 16 / 8 | 12–24 |

- 1314 keeps one connected mass. 1313 loses it as the cavity grows. The assessment says so.
- Nine ICM-class cells have an outside face at time 27 in each history (9 of 37 and 9 of 25).
- The cavity is close to the centre (offset 0.06–0.09 of the embryo radius).
- The two adaptive runs were made with different versions of the runner (different file hashes). Codex reports this; they are not a matched pair.

### A6. Size of the apical term (my estimate)

The term adds `8 × (A/S − 1.05 q)` to a cell's outside tension, where A is its outside face and S its equivalent-sphere area. From the saved face areas (three runs that store them), outer cells have A/S of about 0.5–0.7. For a fully activated cell that is about −3 to −4 added to a native coefficient of 1.15, so the net outside coefficient is about −2 to −3.

- This assumes equal cell volumes and full activation; it is an estimate, not a recount.
- A negative outside tension is active spreading. It is far outside the measured range, where trophectoderm tension is positive and rises with lumen pressure. The envelope constraint keeps the model stable, so the run does not show the problem.
- The assessment calls the coefficients exploratory, which is fair, but the sign change should be stated.

### A7. The adaptive clock

- Constant fourfold slowing leaves every inner cell undecided at time 27. The adaptive form gives undecided inner cells at 64 cells (22 of 22 and 24 of 24 ICM-class cells) and partial resolution by time 27 (10 of 25 and 10 of 37 still undecided).
- The open embryo data give 79% double-positive at 32–64 cells, 47% at 64–90, 11% at 90–120 and 5% above 120. The model is right in direction and too slow at the end.
- "Undecided" in the model is not the embryo's double-positive class. Codex says this and offers a proxy that depends on its threshold (at the strictest threshold no cell qualifies).
- The clock is a fitted rule, not a mechanism: it slows the circuit where the data need it slowed.
- It acts from the zygote, so the dry prefix differs from the archived controls. These runs are not matched to them.

### A8. Numerical flags

All 1313 runs at the coarse step, and the 1314 adaptive run, carry the pre-move wet-lens flag at t = 9.375. The only arm that clears it (clearance at nucleation) drops from 17 to 6 inside. The unchanged model carries the same flag (it appears in my runs too), so it is a property of the shared base model, not of Codex's changes.

## B. My search: checks run for this review

The lead: soft seal (cavity outside-face tension × 10, hard enclosure rule off), polarity lock, apolar outside tension raised from pump onset (k = 1.5), weak radial division bias (0.8), ICM–ICM contact tension halved, four relaxation steps per time step.

### B1. Frame by frame (no first-frame effect)

Strict inside counts over the 64-cell stage: 16, 17, 17, 17 (1313) and 16, 16, 16, 16 (1314). Over the 128-cell stage (every second frame): 30–34 and 28–33.

### B2. Histories not used for tuning (64 cells, stage means)

| History | Unchanged model, strict | Lead, strict | Lead, under 10 µm² | ICM class |
|---|---:|---:|---:|---:|
| 1311 | 8.0 | 14.5 | 16.2 | 18 |
| 1312 | 5.8 | 17.0 | 19.8 | 22 |
| 1315 | 5.0 | 14.8 | 18.8 | 20 |
| 1313 (tuning) | 4 | 16.8 | 20.0 | 21 |
| 1314 (tuning) | 7 | 16.0 | 18.0 | 20 |

All inside cells sit in the half opposite the cavity in all five. The layered variant (section C5) also transfers: 8–11 deep cells in each of 1311, 1312 and 1315, with at most one GATA6 cell among them.

### B3. Half the time step (0.0625, 64 cells)

Strict / under 10 µm²: 17.1 / 17.9 (1311), 17.4 / 19.9 (1312), 17.6 / 21.0 (1313), 16.2 / 18.5 (1314). No loss. This is one refinement, to 64 cells only.

### B4. Conservation checks

This morning's 19 runs record them: water-ledger residual 2 × 10⁻⁴ pL (5 × 10⁻⁴ at the half step), envelope volume error below 10⁻⁹, ligand error about 10⁻¹². These are the same as the unchanged model's. **The overnight runs, including all 128-cell runs, did not save these checks.** That was an omission in my runner, now fixed.

## C. Corrections to my overnight statements

### C1. "The cavity stays closed throughout" was wrong

I read a share rounded to three decimals. In the lead runs the cavity has a small face on the embryo surface on 6–65 steps of a run. The largest is 0.9–4.1 µm² in the lead runs. In the relax-1 fate runs it reaches 100 µm² at t = 9.5 and 16 µm² later.

Checked today:

| Seal (64 cells) | Inside under 10 µm², 1313 / 1314 | Steps with an outside face | Largest face |
|---|---:|---:|---:|
| × 10 (lead) | 20.0 / 18.0 | 32 / 61 (to 128 cells) | 0.9 / 2.3 µm² |
| × 30 | 21.0 / 17.0 | 22 / 22 | 1.7 / 5.2 µm² |
| × 100 | 19.0 / 19.0 | 9 / 12 | 0.3 / 0.2 µm² |
| hard rule back on | 11.0 / 10.0 | 0 / 0 | 0 |

So retention does not depend on the leak, but the lead does not pass a strict enclosure gate, and Codex's runs do. The model has no leak law, so these contacts cost nothing but the seal tension.

### C2. "The hard rule rejects every relaxation step" was too strong

With the hard rule back on, every step is still accepted, after about six halvings (1,547–1,609 rejected trial steps in 244 steps). Codex's runs relax under the same rule. What I can say: with my other changes, the hard rule halves the inner mass (10–11 against 19–20) and keeps the cavity nearer the centre (0.12 against 0.22). The rule also carries a centring nudge, so I cannot say which part does it.

### C3. My fate-timing batch tested the wrong thing

`gene_time_scale` multiplies only the GATA6 time constant, which is ten times faster than NANOG's to begin with. Slowing it two- or threefold left labels unchanged in 1314 and nearly unchanged in 1313. Codex slowed both rows and got a large effect. My statement that "no signalling change delays the fates" holds only for the changes I tried; the one that matters was not among them.

### C4. The inside criterion

I reported cells with an outside face under 10 µm². The strict count (no outside face) is lower: 16–18 against 18–21 at 64 cells, and 31–36 against 39–44 at 128 cells. Codex reports strict counts only. On strict counts the embryo figure of 22 at 64 cells is not reached by either model.

### C5. Layering is not yet a result

Raising the cavity-face tension of NANOG-labelled inner cells sorts them deep within the 64-cell stage. In embryos most inner cells are still undecided at that stage and sorting comes later. With fates forming too early, this shows the mechanics can sort, nothing more.

### C6. The lock is doing real work

It holds polarity down on 40–245 cell-steps per run. It is an imposed irreversibility, not an outcome.

### C7. Still not shown for my lead

- 128 cells on more than two histories, or at the finer step.
- Conservation checks at 128 cells.
- The four-step relaxation runs end with 414–455 pL at time 27, against 475–486 pL in the one-step runs. I have not looked at why.

## D. Side by side

| Observable | Embryo | Claude lead | Codex lead |
|---|---|---|---|
| Inside at 64 cells, strict | about 22 (four embryos) | 16–17 (stage mean; 14.5–17 on untuned histories) | 11.0 and 13.5 (stage mean); 17 and 15 (first frame) |
| Holds at half step | — | yes (16–18) | 9.6 and 11.1 |
| Untuned histories, 64 cells | — | 14.5, 17.0, 14.8 against 8, 6, 5 | 10 and 5 against 8 and 6 |
| Inside at 128 cells, strict | no direct count | 31–36 | 28 and 16 at time 27 |
| ICM class at ~128 cells | 36 and 42 (127 and 132 cells) | 40–44 | 37 and 25 |
| ICM-class cells with any outside face, time 27 | — | 8 and 8 of 42 and 40 (0–2 of them above 1 µm²) | 9 and 9 of 37 and 25 (areas not saved) |
| Cavity at time 27 | 335–525 pL (examples) | 414–455 pL | 475–486 pL |
| Cavity offset (share of radius) | off-centre | 0.15 | 0.06–0.09 |
| Strict enclosure | — | fails (faces up to 4 µm²) | passes |
| Undecided inner cells at 64 cells | 79% → 47% double-positive | 0–1 of 20–22 | 22 of 22, 24 of 24 |
| Undecided at ~128 cells | 5–11% | 0 | 10 of 25, 10 of 37 |
| NANOG : GATA6 at ~128 cells | about 48 : 47 | 30 : 12 and 20 : 20 | 17 : 10 and 6 : 9 |
| Outside-tension contrast | apolar/polar about 1.5 | 2.2 | net polar coefficient about −2 to −3 (estimate) |
| Runs behind the lead | — | 169 | 46 |

Both leads were chosen after many variants on the same two histories. Neither count column is a prediction.

## E. Recommendations

1. **Combine and freeze.** Run my mechanics with Codex's adaptive clock through 128 cells on 1311–1315 at both time steps, saving conservation checks and face areas. Use the × 100 seal. Codex's clock function can be imported unchanged.
2. **Score stages, not first frames.** For both models, report the mean and range over each cell stage.
3. **For Codex:** save outside-face and cavity-face areas in every run so the two criteria can be compared; run the 128-cell lead on 1311, 1312 and 1315; state the sign of the net outside tension.
4. **Replace the imposed parts** once the combination holds: the lock, the seal factor, the cohesion factor and the clock are all rules fitted to the target. Each needs either a measured value or a mechanism.
5. **Then register** a confirmation on new histories, with the open Saiz stage table as the fate target and the two closed data sets left closed.
