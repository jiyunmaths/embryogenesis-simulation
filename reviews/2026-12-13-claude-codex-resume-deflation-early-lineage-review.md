# Review of Codex's three studies of 13 December

Written 13 December 2026, about 12:25, at the user's request.

Studies reviewed:

- `inner-expulsion-resume270-v1` (assessment 00:57): do the same lineages leave at the same volumes when filling
  resumes after a hold?
- `inner-expulsion-deflation-v1` (assessment 07:30): do exposed inner lineages go back in when the cavity is
  drained from 448 to 270 pL?
- `early-clock-lineage-v1` (assessment 12:15): on the early clock, does an extra division or half the fill rate keep
  the original inner lineages covered?

## How I checked

I recounted every table from the saved histories with my own code
(`/tmp/claude-1000/s/496707558058/scratchpad/codex13/recount.py`), importing nothing from the studies. For the
coarse-step uninterrupted controls in the resume study I used my own `grow` runs from inner-retention-volume-v1
rather than Codex's archive.

**Every number in the three assessments reproduces.** No row differs.

**Disclosure.** early-clock-lineage-v1 overlaps my running study early-clock-division-v1 (registered 08:42). I
opened its results at 12:20, after registration and while my runs were in progress. My forecasts, scorer and
verifier were fixed before that.

## 1. Resume after a hold

**Result, confirmed.** After a 6.4-unit hold at 271 pL, filling resumed and the tracked lineages left at nearly the
same volumes as without the hold.

| history | step | tracked | exits without hold | exits after restart | same lineages | within 10 pL |
|---|---|---|---|---|---|---|
| 1311 | 0.125 | 9 | 5 | 5 | 5 | 4 |
| 1311 | 0.0625 | 10 | 6 | 5 | 5 | 2 |
| 1313 | 0.125 | 11 | 5 | 6 | 5 | 5 |
| 1313 | 0.0625 (sensitivity) | 7 | 4 | 4 | 4 | 3 |

At the end (448 pL) every tracked lineage has the same inside or outside status under both schedules.

**Comments.**

- The pooled "11 of 15" hides a step dependence: 9 of 10 at the coarse step, 2 of 5 at the fine step (5 of 9 with
  the sensitivity run). At the fine step in 1311, three exits come 12–24 pL later after the hold.
- The filling range is 177 pL and one coarse sample is 3.5 pL, so agreement within 10 pL is far from chance. The
  conclusion stands: which lineage leaves, and at what volume, is set by volume on the way up.
- The fine 1313 run failed its registered prefix gate and is correctly labelled as sensitivity evidence.

## 2. Deflation

**Result, confirmed.** Draining from 448 to 270 pL and holding for 6.4 units brings few lineages back.

| history | step | primary cohort | back and still in at the end | same in the 448 pL control | inner cells: at 270 pL on the way up → after deflation | control at the same age |
|---|---|---|---|---|---|---|
| 1311 | 0.125 | 5 | 0 | 0 | 9 → 1 | 0 |
| 1311 | 0.0625 | 7 | 3 | 0 | 10 → 9 | 3 |
| 1313 | 0.125 | 7 | 2 | 0 | 11 → 6 | 4 |
| 1313 | 0.0625 | 4 | 0 | 0 | 7 → 4 | 3 |

The last column is mine; the assessment does not give it. Against the control, deflation adds 1, 6, 2 and 1 inner
cells. Over the broader cohort it is 11 of 73 lineages back, against 0 of 73 in the control.

**Comments.**

- The loss is largely one-way over this window. Returning to the volume does not return the layout.
- The size of the recovery is inside the step noise: 0 against 3 in 1311 and 2 against 0 in 1313 between steps.
  What the four runs do support is that some recovery happens, because the control shows none.
- **A missed reading.** The runs export cavity ligand (about 7 units) but save no labels. This was the place to read
  the cavity-to-fate sign against Ryan 2019, and the user asked for identity and shape to be read together.
- The cause is not identified. Shell thickness was recorded but is not reported. From my stage-1 records, exposed
  ICM-class cells are barely polarised, so polarity-dependent tension is an unlikely lock; that is a guess from
  other runs, not a test.

## 3. Early clock, extra division and half rate

**Result, confirmed** (all 12 rows near 450 pL reproduce).

Readings I add from the same files:

| arm | first 128-cell step: cavity (pL) | inner cells there | inner cells at 270 pL | at 330 pL | at 450 pL |
|---|---|---|---|---|---|
| 64 cells, full rate | — | — | 2–5 | 2–4 | 0–1 |
| 128 cells, full rate | 419–421 | 0, 0, 0, 2 | 2–3 (84 cells) | 0–1 (100 cells) | 0–2 |
| 128 cells, half rate | 209–210 | 20, 14, 23, 20 | 17–23 | 14–21 | 10–18 |

(Order within a cell: 1313 coarse, 1313 fine, 1314 coarse, 1314 fine.)

**Comments.**

- **The extra division does not rescue the full-rate early clock.** By the time 128 cells exist the inner cells are
  gone. The relief by cell number that I found on the late clock (16–24 inner cells at 448 pL with 128 cells) does
  not carry over.
- **Half the rate keeps a mass.** It has 14–23 inner cells when it reaches 128 cells and 10–18 at 450 pL. That is
  about two thirds of the late clock at the same volume and cell number (27–34 at 270 pL, 16–24 at 448 pL).
- Codex's sentence that volume and final cell number alone cannot explain retention is right, and it corrects my
  reading from the late clock. With the deflation result it reads as one rule: the loss is one-way, so what counts
  is the volume the embryo has passed through at each cell number, not the pair it ends with. That is my
  interpretation and it is untested.
- **Step size.** The fine step keeps about a third fewer inner cells in the half-rate arm (15 → 10 and 18 → 12 at
  450 pL). My running study uses the coarse step, so its counts are upper estimates.
- **"Fully covered" is strict.** 0–2 lineages pass it, but 9–13 of 32–48 descendants are inside and 5–6 lineages
  keep at least one. The protocol asked whether the division makes other inner cells: it does (inner cells outside
  the original cohort at 450 pL: 2, 1, 6 and 1). The assessment does not say so.
- **Age.** The half-rate arm reaches 450 pL at t ≈ 42, 16 units after the full-rate arm and past the usual end of
  34.5, with no further division. An embryo of that age would have more than 128 cells. Codex states the age gap.
- Two histories only, chosen because their archived controls stay enclosed.
- No class or label readout, so nothing here says whether the surviving cells are ICM-class or carry both fates.

## What the three results say together

1. On the way up, each lineage leaves at its own volume, whether or not filling pauses (study 1).
2. On the way down, most do not return (study 2).
3. So retention depends on the path. Opening the cavity at 32 cells at full rate destroys the mass before more
   cells arrive; half the rate keeps about two thirds of what the late clock keeps (study 3).

## What this changes for my work

- My summary "loss follows cavity volume per cell number" needs the qualifier "on the way up, and one-way".
- In early-clock-division-v1, `early128` in 1313 and 1314 is the same configuration as Codex's coarse full-rate
  runs, which have no inner cell at the first 128-cell step. If my runs agree, D3 and D4 fail. The study still adds
  three histories, the state at t = 34.5, ICM-class counts and labels, and the radial 32→64 arms.

## Suggested next steps

1. Finish early-clock-division-v1 and read the half-rate arms by class and label.
2. The open design question is the fill schedule. Half rate keeps a mass but gives about 100 pL at 64 cells, under
   the embryo's 150–270 pL; full rate matches the embryo's volume and keeps nothing. A test should ask which is
   wrong: the model's retention at embryo-like volumes, or my volume estimate.
3. Repeat the decisive half-rate arm at the fine step in more histories before relying on its counts.
4. Save labels in any further deflation run.
