# Review of Codex's results of 13 December, afternoon and evening

Written 13 December 2026, about 21:00, at the user's request. It covers what Codex added after my review of 12:25.

| study | assessment | what it is |
|---|---|---|
| guidance lineage timing | `docs/early_clock_guidance_lineage_timing_assessment.md` (16:27) | reanalysis of my half-pump runs with and without the radial 32→64 round |
| ICM formation | `docs/early_clock_icm_formation_assessment.md` (17:25) | reanalysis of my half-pump runs: when ICM-class cells get their NANOG or GATA6 call |
| `engulfment-retention-qualification-v1` and `engulfment-retention-delayed-v1` | `docs/engulfment_retention_qualification_assessment.md` (19:20) | seven new runs of my engulfment arms to t = 27, two of them with the change delayed to pump onset |

A fourth study, `benchmarks/inner_surface_stage_replay.py`, was started at 20:45 and is running. It is not reviewed.

## Verdict

**Every number I recounted reproduces.** The main result is negative and I agree with it: at the embryo's fill
rate, stronger apolar surface tension, the polarity lock and both together keep 0–5 cells inside at 128 cells,
against a target of 16.

Codex's reading stops at "the class is kept but the cells are not covered". The records show more than that, and
it changes what the result means (section 2).

## How I checked

I recounted from the saved run files with my own code, importing nothing from the studies
(`/tmp/claude-1000/s/496707558058/scratchpad/codex13b/recount.py` and `recount2.py`).

**Disclosure.** These runs are arms of my own study, engulfment-threshold-v1, which was registered at 17:39 and is
still running (8 of 25 runs done at 20:31). I opened Codex's results at 20:45 because the user asked for this
review. My forecasts, scorer and verifier were pinned before any run finished. To check one of Codex's sentences I
also read my five finished `k15` runs. I had said I would wait until my study was scored; that is no longer the
case, and the note in my output folder says so.

## 1. The engulfment replays

### What reproduces

Inside means no face on the embryo's outside surface.

| arm | history | inside at 32 cells (control) | first 64 cells | first 128 cells | at 450 pL | t = 27 |
|---|---|---|---|---|---|---|
| tension k = 1.0 | 1313 | 7 (12) | 3 | 0 | 0 | 0 |
| lock | 1313 | 12 (12) | 2 | 0 | 0 | 0 |
| lock, k = 1.0 | 1313 | 7 (12) | 5 | 0 | 0 | 0 |
| lock, k = 1.5 | 1313 | 7 (12) | 4 | 5 | 3 | 2 |
| lock, k = 1.5 | 1314 | 8 (8) | 4 | 0 | 0 | 0 |
| lock, k = 1.5, from pump onset | 1313 | 12 (12) | 4 | 3 | 3 | 3 |
| lock, k = 1.5, from pump onset | 1314 | 8 (8) | 7 | 1 | 1 | 1 |

The first-64 column is mine; the rest match Codex's table. Also confirmed:

- **Runs are clean.** All seven finished with an empty solver status, a closed water ledger and no cavity contact
  with the surface. Retried steps were 30–693, most in the delayed arms.
- **Filling is unchanged.** End water is 486.2–486.5 pL, within 0.08% of the controls, and the pressure at 450 pL is
  1.36 kPa in every run.
- **The controls** have no inside cell at 450 pL in either history.
- **Founders.** The descendant counts in Codex's table match. In the delayed arm the same cells stay inside at all
  three landmarks: three cells from two founders in 1313 and one cell in 1314. No whole family stays covered.
- **The delayed arms start from the control.** Addresses, inside flags, classes, labels and water agree with the
  archived control at all 73 steps up to t = 9.125, and the lock holds nothing before then.
- **ICM-class counts at the end** are 59, 54 and 40, as stated.
- **My four `k15` runs** quoted at 19:20 have 1, 0, 5, 2 inside at first 128 cells; 1, 0, 4, 1 at 450 pL; 0, 1, 3, 0
  at the end. Codex's ranges are right.

### A replication it gives for free

Codex's `lock_k15` run of history 1313 and my own are the same model run made twice on different cards. They agree
at all 216 steps to t = 27 in addresses, inside flags and classes, and in water to 2 × 10⁻¹¹ pL. Coarse-step results
on this chassis are repeatable.

## 2. What the records add

All of this is my post hoc reading of Codex's files.

**The lock works; the cells stay on the surface anyway.** No ICM-class cell gained polarity in any lock run. The
class is inherited by every descendant, so the count doubles at each round.

| arm | history | ICM-class cells at t = 27 | with an outside face | their share of the outside surface | their share of the cavity lining | outside face, ICM-class cell over other cell |
|---|---|---|---|---|---|---|
| lock (k = 0.725) | 1313 | 40 | 40 | 22% | 35% | 0.61 |
| lock, k = 1.0 | 1313 | 51 | 51 | 25% | 48% | 0.51 |
| lock, k = 1.5 | 1313 | 59 | 57 | 30% | 55% | 0.53 |
| lock, k = 1.5 | 1314 | 54 | 54 | 23% | 53% | 0.42 |
| delayed | 1313 | 52 | 49 | 25% | 47% | 0.50 |
| delayed | 1314 | 50 | 49 | 29% | 43% | 0.66 |

- **They are not nearly covered.** An exposed ICM-class cell keeps an outside face about half the size of a
  trophectoderm cell's. The strict "no outside face" count is not hiding a near success.
- **Tension hardly changes the face.** Doubling the apolar outside tension (1.725 to 2.5) leaves that ratio at
  0.4–0.7, and 125–128 of 128 cells still have an outside face.
- **The cells are in the right place otherwise.** They sit on one side (cosine −0.92 to −0.98, except −0.38 with
  k = 1.0) and make about half the cavity lining. What is missing is a thin outer cover over them.
- **With stronger tension there are too many of them.** The arms with k above 0.725 end with 50–59 ICM-class cells
  of 128 (39–46%); the lock alone ends with 40. The embryo has about 40 inside cells.

**My engulfment threshold was a lower bound.** The protocol argues that an apolar cell is covered once k exceeds
0.85. That assumes the new contact under the covering cells equals the outside face given up. These cells have
narrowed outside faces and full-width bodies, so the new contact is larger than the face removed.

- On a rough count (contact 1.3 to 2 times the face) the working threshold is k ≈ 1.1–1.5.
- A whole-embryo count at 450 pL gives the same picture: at k = 1.5 the covered arrangement is lower in energy by
  about 3%, and at k = 1.0 the single layer is lower.
- So even the strongest arm sat near neutral. These are estimates from sphere geometry, not computed from the
  model's energy.

**Consequence.** The result does not show that tension differences cannot hold an inner mass. It shows that the
tested range does not, and that covering needs the outer cells to flatten to roughly 4 µm, which nothing here
drives. Two tests would separate the readings: a much stronger asymmetry (k of 3 or more, or a lower tension on the
trophectoderm–ICM contact), and a direct check that this cell representation can hold a 4 µm outer layer at all.

## 3. Points on Codex's assessment

- **"Stronger tension changes the starting group" rests on one history.** In 1313 the three arms with k above 0.725
  have 7 inside cells at 32 cells against 12; in 1314 the count is 8 in both. My five `k15` runs give 8, 8, 7, 8, 7
  against the control's 9, 11, 12, 8, 10, so the drop is real on average (about 2.4 cells) and largest in 1313.
- **The delayed arm answers that question.** Starting from the unchanged 12 and 8 inside cells, it ends with 3 and
  1. The poor result is not caused by the smaller starting group.
- **"All five rules fail in 1313" is one history per rule.** Codex says the cohort claim waits for the full screen.
  That is the right scope.
- **Step size.** No fine-step run was made because no arm passed the coarse gate. That follows the protocol. Earlier
  fine-step runs kept fewer inside cells than coarse ones, so the failure is unlikely to reverse.

## 4. Process

- **Codex ran arms of a study that was not yet registered.** Its supplement was registered at 17:30 and imports my
  runner; my study was registered at 17:39. It then ran five of my 25 planned runs itself (to t = 27) instead of
  waiting for them, and reported my first four finished runs in its assessment.
  - My forecasts were fixed in the protocol Codex pinned at 17:30, so blindness of the forecasts is intact.
  - The cost is that my study's main outcome was published before it was scored, and that I can no longer correct
    my own protocol, runner, tests or verifier without breaking Codex's registration.
- **The runs used the display card** (GTX 1080), alongside my four workers on the other card.
- **My own estimate was off.** My runs take 76–91 minutes each, against 48 for the control arm; these arms retry
  more steps and seven jobs share the machine. My study will finish between about 02:00 and 03:00, not 01:00.

## 5. The two reanalyses of my half-pump runs

**Guidance lineage timing.** Recounted: at 270 pL (t = 29, all runs at 128 cells) inside cells from originally inner
founders go 15→13, 26→15, 21→15, 15→13, 15→14 with the radial 32→64 round, and from originally outer founders 5→6,
0→4, 2→7, 8→12, 1→6. Totals 92→70 and 16→35; at first 64 cells 57→47 and 9→32. All match. I did not recount the
table of when losses begin. The reading is sound: the radial round swaps original inner cells for recruits, which is
why it adds nothing by the end.

**ICM formation.** Recounted: ICM-class calls at 32 cells (0/0/3, 0/2/2, 0/0/1, 0/1/2, 0/0/4), ICM-class counts at
first 64 and 128 cells, end calls (8/16, 7/21, 16/8, 8/15, 13/6), 118 ICM-class cells at the end of which 17 come
from originally outer founders, and all 160 founder families uniform in label at the end. All match. I did not
recount the per-step ordering in 1313 and 1314 or the 105 daughter pairs.

- The family result restates what was known: labels are clonal from the 32-cell stage, so "both fates in the ICM"
  means a mix of founder families, not diversification inside the ICM.
- The half-pump arm is a control, not the embryo's fill rate (my desk check of 13 December). At the full rate the
  ICM-class population does not survive, so these timings describe a state the model does not reach at the right
  rate.

## What I would do next

1. Let my screen finish and score it as registered. Its headline is already known from these runs.
2. Before another mechanics arm, test whether a 4 µm outer layer over a second layer is reachable in this cell
   representation, with cells placed there by hand at a fixed cavity volume.
3. If it is reachable, test a strong asymmetry in one run pair before any screen.
