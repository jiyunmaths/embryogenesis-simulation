# FGF4 own-signal route: assessment (fgf4-own-signal-v1)

Run 12 December 2026, 16:22–18:10, 70 runs, all finished clean. The independent verifier recomputes every outcome and
matches `summary.json`. 9 of 11 forecasts were on the right side; Brier 0.127. Protocol:
`docs/fgf4_own_signal_protocol.md`. Outputs: `output/benchmarks/fgf4-own-signal-v1/`.

## The result

**A cell reading its own FGF4 is what tips labels in the controls study, and it also shapes the model's normal
pattern.**

- When only the cell's own read of its extra secretion is kept, most of the label changes come back, in the same
  direction.
- When only what the neighbours read is kept, fewer cells change, almost all in one history, and they go the other
  way.
- v1's push of the ICM towards PrE also comes through the ICM-like cells' own read.
- Without any redistribution, removing each cell's local read of its own FGF4 makes labels form earlier in 4 of 5
  histories and changes the 64-cell fate map in 3.

## What was tested

Each cell secretes FGF4 into its own extracellular site and reads that site. Sites exchange ligand with their
neighbours about 125 times faster than ligand is lost, so the field is nearly uniform. A cell's **local own read**
(k_c) is how much more of its own secretion it reads than the average other cell does. It is computed each step from
the field equations at that step's geometry. Checked against the field's actual response, it is accurate to 0.1%,
because the local field relaxes 22 times faster than the genes.

In the control, the local own read is 1.6–1.8% of a cell's level at t = 8 (median over cells; up to 2.6–3.5%).

Each of the controls study's four placements of v1's weights was run three ways (radial chassis, histories
1311–1315):

- **full:** as before;
- **own read only:** the field gets normal secretion, and each cell reads its own extra as if it had been placed;
- **neighbours only:** the field gets the placed secretion, but each cell reads its own extra only as much as an
  average other cell does.

A **blind** arm removed the local own read with no placement at all.

## Results

**Replays.** The five full arms replayed the controls study in 24 of 25 runs, in every category. The exception
(reversed placement, history 1312) has identical labels and label counts at every step; the inner/outer flag or
class of a cell differed at 4 steps.

**The split.** Cells with a different label at 64 cells, summed over 5 histories (chart in the session):

| placement | full | own read only | neighbours only | full changes made the same way: own read only / neighbours only |
|---|---|---|---|---|
| v1's rule (ICM-like cells secrete most) | 38 | 50 | 24 | 32 of 38 / 8 of 38 |
| reversed (TE-like cells secrete most) | 50 | 53 | 24 | 40 of 50 / 16 of 50 |
| random, key 1 | 42 | 28 | 18 | 21 of 42 / 8 of 42 |
| random, key 2 | 17 | 32 | 12 | 16 of 17 / 2 of 17 |

- **Which runs changed.** Own read only changed labels in 8 of 10 random runs; full in 7 of 10. Neighbours only
  changed labels in 3 of 10 random runs. Over all placements, 66 of its 78 changed cells are in history 1313, the
  history that changes under every perturbation; the other 12 are in 1315.
- **History 1314** had no lasting change in any of the 12 placement arms.

**Direction.**
- In the own-read-only arms, 157 of 163 changed cells (96%) moved the way their own secretion pointed: towards GATA6
  if their lineage secreted more than normal (mean 1.62 times), towards NANOG if less (0.71 times).
- In the neighbours-only arms the order reverses: cells that moved towards GATA6 had secreted slightly less than
  normal (0.97), and those that moved towards NANOG more (1.16; random placements). Only 25 of 78 changed cells
  follow the own-secretion rule.
- The reason: the total is held fixed, so when one cell secretes more, the others secrete less on average. The
  neighbours' part of the placement therefore runs against the own part (correlation −0.5 to −0.9 per cell at t = 8
  for v1's rule and the reversed rule).
- **Post hoc:** in every arm, 79–100% of changed cells moved the way their total reading moved over t 4.5–10 (more
  read, towards GATA6). The rule is "more FGF4 read, more GATA6". A cell's own secretion is simply the largest
  cell-specific part of what it reads.

**v1's ICM shift** (ICM NANOG share minus control, histories 1311–1315):

| arm | Δshare |
|---|---|
| v1's rule, full | −0.169, 0, −0.058, 0, −0.211 |
| own read only | −0.182, 0, −0.119, 0, −0.263 |
| neighbours only | +0.022, 0, +0.109, 0, 0 |

The ICM moves towards PrE through the ICM-like cells' own read. The neighbours' part pushes slightly the other way.

**Baseline: no local own read (blind arm).**
- **Timing.** 90% of cells were labelled earlier in 4 of 5 histories, by 0.5–4.9 units (t = 8.4–9.3 instead of
  9.75–13.75). History 1311 was 3.25 units later.
- **Fate map at 64 cells.** It differed in 3 of 5 histories. The control's maps are clonal: each 8-cell blastomere's
  descendants share one label, and the 32:32 split follows the founders or the quarter-embryos.
  - 1312 and 1314: two quarter-embryo blocks swapped fates; still 32:32.
  - 1311: three 8-cell clones switched as a whole, three became mixed (salt-and-pepper within the clone), and one
    lost 2 labels; 34:28 with 2 unlabelled.
  - 1313 and 1315: 32 cells differed at 32 cells, but both recovered the control's map by 64 cells.
- Moves: 52 to NANOG, 48 to GATA6, 2 to unlabelled.
- **Mechanism.** NANOG-rich cells secrete more, so they also read more of their own FGF4, which holds them back. The
  own read is a negative feedback on NANOG that slows decisions. Without it, decisions come earlier and land
  differently in sensitive histories.

**Shape.** No coupling seen: cavity water 448.1–448.3 pL at the end in every arm, and 18–23 inner cells at 64 cells
(control 19–22).

## Scores

| item | forecast | P | outcome |
|---|---|---|---|
| O1 | control replays categorically 5/5 | .90 | true |
| O2 | random full arms replay 10/10 | .80 | true |
| O3 | own read only changes labels in ≥ 4 of 10 random runs | .80 | true (8) |
| O4 | own read only makes ≥ 60% of the full random moves | .55 | true (37 of 59, 63%) |
| O5 | neighbours only changes fewer cells than full (random) | .65 | true (30 vs 59) |
| O6 | own-read-only arms: ≥ 70% follow the own-secretion rule | .80 | true (96%) |
| O7 | neighbours-only random arms: < 70% follow it | .75 | true (43%) |
| O8 | own read only moves the ICM towards PrE | .70 | true |
| O9 | blind arm changes labels in ≥ 3 of 5 histories | .35 | **true (missed)** |
| O10 | blind arm's moves go to NANOG more than to GATA6 | .45 | **true (missed, 52 vs 48)** |
| O11 | neighbours only moves the ICM towards PrE | .25 | false |

The pre-registered reading applies: **own-signal route confirmed** (O3–O7 true); **v1's ICM shift came through the
ICM cells' own read** (O8 true, O11 false); **the normal pattern depends on the local own read** (O9 true, with
almost balanced moves).

O9 was missed because I expected that removing the own read would push each cell further the way it already leaned.
Instead it shifted the label time by up to 5 units, and the decisions landed elsewhere.

## What this means

1. **The labels tip on well under 1% of a cell's reading, and the cell's own secretion is the biggest
   cell-specific part of it.** Changed cells' readings moved by 0.1–0.75% on average over t 4.5–10. The tipping comes from the cell's own read, not from where the source sits: random, reversed and v1's
   placements all act the same way.
2. **The model's own read works against the embryo's logic.** In embryos the FGF4-making cells become EPI. In the
   model, a cell that secretes more reads more of its own FGF4 and is pushed towards PrE. The own read's size comes
   from the model's site geometry, not from measured FGF4 transport.
3. **For stage 3 (ICM-only Saiz recalibration):** an ICM-only source will push ICM cells towards PrE through their
   own reads. A calibration on that model would absorb this effect. The decision to fix the response before stage 3
   is the user's.
4. **The decisions are fragile.** The blind arm shows the 64-cell fate map changes when a ~1.6% term is removed.
   Clonal maps switch blocks, and in one history some clones become salt-and-pepper.

## Issues

- **Solver warnings.** 8 warnings of an invalid value in a scipy BDF step appeared. Seven came while only the first
  eight runs (the five control runs and three blind runs) were running; the eighth came later. Which run each came
  from cannot be told from the log. They come from rejected trial steps, and every run passed the solver,
  finiteness, non-negativity and ledger checks. The usual
  divide-by-zero warning (`pocket_body.py:204`) appeared once.
- **Additivity.** The split is exact for the reading in the linear, quasi-static limit. By t = 8, states have
  diverged, so own read only plus neighbours only matches the full arm's reading deviation to within 3–19% (post
  hoc).
- **Post hoc analysis.** `reviews/2026-12-12-claude-fgf4-own-signal-posthoc.py`. Sections 1–4 were written before
  outcomes. Section 5 (fate maps by blastomere, the replay difference) was added after.
- Nothing committed.
