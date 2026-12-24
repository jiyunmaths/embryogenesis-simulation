# FGF4 own-signal route: protocol (fgf4-own-signal-v1)

Registered before any outcome. Runner: `benchmarks/fgf4_own_signal.py`. Verifier (written before outcomes):
`reviews/2026-12-12-claude-fgf4-own-signal-verify.py`. Tests: `tests/test_fgf4_own_signal_study.py`.
Follows fgf4-location-controls-v1 (`docs/fgf4_location_controls_assessment.md`).

## Question

In fgf4-location-controls-v1, moving v1's FGF4 weights to random or reversed cells (same total) re-sorted NANOG/GATA6
labels in 7 of 10 random runs and 3 of 5 reversed runs. Each changed cell's direction followed its own lineage's
secretion during t 4.5–10: 85% of changed cells moved towards GATA6 if their lineage secreted more than normal and
towards NANOG if less (100% in v1's ICM arm, 76–94% in the others). The sensed level each cell read moved by only
1–2%.

Two questions:

1. **Placement.** Is that because a cell reads its own extra secretion at its own site (the own-signal route), or
   because of what its neighbours secrete (the field route)?
2. **Baseline.** Without any placement, does the model's normal NANOG/GATA6 pattern depend on cells reading their
   own secretion locally?

## What a cell reads

Each cell secretes FGF4 into its own extracellular site and reads that site plus a cavity share (`sense @ F`). Sites
exchange ligand with their neighbours about 125 times faster than ligand is lost, so the field is nearly uniform,
and each cell's reading has three parts:

- the pool, shared by every cell;
- its neighbours' local excess;
- its own local excess: the extra it reads of its own secretion because the secretion enters its own site first.

Within a network step the geometry is fixed. The quasi-static reading is then `K (s N)`, with
`K = sense M⁻¹ route` and `M = diag(loss) + l² L`, built from the routed network's own matrices (cavity bodies
included). Here s is the secretion capacity and N the NANOG concentration. Cell c's **local own read** is

    k_c = K_cc − mean_{i ≠ c} K_ic

that is, how much more of its own secretion it reads than the average other cell reads of it. The pool part, which
every cell reads equally, is left in.

**Accuracy** (`tests/test_fgf4_own_signal_study.py`, history 1316 at t = 7.5, 16 cells):
- The slowest field mode (the pool) relaxes at 10.1 per unit time. The next mode, the first local one, relaxes at
  220 per unit, 22 times the gene rate (1/τ_g = 10).
- After one study step (0.125), the field's local response to a step in one cell's secretion is k_c within 0.10% for
  every cell.

**Structure on the check history** (history 1316 at step 0.5, read from the build check's records; no label or count
was read):
- **The local own read in the control.** As a share of each cell's level it is 2.7% at 8 cells, 1.9% at 16 cells
  (t = 7), 1.6% at t = 8 (1.1–2.7% across cells) and 1.3% at t = 10.
- **The placements at t = 8.** The rms over cells of the quasi-static deviation, relative to the level, is 1.1–1.35%
  for the own part and 0.9–1.4% for the total.
- **The field part** (everything except the own part) is about 0.6–0.7 of the own part, and runs against it. The
  total is held fixed, so when one cell secretes more the others secrete less on average. The own part's variance is
  0.84–1.36 times the total's, and the two correlate at 0.78–0.84. For v1's rule the field part correlates with the
  own part at about −0.5 at t = 8, and less later.

## Design: split each placement into the own read and the rest

Every arm adds a term κ_c N_c to the level cell c reads. It sits inside the memory gain, as the field level does:
the genes see gain·(sense @ F + κ N) + offset.

| mode | field secretion | added term κ_c N_c | meaning |
|---|---|---|---|
| full | s f N | 0 | the controls study's arm, run again |
| field | s f N | − k_c (f_c − 1) s_c N_c | cell c reads its own extra secretion only as an average other cell reads it; everyone else reads it in full |
| self | s N | + k_c (f_c − 1) s_c N_c | only cell c reads its own extra, locally; the field gets every cell's normal secretion |
| blind | s N | − k_c s_c N_c | no placement; each cell reads its own secretion only as an average other cell reads it |

- f is the controls study's placed factor, with the same rules and salts. It is recomputed each step from the run's
  own state, rescaled to the all-cell total at the step start, and exactly 1 before compaction (t = 4.5).
- In the linear, quasi-static limit, full = field + self for every cell: the split is exact at the level of the
  reading. Labels feed back through secretion and mechanics, so the arms then diverge on their own.
- The blind arm acts from the first step. It removes the local own read but keeps each cell's share of the pool.
- k_c is recomputed at every step from the current geometry.

**Arms** (radial chassis: radial divisions, unequal inheritance, embryo sign k 0.725, late clock; histories
1311–1315; 14 arms, 70 runs; 64 cells; GPU energy gradient; no model file edited):

| placement | full | own read only | field only |
|---|---|---|---|
| none (control) | `rad_all` | | |
| none, no local own read | | | `rad_blind` |
| v1's rule (ICM-like cells secrete most) | `rad_icmsrc` | `rad_icm_self` | `rad_icm_field` |
| reversed (TE-like cells secrete most) | `rad_mirror` | `rad_mirror_self` | `rad_mirror_field` |
| random order, key 1 | `rad_rand1` | `rad_rand1_self` | `rad_rand1_field` |
| random order, key 2 | `rad_rand2` | `rad_rand2_self` | `rad_rand2_field` |

The five full arms run the controls study's code exactly (the added term is zero, and the parent network's code runs
unchanged), so they are categorical replays.

## Records

As the controls study, plus per step up to 64 cells (t ≤ 18.625), per cell:
- s (secretion capacity), k_c, K_cc, κ_c, and the added term κ_c N_c at the step end;
- the quasi-static level K (s f N) of the field;
- the local own read k_c s_c f_c N_c;
- the placement's quasi-static deviation K((f − 1) s N) and its own part k_c (f_c − 1) s_c N_c.

`sensed` is the field level sense @ F; the level the genes read is sensed + added (before gain and offset).

## Measurements

- **Changed cells:** cells whose label at 64 cells (t = 18.625) differs from this study's `rad_all` in the same
  history, matched by address. A **move** is a changed cell with its new label.
- **Shared changes:** for each placement, the full arm's moves that the own-read-only (or field-only) arm makes too:
  same cell, same new label.
- **Lineage exposure:** the mean placed factor f of the cell, or the ancestor it descends from, over 4.5 < t ≤ 10.
  In own-read-only arms this is the factor of what the cell reads of itself; in field-only arms, the factor of what
  it sends to others.
- **Sign rule:** a changed cell follows it if it moved towards GATA6 with exposure above 1, or towards NANOG with
  exposure below 1.
- **ICM shift (Δshare):** the NANOG share among ICM-class cells (classes from the saved u and v) at 64 cells, minus
  the control's.
- **Blind moves:** the blind arm's changed cells by new label (NANOG, GATA6, unlabelled).
- **Replays:** categorical equality with the controls study's run of the same arm and history: per step the
  addresses, inner flags, classes and label counts; at every mark the labels.
- **Unscored:** changed cells at every mark, whole-embryo N:G, 90% labelling delay, per-cell sensed deviation at
  t = 8, size of the added term, the quasi-static shares at t = 8, end water.

## Forecasts

| item | forecast | P |
|---|---|---|
| O1 | `rad_all` replays the controls study's control categorically in all 5 histories | .90 |
| O2 | `rad_rand1` and `rad_rand2` replay the controls study's arms categorically in all 10 runs | .80 |
| O3 | the own-read-only random arms change at least one label at 64 cells in at least 4 of 10 runs | .80 |
| O4 | the own-read-only random arms make at least 60% of the full random arms' moves (same cell, same new label), pooled over both keys and all histories | .55 |
| O5 | the field-only random arms change fewer cells than the full random arms, summed over both keys and all histories | .65 |
| O6 | in the own-read-only arms (all four placements pooled), at least 5 cells change and at least 70% of them follow the sign rule | .80 |
| O7 | in the field-only random arms, fewer than 70% of changed cells follow the sign rule, or fewer than 5 cells change | .75 |
| O8 | `rad_icm_self` moves the ICM towards PrE: mean Δshare below 0, and below 0 in at least 2 histories | .70 |
| O9 | `rad_blind` changes at least one label at 64 cells in at least 3 of 5 histories | .35 |
| O10 | `rad_blind`'s moves, pooled over histories, go to NANOG more often than to GATA6 | .45 |
| O11 | `rad_icm_field` moves the ICM towards PrE (as O8) | .25 |

**Rules for undefined values.**
- A forecast whose runs are not all finished is not scored.
- A missing or misaligned record (addresses differ, steps not aligned) makes O3–O11 false where it is needed.
- O4 with no full-arm change is false.
- O6 needs at least 5 changed cells with an exposure. O7 is true with fewer than 5.
- O8 and O11 need every history's Δshare (an ICM without labelled cells makes them false).

## Reasoning (not blind)

The forecasts use the controls study's results and the structure numbers above.

- **O1, O2.** The full arms run the controls study's code; a test shows them bitwise equal to it on the CPU up to
  t = 7.5. The controls study's replays of v1 matched in 10 of 10 runs. The random arms have never been replayed, and
  GPU runs are not bitwise repeatable.
- **O3.** At t = 8 the own part of a random placement is as large as the whole deviation. The full random arms
  changed labels in 7 of 10 runs, and a 1/1000-strength copy of v1 changed nothing.
- **O4.** Per cell, the own part and the total correlate at about 0.8. The field part runs against the own part, so
  the cells with the largest own extra get a larger push in the own-read-only arm than in the full arm, and the full
  arm's changes should mostly recur. Against this: changes at 64 cells are lineage blocks after cascades, and a
  different block tipping first can change the cascade.
- **O5.** The field part is about 0.6–0.7 of the own part and runs against it, so fewer changes are expected. But
  history 1313 changed 9–30 cells under every placement, so the totals depend on one history.
- **O6.** In the own-read-only arms, a cell's own extra is the only direct push. The controls study had 85% of changed
  cells on the sign rule, pooled.
- **O7.** The field part runs against each cell's own exposure, so field-driven changes should break or reverse the
  sign rule.
- **O8.** For v1's rule, the own part is larger than the total (variance 1.36 times at t = 8), so the ICM-like cells
  get a larger push towards GATA6 than in v1. v1 moved the ICM towards PrE in 3 of 5 histories.
- **O9.** The local own read is about 1.6% of the level at t = 8, but it is largest for the cells with most NANOG.
  Removing it pushes each cell further the way it already leans, rather than redistributing. Uniform gain changes of
  up to 15% left the 32:32 split intact (control-split-v1). So changes are expected in fewer than 3 histories.
- **O10.** Removing the own read lowers every level, which favours NANOG. But more NANOG cells secrete more and raise
  the pool again, and re-sorting tends to swap labels in pairs.
- **O11.** For v1's rule the field part runs against the own part. In the field-only arm, the ICM-like cells read
  slightly less than in the control, which favours EPI or no change.

## Interpretation fixed in advance

- **Own-signal route confirmed (random placement):** O3, O4 and O6 true, with O5 and O7 true. Changes come with the
  cell's own read, and the field route alone changes fewer cells and loses the sign rule.
- **Own-signal route sufficient but not the whole story:** O3 and O6 true but O4 false, or O5 false. The own read
  tips labels, but the field route also tips them, or the cells that tip differ.
- **Not the own-signal route:** O3 false, or O6 false. Then the controls study's sign rule came from neighbours or
  from lineage structure, not from each cell's own read.
- **v1's ICM shift:**
  - O8 true and O11 false: it came through the ICM cells' own read.
  - O8 false and O11 true: it came through the neighbourhood (the ICM-like cells are clustered).
  - Both true: both routes act.
- **Baseline:** O9 true means the model's normal pattern depends on cells reading their own secretion locally; O10
  gives the direction. O9 false means the local own read matters only when secretion is redistributed.
- Whatever the result, the realism question remains open: in embryos, the FGF4-making cells are EPI precursors, and
  the model's own-read size is set by its site geometry, not by measured FGF4 transport.

## Rules

- Registered before any outcome; each run once; failures kept; no rescue.
- The build check (history 1316, step 0.5, every arm, through summary and scoring) prints no outcome. Structure
  numbers from the check's records (own-read shares, self share of the deviation) were read to set forecasts. No
  label or count was read.
- The verifier was written before outcomes and is pinned.
- Pinned: this protocol, the runner, the verifier, the tests, the controls study's runner and its 25 replay-arm run
  files, and every model and chassis file the runs import.
