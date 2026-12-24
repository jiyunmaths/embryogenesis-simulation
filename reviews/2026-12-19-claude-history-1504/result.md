# POST HOC: why history 1504 is the outlier — a stranded ICM clone, and a general labelling defect

Claude session, 19 December 2026, late evening. Archived runs only; no simulation, no forecast.
Scripts: `diagnose.py`, plus three focused checks whose output is saved beside it
(`leave-one-out-output.txt`, `clumps-output.txt`, `satellite-output.txt`,
`satellite-flags-output.txt`, `icm-outer-output.txt`).

**Nothing here changes a registered verdict.** The `moran-score` scorecard (2 of 8, Brier
0.465) stands as scored.

## Bottom line

1504 is the outlier on two unrelated statistics because **four of its "ICM" cells are a
stranded clone sitting on the far side of the embryo, 114° from the main inner mass, with an
exposed outer surface, uniformly NANOG-high**. They cut the ICM contact graph in two, which
inflates Moran's index for both markers at once.

That diagnosis then generalised into something larger than 1504: **the ICM class never
reverts to trophectoderm once acquired.** Cells that are flagged inner but not classed ICM
number **exactly zero** at mid and late stage in all four histories, while cells classed ICM
but *not* inner average **10.3, 11.6, 18.4 and 11.3** at late stage out of ICM sizes of 34–36.
So roughly **a third of the late "ICM" is not inner at all** — half of it in 1504. 1504 is the
extreme of a defect that every history has.

## 1. 1504 is the only history whose ICM comes apart

Connected components of the ICM contact graph, on the registered 30 µm rule:

| stage | 1502 | 1503 | **1504** | 1505 |
|---|---|---|---|---|
| mid, mean components | 1.00 | 1.00 | **1.81** | 1.00 |
| mid, rows split | 0 of 48 | 0 of 48 | **36 of 48** | 0 of 48 |
| late, mean components | 1.00 | 1.00 | **1.40** | 1.00 |
| late, rows split | 0 of 112 | 0 of 112 | **45 of 112** | 0 of 112 |

The other three histories are a single connected mass in **every** mid and late row. On the
stricter radius-sum rule 1504 reaches a mean of 6.0 components at mid with the largest holding
only 63% of the ICM.

And where it splits, fate tracks the split: the median between-clump difference in positive
fraction is **0.415 for NANOG and 0.491 for GATA6**, against 0.10–0.37 for the other
histories' rare split rows.

## 2. What the second clump is

Not a cavity artefact — I checked that first and it is wrong. The two clumps sit at
essentially the **same distance from the cavity** (median gap 0.004 envelope radii), and the
sign of the fate gap agrees with the sign of the cavity-distance gap in only 25 of 76 rows,
i.e. no relation.

What it is instead, from the saved addresses:

| | |
|---|---|
| members | `0010000`, `0010001`, `0010010`, `0010011` — all descendants of `00100` |
| persistence | the same 4 cells in 68 of 76 split rows (3 cells, incl. `001001`, in the other 8) |
| angle from the main ICM mass | median **114°**, range 108–140° |
| radial position | **0.88–0.92** of the envelope radius, against 0.78 for the main mass |
| fate | **100% NANOG-positive, 0% GATA6-positive**, N ≈ 2.24 and G ≈ 0.21 in uniform-state units |
| classed ICM | **144 of 144 rows** |
| flagged inner | **0 of 144 rows** |
| exposed outer surface | **144 of 144 rows**, 200–265 µm² each |
| cavity-facing area | 125–240 µm², so it lines the cavity from the far side |

The lineage is legible: `00100` was inner and undecided at 32 cells; `001001` was inner and
ICM from 44 to 64 cells; its daughters became **outer** at around 84 cells and **kept the ICM
class** to the end of the run.

A small, perfectly homogeneous, spatially isolated component is the ideal Moran inflator —
every internal edge joins same-fate cells and no cross-edge dilutes it. That is why 1504 came
out positive for both markers at every stage and under every graph variant.

## 3. The general defect this uncovered

| | 1502 | 1503 | **1504** | 1505 |
|---|---|---|---|---|
| ICM-class but not inner, mean at early | 1.09 | 0.69 | 1.62 | 1.28 |
| … at mid | 3.77 | 5.44 | **11.67** | 6.40 |
| … at late | 10.30 | 11.59 | **18.42** | 11.29 |
| … max at late | 14 | 20 | **23** | 19 |
| `icm_outer_last` | 14 | 16 | **23** | 11 |
| **inner but not ICM-class, mid and late** | **0** | **0** | **0** | **0** |

The asymmetry is the finding. Inner cells always carry the ICM class, but ICM-class cells do
not have to be inner, and the count grows monotonically with the cavity. This is gap 1 — fates
lock and never unlock — showing up in the **TE/ICM layer** rather than the EPI/PrE layer,
where the project has been looking for it.

It also reframes the inner-mass retention work of 10–13 December. `inner-loss-tracks-volume`
established that the cavity strips inner cells in proportion to its volume per cell. This says
what becomes of the stripped cells: they keep the ICM label, so the **ICM count stays healthy
while the inner mass does not**. Two measures that the project has been treating as one.

`icm_outer` was added to the stopped `engulfment-threshold` study on 13 December and has been
recorded as `icm_outer_last` in every run since. I can find no analysis of it in any
`docs/*.md` or review, so it appears to have been logged and never read.

## 4. What this does to the spatial result

The honest check is leave-one-out, and the main finding survives it. Mid stage, excess over
the −1/(n−1) null:

| rule | set | NANOG | GATA6 | GATA6 − NANOG |
|---|---|---|---|---|
| registered 30 µm | all four | +0.0235 | +0.0739 | +0.0504 |
| registered 30 µm | **without 1504** | +0.0061 | +0.0475 | **+0.0414** |
| registered 30 µm | one-piece ICM rows only | +0.0103 | +0.0520 | +0.0417 |
| radius-sum | all four | +0.0202 | +0.1030 | +0.0828 |
| radius-sum | **without 1504** | −0.0016 | +0.0738 | **+0.0754** |
| — | **embryo** | **+0.041** | **+0.002** | **−0.039** |

The asymmetry loses about a fifth of its size and keeps its sign, so it is not 1504's doing.
Dropping 1504 actually **sharpens the statement**: the model's NANOG index goes to
approximately zero (+0.006, or −0.002 on the stricter rule) while GATA6 stays clearly positive.
So:

> **The embryo clusters NANOG and leaves GATA6 at chance. The model clusters GATA6 and leaves
> NANOG at chance.** Each marker is near the null in the other's case — a clean reversal, not a
> difference of degree.

Per-history mid-stage values show how far out 1504 sits: GATA6 excess +0.053, +0.050,
**+0.269**, +0.030 on the registered rule.

## 5. What follows

1. **Every ICM-restricted measurement in the project needs re-reading.** `shares64`, the
   EPI/PrE ratios, the fate-prediction AUC and the Moran scoring all select on `cls == 'I'`.
   At late stage 29–51% of that set are cells with an exposed outer surface. For spatial
   statistics in particular, a shell is not a mass.
2. **Report ICM-class and inner counts separately** from here on, and add the ICM-but-outer
   count to any ICM table. The quantity is already in every archived run.
3. **The AUC story is plausible but unverified.** Four pure-EPI cells in a different
   signalling environment from the main mass would plausibly invert a whole-ICM
   signal-to-fate ranking, which is 1504's other anomaly (0.407 against 0.73/0.77/0.73). I
   could not test it: the archived rows save N and G but no ERK or signal, so the AUC cannot
   be recomputed per clump from this data. The test is to recompute it within each connected
   component, which needs the signal saved.
4. **1504 is not noise and should not be dropped.** It is the same defect as the others, three
   cells' worth further along. Dropping it would hide the mechanism.

## 6. Caveats

- "Inner" here is the model's own per-cell flag, cross-checked against a non-zero exposed
  outer area; the two agree on all four satellite cells in all 144 rows. I did not check
  whether the inner flag and the outer-area test ever disagree elsewhere.
- Four histories is not a sample. The ICM-but-outer counts differ by a factor of ~1.8 between
  1504 and the rest, which is suggestive, not established.
- Whether an ICM cell with an exposed surface is wrong *biologically* depends on the polar
  trophectoderm, which this model represents only through the TE/ICM class. The internal
  inconsistency — ICM class on a cell the same model calls outer — stands regardless.
