# POST HOC: the archived ICM patterns re-scored on the Ollertz cell-graph rule

Claude session, 19 December 2026, late evening. Desk work on archived runs; no simulation.

**This is post hoc and changes no verdict.** The registered study
`reviews/2026-12-19-claude-moran-score/` (prediction sha256 `663a886f…`) was scored earlier
this evening at **2 of 8 true, Brier 0.465**, and that scorecard stands. The graph rule used
here was chosen *after* seeing that result, at the user's request, to put our numbers on the
scale of the nearest published model. Nothing below may be read as a score.

Script: `ollertz_graph.py` (imports the registered `moran.py` unchanged). Output:
`ollertz-output.txt`.

## The headline: the rule change overturns the recommendation that prompted it

I recommended, in `reviews/2026-12-19-claude-similar-studies.md` §8.2, that we adopt the
Ollertz graph rule so our Moran values land on their published scale. **That recommendation
was wrong, and the re-scoring is what shows it.**

Ollertz et al. build their *model's* graph by Delaunay triangulation of cell centres with
every edge longer than the sum of the two radii deleted. But the **experimental** quartiles
they compare against are not computed that way — they are taken from their group's earlier
embryo papers, which use the Fischer cell-graph pipeline (Delaunay on nuclear centroids with
a fixed distance cutoff). Our registered primary variant, `induced_30um`, already uses that
pipeline's 30 µm cutoff. **For comparison against embryos, the registered variant is the
right rule and the radius-sum rule is not.**

The deeper reason the rules are not interchangeable: their cells are spheres moved by a Morse
potential, so sphere overlap is a meaningful contact test. Ours are **space-filling
power-diagram compartments** — there are no gaps between neighbours, so an equal-volume
sphere test deletes real contacts. A Laguerre cell in a random packing has roughly 14 faces;
the radius-sum rule leaves our ICM cells a mean degree of **2.1 to 3.3**, against 8.6 to 9.6
for the plain ICM-only Delaunay. It prunes true neighbours.

So the re-scoring has value as a **robustness check**, not as a recalibration. Read that way
it says two things, one good for the model and one bad.

## 1. What the rule's cutoff actually is in our geometry

Reconstructing a uniform radius from equal partition of the model's dry sphere
(`dry_radius_um = 40`, cells divide and do not grow), so r = 40/n^(1/3):

| stage | cells | radius (µm) | effective cutoff 2r (µm) | mean ICM degree |
|---|---|---|---|---|
| early (32-64) | 13.3-14.6 ICM | 10.9-11.0 | **21.8-22.1** | 2.07-2.90 |
| mid (65-90) | 22.3-26.0 ICM | 9.38 | **18.8** | 2.07-2.86 |
| late (>90) | 34.1-36.4 ICM | 8.25 | **16.5** | 2.48-3.25 |

So the rule is **stricter than our registered 30 µm at every stage, and strictest late** —
exactly where our 30 µm graph was most permissive. The registered scoring therefore ran on a
denser graph than Ollertz's model does. That is worth knowing, and it is the one thing the
re-scoring establishes cleanly.

The self-calibrating reconstruction (r = median nearest-neighbour distance / 2) is a bad
estimator **by construction**: it puts the cut exactly at the median nearest-neighbour
distance, so about half of all nearest-neighbour links are deleted. It gives mean degree
0.57-0.70 and is reported only to show that it degenerates. At scale 0.75 it drives Moran's
index to exactly -1.0000, the signature of a graph reduced to isolated pairs.

## 2. The bad news: the late-stage positives do not survive

The registered reading found late-stage values of +0.000 to +0.219, rising from early to late
as the embryo does. On the stricter graph, three of four histories turn negative:

| history | late NANOG, raw | late NANOG, excess over null |
|---|---|---|
| 1502 | -0.150 | -0.123 |
| 1503 | -0.015 | +0.013 |
| 1504 | **+0.159** | **+0.191** |
| 1505 | -0.100 | -0.068 |
| **median** | **-0.054** | **-0.026** |

Against Ollertz's own late-blastocyst target of **+0.22 raw (+0.244 excess, n≈42)** and their
late ICM organoids at **+0.24 raw**, our model sits near or below zero at every radius scale
that keeps the graph non-degenerate. **The model does not reach the late segregation, on
either rule.** The rise I reported earlier was carried in part by long edges that their rule
deletes, so it was weaker evidence than it looked.

History 1504 is again the outlier — positive at every stage and marker. It was also the
history with the reversed AUC (0.407) flagged earlier in the project. Whatever is different
about 1504 is now visible in two unrelated statistics and deserves its own look.

## 3. The good news: the reversed marker asymmetry is robust

This is the finding the registered study actually produced, and the graph change does not
touch it — it widens it.

| mid stage (65-90 cells) | NANOG | GATA6 | GATA6 − NANOG |
|---|---|---|---|
| embryo (Fischer et al. 2023, excess over null) | **+0.041** | **+0.002** | **-0.039** |
| model, registered `induced_30um` | +0.019 | +0.051 | +0.032 |
| model, Ollertz radius-sum rule | +0.020 | **+0.103** | **+0.083** |

The embryo clusters NANOG and leaves GATA6 at random. The model does the opposite, and does
it *more* clearly on the stricter graph. Per history, the mid-stage GATA6 excess is +0.074,
+0.110, +0.232, -0.020 against NANOG's -0.059, +0.139, +0.093, +0.010.

A second point this sharpens: the asymmetry is a **mid-stage** phenomenon. At late stage both
markers collapse to the same near-zero value (NANOG -0.026, GATA6 -0.049 excess), so there is
no asymmetry left to measure once the fates have locked.

## 4. Sensitivity, stated plainly

Absolute Moran values in our model are **not robust to the graph rule**. Scanning a scale
factor on the reconstructed radius (median over all four histories, excess over null):

| scale | mean degree | early NANOG | mid NANOG | late NANOG | mid GATA6 |
|---|---|---|---|---|---|
| 0.75 | 0.53-0.80 | -0.050 | -0.075 | -0.142 | -0.133 |
| 1.00 | 2.50-3.01 | +0.093 | +0.020 | -0.026 | +0.103 |
| 1.25 | 4.09-4.95 | +0.011 | +0.003 | +0.035 | +0.058 |
| 1.50 | 5.03-6.60 | +0.011 | +0.005 | +0.052 | +0.051 |

Below mean degree ~2 the statistic is degenerate. From degree ~4 upward the medians settle
near zero. **Conclusion: report the NANOG-versus-GATA6 difference, which holds across the
whole usable range, and do not quote absolute values without the graph rule and the mean
degree beside them.**

## 5. Caveats carried forward, and one new one

- **Early stage is still not scoreable.** Median minority-cell counts per ICM: NANOG 0/0/0/0,
  GATA6 1/1/0/1 across the four histories. An index computed on zero or one odd cell measures
  nothing. Unchanged from the registered study.
- **We have no per-cell radius in the archive.** `ctr`, `out_um2`, `cav_face` and `r_env` are
  saved; cell volumes are not. Both radius reconstructions here are assumptions, and the
  equal-partition one ignores the 2:1 volume spread between division waves.
- **New:** the right fix is not to copy their rule but to **save the power-diagram face
  adjacency** the model already computes internally (`full_fit['areas']`), and score Moran's
  index on the model's own contact graph. That is the model's true neighbourhood, it needs no
  radius assumption, and it is what the signalling kernel already uses. It requires a change
  to what runs record, so it applies to future runs, not the archive.

## 6. What to change in the earlier write-ups

- `reviews/2026-12-19-claude-similar-studies.md` §8.2 recommended adopting the Ollertz radius
  rule. **Amended:** keep `induced_30um` as primary for embryo comparison; the radius rule is
  a robustness check only; the real target is the saved contact graph.
- `reviews/2026-12-19-claude-objectives-gaps.md` update 12 reported late-stage positives of
  +0.000 to +0.219 as evidence the model rises early-to-late like the embryo. **Weakened:**
  that rise is graph-dependent and vanishes on a stricter contact rule.
- The reversed asymmetry keeps its place in the gap ranking, with better support than before.
