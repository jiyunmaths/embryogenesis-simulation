# The enclosed host sits at the turning point of the one-cell threshold, and coupling holds it there

13 November 2026 (Claude session). Protocol `enclosure-fold-v1`.
[Method](enclosure_fold.md), [protocol and forecast](enclosure_fold_protocol.json).

**Without noise, an enclosed N-dominant cell on the ring is not lost at any
conductance from a quarter to twice the reference value.** At the reference
conductance its ligand input is 0.055% below the input at which an isolated
cell would switch. That closeness is not a coincidence of the value 0.0825:
the host stays within 1% of the threshold from 0.775 to 1.2 times the
reference. When conductance is lowered further the host reaches the threshold
and then moves past it smoothly, with falling N and falling input, instead of
switching. My forecast that it would be lost within 10% below the reference
was wrong.

All 17 numerical gates pass, both correspondence checks pass, and the two
solvers agree on every event. The run took 351 seconds on two low-priority
threads. This is a noise-free, idealised calculation.

## One cell at constant input

| Quantity | BDF | Radau |
|---|---:|---:|
| N-dominant state kept up to input | 0.1031552 | 0.1031552 |
| N-dominant state lost from input | 0.1031561 | 0.1031561 |
| Largest eigenvalue at the kept side | -0.0017 | -0.0017 |
| G-dominant state kept down to input | 0.0533221 | 0.0533221 |

Between inputs 0.0533 and 0.1032 a cell can hold either state. The uniform
background settles coactive at ligand 0.0585.

## Ring, reference conductance

| Host context | Input here | Saved noise-free input | Margin below threshold |
|---|---:|---:|---:|
| No N-dominant neighbour | 0.08357 | not compared | 19.0% |
| One N-dominant neighbour | 0.09401 | 0.0944 | 8.9% |
| Both neighbours N-dominant | 0.10310 | 0.103117 | 0.055% |

The idealised background reproduces the saved inputs to within the registered
limits (differences 1.9e-5 and 3.9e-4), so the calculation stands in for the
saved preparations at this level.

## Ring, conductance sweep with both neighbours N-dominant

| Conductance / 0.0825 | Host input | Margin | Host N / bound |
|---:|---:|---:|---:|
| 2.0 | 0.09672 | 6.2% | 0.980 |
| 1.5 | 0.10024 | 2.8% | 0.975 |
| 1.2 | 0.10225 | 0.88% | 0.968 |
| 1.0 | 0.10310 | 0.055% | 0.961 |
| 0.95 | 0.10316 | -0.000% | 0.958 |
| 0.8 | 0.10256 | 0.58% | 0.947 |
| 0.5 | 0.09766 | 5.3% | 0.913 |
| 0.25 | 0.09783 | 5.2% | 0.914 |

Reading against the registered decisions:

- **Tuned to 0.0825:** not met. The host is not lost at 0.9 or anywhere else.
- **Held near threshold:** met. 18 consecutive sweep points (0.775 to 1.2)
  have margin below 1%; 5 points (0.9 to 1.0) have margin below 0.1%.

Below about 0.95 the host has lower N and lower input than at the threshold.
For an isolated cell at fixed input such states are unstable. Here they are
steady, and the only difference is that the host's own secretion falls as its
N falls, which lowers its input. I read this as the host being stabilised by
its own ligand feedback; that reading is an interpretation and was not tested
by an intervention.

![Host input and N level along the sweep](images/enclosure-fold.png)

## More neighbours

Host kept N-dominant at every k for every degree at the reference per-edge
conductance, and also at the conductance nearest 2/degree. Margins with all
neighbours N-dominant:

| Neighbours | Margin at per-edge 0.0825 | Margin at equal total conductance |
|---:|---:|---:|
| 2 | 0.055% | 0.055% |
| 3 | 6.0% | 1.5% (at 0.675) |
| 4 | 4.7% | 0.20% (at 0.5), already past the turning point |
| 6 | 9.4% | 1.2% (at 0.325), already past the turning point |

- With per-edge conductance fixed, a fully surrounded host with 3 to 6
  neighbours is as far from the threshold as a ring host with one N-dominant
  neighbour. More edges drain more ligand to the background.
- Every degree shows the same shape: input rises as conductance falls, touches
  the threshold, then turns back.
- Only two conditions lose the host: 4 of 4 at 0.375 and 6 of 6 at 0.3. Both
  go to coactive, not G-dominant, and the host is the first cluster cell lost.

## What this changes in the noise studies

- "Loss depends on ongoing noise" stands, and is not fragile to conductance in
  the way my review suggested. Without noise the ring host is never lost.
- The enclosed host at the reference conductance sits where the cell's own
  restoring force is weakest (largest eigenvalue -0.0017 for the isolated cell
  just below threshold). That is the likely reason modest noise is enough, and
  why loss is far more frequent at system size 100.
- Feed-forward probes remove the host's ligand feedback. On this picture that
  is the thing holding the coupled host, so probe loss rates and probe
  G-dominant endpoints overstate what a coupled host does. The saved coupled
  hosts mostly ended coactive, as the two deterministic losses here do.
- The ring's two-neighbour geometry is the most sensitive case tested. The
  enclosure effect under noise may be much weaker at 3 to 6 neighbours with
  the same per-edge conductance. That is a forecast, not a result.

## Forecast against outcome

| Forecast | Outcome |
|---|---|
| Threshold 0.10314 to 0.10318 | 0.103155: met |
| G-dominant state persists at 0.06 | kept down to 0.0533: met |
| Background coactive | met |
| Correspondence checks pass | met |
| Ring, k=2: host lost between 0.90 and 0.975 | never lost: wrong |
| Ring, k=2: 2 to 10 narrow-margin points | 18: wrong |
| Ring, k=1: lost between 0.5 and 0.85 | never lost: wrong |
| Ring, k=0: lost between 0.3 and 0.7 | never lost: wrong |
| All neighbours N-dominant loses a cell at 1.0 for degrees 3, 4, 6 | none lost: wrong |
| Half the neighbours N-dominant keeps the host at 1.0 | met |
| Loss conductance does not decrease with k | trivially met (two losses, both at k = degree) |

I expected a fold in the coupled system and there is none in the tested range
on the ring. The feedback I mentioned as a candidate in the review is the
dominant effect.

## Checks

- 17 numerical gates pass: every sweep point settled (largest rate below
  1e-9), exchange sums below 1e-15, no negative state, identical thresholds
  and events between solvers, reference inputs equal to 6e-17. Largest state
  difference between solvers anywhere is 5.5e-8.
- A plain-loop recount of the host-loss event in all 19 conditions matches.
- Six tests passed before the run, including a bisection on a toy system with
  a known threshold.
- The figure was inspected.

## Limits

- One preparation path (downward sweep from a relaxed state at twice the
  reference). Other steady states may exist; no upward sweep was run.
- Uniform coactive background and identical cluster cells. The saved
  preparations have mixed backgrounds; only the two reference inputs were
  compared.
- Circulant graphs with 16 cells: at degree 4 and 6 the host's neighbours are
  neighbours of each other, and at degree 6 the cluster is 7 of 16 cells.
- Per-edge conductance and unit capacity are modelling choices; an embryo's
  contact geometry is not represented.
- The stabilisation-by-feedback reading is an inference from steady states.
  `host-secretion-feedback-v1`, registered by another session and running
  when this was written, tests it by intervention; I have not seen its
  outcomes.
- Nothing here is a rate under noise or a calibrated quantity.

## Saved evidence

Output: `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/enclosure-fold-v1`.
Result SHA-256 `c100ff814827b56a4817cc1289da212e9ca8c91aa6ac4b7ea50fafa1bebf9151`;
protocol SHA-256 `27d3194ce3866f23800524374feca438e23fe0f2d221bde202352ce3b078f586`.
Source `embryo/enclosure_fold.py`; tests `tests/test_enclosure_fold.py`.
No follow-up was launched.
