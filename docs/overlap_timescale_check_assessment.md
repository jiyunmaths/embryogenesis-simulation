# overlap-timescale-check-v1: assessment

Run 23 November 2026, 09:55–09:57 (95 s; one process, nice 19, no GPU), after the user's "Yes, run it". Pins checked
before and after (41 files, 0 changed). Protocol: `docs/overlap_timescale_check_protocol.json`. Output:
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/overlap-timescale-check-v1/`; log and scores in
`overlap-timescale-check-v1-logs/`. Scored with the pinned scorer. One run. Not blind.

## Verdict: qualified (8 of 8 checks)

| Item | Result | Holds | Forecast |
|---|---|---|---|
| A1: M0 (coactive) attains | 15 of 625 noise pairs (s_N 0.55–0.75, s_G 0.40–0.50) | yes | 0.45 |
| A2: M1 (high-both) attains | 0 pairs | no | 0.10 |
| A3: exactly one attains | M0 only | yes | 0.45 |
| B1: 8 h at 2.3 h half-life (D ≤ 2.4 units) | fastest D is 122 units | no | 0.01 |
| B2: 24 h at 0.5 h half-life (D ≤ 33.3 units) | fastest D is 122 units | no | 0.07 |
| checks pass | 8/8 | yes | 0.90 |

Brier 0.105 over six entries. (The scorer's pre-run dry run used invented values that happened to have the same
outcomes, so its Brier was the same. These results are from the run.)

## Part A

**Registered reading (M0 only): overlap is no reason to add a high-both drive.** Under the affine map, an ordinary
coactive state with lognormal measurement noise of about 0.55–0.75 (NANOG) and 0.40–0.50 (GATA6) reproduces the two
overlap AUCs and the two within-DP SDs. As registered, this scores no circuit and adopts no noise value.

| Statistic | Data (fixed cuts) | Interval |
|---|---:|---|
| AUC(EPI > DP, NANOG) | 0.65 | 0.53–0.77 |
| AUC(PRE > DP, GATA6) | 0.71 | 0.61–0.81 |
| SD log NANOG within DP | 0.73 | 0.58–0.77 |
| SD log GATA6 within DP | 0.41 | 0.38–0.47 |

**Why M1 fails.** Its GATA6 is close to the PrE level, so matching the GATA6 AUC needs s_G of 0.05–0.25. The within-DP
GATA6 SD is then at most 0.26, below the data's 0.38. The all-cells variant also fails.

**Limits, including post hoc checks** (`archive/study-launches/2026-11-23-overlap-timescale-check/design/posthoc_overlap.py`):
- **Map dependence.** With the log-linear anchor map, M0 does not attain either (0 of 76 matching pairs meet the GATA6
  SD), nor does M1. The M0-only result rests on the affine map.
- **The intervals are wide.** They rest on four litters and nine embryos, and 210 noise pairs match both M0 AUCs.
- **M1 is ruled out only as one tight state with one noise level per marker.** A mixture of coactive and high-both cells,
  or extra cell-to-cell variation, was not tested. The median data DP cell (5.38, 5.12) lies between M0 (5.32, 4.96) and
  M1 (5.53, 5.22) in both markers.
- **Unscored readouts do not match.** At the four attaining M0 pairs checked (all s_G = 0.40), class fractions (EPI, PRE,
  DP) are about 0.17, 0.23, 0.61, against 0.25, 0.21, 0.52 in the data. The synthetic mixture used author-label counts,
  while the fixed cuts relabel many author-DP cells as EPI (48 EPI cells against 25). PrE GATA6 SD is 0.40 against 0.26,
  and PrE NANOG SD 0.58–0.72 against 1.34. One noise level per marker is therefore inadequate away from DP cells.
- **Omitted readouts.** The draft listed class fractions, other within-class SDs and per-embryo rho. The registered JSON
  reduced this list without saying so. The post hoc script covers the first two; rho was computed pooled, not per embryo
  (data −0.49, model −0.41 to −0.44).

## Part B

**Registered reading:** at Omega 100 and these release schedules, the published kinetics commit too slowly if kd is a
protein loss rate. This does not reject the circuit: Omega is uncalibrated and the published time unit is arbitrary.

| Arm, tau | D (units) | D at 2.3 h half-life | Longest half-life for 24 h |
|---|---:|---:|---:|
| abrupt | 122 | 405 h | 8.2 min |
| gain, 50 | 187 | 621 h | 5.3 min |
| gain, 200 | 357 | 1,185 h | 2.8 min |
| async, 50 | 348 | 1,155 h | 2.9 min |
| wide, 50 | 499 | 1,656 h | 2.0 min |
| sync, 200 | 502 | 1,666 h | 2.0 min |
| wide, 200 | 537 | 1,782 h | 1.9 min |
| async, 200 | 572 | 1,898 h | 1.7 min |
| sync, 50 | never reaches 10% (ends at 30% coexpressing) | – | – |

- D excludes waiting before commitment starts, and the abrupt arm has no drive fade, so it is the model's best case here.
  Counting Other cells as coexpressing makes every finite D longer.
- At the A = 0 coexpressing state the slowest decay rate is 0.09 per unit (about 11 units). Commitment in the abrupt and
  sync arms takes 10 to 50 times that, consistent with noise-driven escape from a stable state. That is an
  interpretation; escape times at other Omega values were not measured.
- D is a population mean over 24 histories, so differences between histories also lengthen it.

## What this changes

- **High-both work:** its main data motivation is weaker. The overlap does not require it under the affine map. The
  test is not blind and depends on the map, so it does not exclude a high-both state.
- **Kinetics:** before more timing work, the model needs either a faster route to commitment or an independent clock.
  Its current rates would need protein half-lives of a few minutes.
- **The earlier block in `docs/coexpression_observation.md` stands.** No circuit was scored.
