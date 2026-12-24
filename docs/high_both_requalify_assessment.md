# high-both-requalify-v1: assessment

Run 23 November 2026, 00:10–01:22 (wall 72 min; 4 workers, nice 19, no GPU), after the user's "Yes, run it". Pins
checked before launch (37 files, 0 changed). Protocol: `docs/high_both_requalify_protocol.json`. Output:
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/high-both-requalify-v1/` (`result.json`,
`score.txt`; log in `high-both-requalify-v1-logs/`). Scored with the pinned scorer
`archive/study-launches/2026-11-22-high-both-requalify/design/score_high_both_requalify.py`. One run.

## Verdict: qualified (14 of 14 gates)

- **Reference solver (BDF vs Radau, rtol 1e-12):** max 6.3e-9, in gain τ 50; the other four were 3.6–6.8e-11. Limit
  1e-6. v1 was 1.38e-6 at rtol 1e-9.
- **Reference endpoint (Euler vs BDF):** max 2.85e-4 (v1: 2.86e-4), limit 2e-3. This gap is Euler error, so tighter
  references leave it unchanged.
- **Replication:** all 504 rows and all 21 case files bitwise equal to v1's, apart from wall time and the file hash.
  v1's 24 outputs matched their registered SHA-256 values before and after the run.
- **Other gates:** identical values to v1, as replication implies.

## Requalification items

| Item | Result | Holds | Forecast |
|---|---|---|---|
| gates pass | 14/14 | yes | 0.90 |
| replication | 504 rows, 21 files equal | yes | 0.93 |
| R1: v1 reproduced | items (both levels) and Part S identical to v1 | yes | 0.93 |
| R2: v1 failure was BDF tolerance error | 6.3e-9 ≤ 1e-6 and ≤ 0.1 × 1.38e-6 | yes | 0.85 |

The item outcomes repeat v1's exactly: S1, H4 and H5 hold; H1, H2, H3, H3b and H6 fail; the coarse timestep agrees
on every item. Brier over the twelve registered entries is 0.004. Most of these forecasts followed directly from v1,
so the score says little.

## What this means

- **v1's outcomes now count as qualified,** labelled "qualified by requalification; not blind". The scientific
  reading in `docs/high_both_progenitor_assessment.md` no longer carries the caveat about the failed solver gate, but
  see the 23 November correction there: the overlap-noise statement was wrong and H6 missed by one observation.
- **The v1 failure was a BDF tolerance error.** The gain τ 50 reference is still the hardest case: its gap shrank
  about 220-fold for a 1000-fold tighter rtol, consistent with the fast commitment transition seen in the post hoc
  diagnostic.
- **Not shown:** nothing here is an independent test. The noisy results are the same computation as v1's.
