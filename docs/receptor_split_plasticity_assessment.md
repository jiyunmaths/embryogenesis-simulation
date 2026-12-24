# receptor-split-plasticity-v1: assessment

Claude session, 21 November 2026. Protocol: `docs/receptor_split_plasticity_protocol.json`.
Output: `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/receptor-split-plasticity-v1`
(`registration.json`, `part_a.json`; no Part B cases).

> **Correction, 21 November, added after the corrected run.** The provisional Part A reading below is wrong for two
> variants. A post hoc fine scan shows that fgfr1_constant has a window (0.0053853–0.0054058) that v1's offset grid
> missed by 3e-7, and constant has one at 0.0054055–0.0054247. Every receptor law has a narrow window just below its
> fold, so the provisional Brier scores for "has a window" (0.0625 and 0.7225) should be read as 0.5625 and 0.7225,
> and both items measured grid placement. See `docs/receptor_split_plasticity_corrected_assessment.md`. This note was
> added after the corrected run's post-completion pin check.

## Status: not qualified. The runner crashed after Part A; Part B never ran.

- Launched once, as registered (2 workers, nice 19, single-threaded BLAS, `timeout 3600`). Pins were checked before
  launch and after the crash: 30 files, 0 changed.
- Part A completed and was written. The runner then raised
  `TypeError: unsupported operand type(s) for +: 'float' and 'NoneType'` at the dynamic-confirmation setup
  (`u = .5*(w['lower']+w['upper'])`), so no dynamic-confirmation path and none of the 320 Part B paths ran.
- Per the protocol's stop rule, nothing is re-run or fixed under this registration.

## Runner defects found

1. **Unresolved window edge crashes the runner.** `refine_boundary` returns `None` when Newton fails during edge
   bisection; the launch code does not handle it. This happened for the `constant` variant's upper edge.
2. **Natural continuation jumps over folds without recording them.** The protocol says to record a fold or branch
   end and stop that direction, and to follow only the branch through the reference. In every variant the upward scan
   reached a fold of the uniform branch, Newton at the next grid point converged to a different branch, and the scan
   continued there. The downward scans have no jumps. Post hoc scan of adjacent-point state changes (median step
   about 2.6e-3):

   | Variant | Jump between sources | Max state change |
   |---|---|---:|
   | published | 0.005210 → 0.005235 | 1.24 |
   | fgfr2_constant | 0.005210 → 0.005235 | 1.16 |
   | fgfr1_constant | 0.005410 → 0.005435 | 0.34 |
   | constant | 0.005410 → 0.005435 | 0.38 |

   For `constant`, stepping from 0.00541 in 2.5e-6 increments converges to 0.0054275 (N 0.597), fails at 0.00543 and
   0.0054325, then converges at 0.005435 with N 0.257. That is the jump.
3. Minor: the grid is offset from the reference, so the scan covers 1e-5 to 0.011985 rather than 0 to 0.012.

## Part A as recorded (post hoc reading restricted to the registered branch)

All continuation residuals are at most 1e-13 (gate 1e-10). No folds were recorded, because of defect 2. Restricting
the reading to points below each upward jump, which is the registered branch:

| Variant | Window on the reference branch | Approximate fold (post hoc, crude) |
|---|---|---|
| published | 0.0051236–0.0052028 (3 grid points, max differing rate 0.049) | about 0.00521 |
| fgfr2_constant | 0.0051608–0.0052194 (2 grid points, rate 0.057) | about 0.00523 |
| fgfr1_constant | none | about 0.00541 |
| constant | 0.0054055 to unresolved (1 grid point, rate 0.013) | about 0.00543 |

- **Every window found sits just below the upward fold of the uniform branch**, within about 0.2–0.5% of source. The
  symmetry-breaking window is fold-adjacent in every variant that has one. This is the same pattern as the earlier
  fold-proximity findings for this circuit.
- **Upper edges are not trustworthy.** They lie within one or two grid steps of a fold, and the edge bisection starts
  Newton from a neighbouring state, so it can land on the middle branch. The crude fold locator itself ended on the
  unstable middle branch (uniform eigenvalue positive), so the fold sources above are approximate. In particular,
  whether the published upper edge 0.0052028 (disclosed from the smoke run) is a separate stability change or the fold
  itself is unresolved.
- `fgfr1_constant` has no window anywhere on the reference branch, from 1e-5 up to its fold. This is the
  literature-motivated variant, and it agrees with the draft-stage eigenvalue −0.208 at 0.00516.

## Forecast (provisional; the run did not qualify)

| Item | p | Outcome | Brier |
|---|---:|---|---:|
| fgfr1_constant has a window | 0.25 | No (reference branch, below its fold) | 0.0625 |
| constant has a window | 0.15 | Yes, provisionally (one grid point just below its fold, edge unresolved) | 0.7225 |
| all numerical gates pass | 0.85 | No (success gate failed) | 0.7225 |
| six Part B items | — | not scorable | — |

The two Part A items are scored only by applying the protocol's own fold-stop rule after the fact; treat them as
provisional until a corrected run reproduces them.

## Correction

Registered later on 21 November as `receptor-split-plasticity-v1-corrected`
(`docs/receptor_split_plasticity_corrected_protocol.json`, wrapper
`benchmarks/stage_response/receptor_split_plasticity_corrected.py`). The v1 runner file is unchanged. Not yet run.
The original list of what a correction needed follows.

### What a correction would need

- Continuation that detects folds: reject a step whose state change exceeds a fixed multiple of the local step, or
  that changes the sign of the uniform Jacobian determinant; record the fold, then stop that direction as registered.
  Pseudo-arclength continuation would be the stronger choice.
- On a failed edge bisection, report the last in-window bisection point as the edge, with a flag, and take the
  dynamic-confirmation midpoint from it.
- Grid anchored at 0 and 0.012, or the scanned range stated as it is.
- Part B unchanged. No Part B outcome has been produced or seen, so its forecasts can stand. The Part A forecast items
  must be removed from scoring, since their outcomes are now known.
