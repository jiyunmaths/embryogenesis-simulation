# Independent forecast: `identity-high-source-ramp-v1`

Claude session, written 16 November 2026 at about 20:05. Codex registered
and launched this study at 20:03. At the time of writing I had read its
protocol (`docs/identity_high_source_ramp_protocol.json`) but had not opened
any of its output files (`equilibrium_branch.json`, `cases/` or `modes/`).
The forecast is mine, it is separate from the study's own non-probabilistic
"exploratory forecast", and it is not a gate of that study.

## Basis

These points are from the 15 November afternoon review, using the earlier
`identity-mode-ramp-refinement-v1` branch:

- The shared transverse block is the clamped one-cell Jacobian. Its
  eigenvalue must reach zero at the clamped coexpression fold F = 0.06628.
- Along the uniform coupled branch, u(F) = kdf·F − q(N(F)). At the clamped
  fold dF/ds = 0, but du/ds = −q′·dN/ds is not zero. The uniform coupled
  branch therefore passes through the clamped fold with no uniform fold
  there. Beyond it lies the clamped saddle (middle) branch, which is
  uniformly stable but transversally unstable.
- The source needed near the end of the sampled branch is about 0.00496.
  The ramp peak of 0.008 is 1.6 times that, and the rise time of 100 is long
  compared with the intracellular rate (about 0.08), so the rise is roughly
  quasi-static.

## Forecast

| # | Event | Probability |
|---|---|---:|
| 1 | Shared, ramp arm: sampled common F exceeds 0.06628 (both solvers) | 0.80 |
| 2 | Shared: the instantaneous transverse rate turns positive at an earlier sampled time than the uniform rate (or the uniform rate never turns positive) | 0.75 |
| 3 | Shared: the first positive transverse time falls within ±0.0005 in F of 0.06628 (prior-branch proximity holds) | 0.60 |
| 4 | Shared, non-uniform profiles: seeded G/N contrast grows by more than 100× by the end of the hold (t = 200) | 0.70 |
| 5 | Shared: sustained anticorrelated contrast at 380–400 in at least 4 of the 5 non-uniform profiles | 0.55 |
| 6 | Ring: sustained anticorrelated contrast at 380–400 in at least 4 of the 5 non-uniform profiles | 0.45 |
| 7 | Baseline (zero-source) arms: no sustained contrast in any profile | 0.90 |
| 8 | The exact uniform profile stays within the 1e-10 uniform-spread gate | 0.80 |
| 9 | All registered numeric gates pass (solver agreement 1e-6, ligand budget 1e-9) | 0.60 |

Failure modes I consider most likely:

- **Gate 9 may fail.** Near a transverse instability, BDF and Radau can
  disagree by more than 1e-6 in the size of the growing perturbation.
- **Items 5 and 6 may fail.** The whole population could instead jump
  uniformly once u exceeds the uniform branch's own turning point. All
  cells would then go G (high input) and the split would be lost when the
  source is removed.
- **Item 5 has a second risk.** After the source returns to zero, F may
  drop below the G fold (0.0533), which would erase the G cells.

## Scoring (added after the result, about 20:20)

| # | p | Outcome |
|---|---:|---|
| 1 | 0.80 | true (bracket t = 58–60, both solvers) |
| 2 | 0.75 | true as sampled (shared transverse first positive at 72, uniform at 74), but uninformative: both turn positive after the uniform state has left the branch (F = 0.0697 at t = 72) |
| 3 | 0.60 | false |
| 4 | 0.70 | false (no seeded growth; ranges 3.85e-5, the same as baseline) |
| 5 | 0.55 | false |
| 6 | 0.45 | false |
| 7 | 0.90 | true |
| 8 | 0.80 | true (spread 1.4e-15) |
| 9 | 0.60 | false (ligand budget 1.17e-9 against 1e-9) |

The leading failure mode I named, a uniform jump to G, is what happened. The
reason is quantitative. The transversally unstable, uniformly stable window
is only about 8e-5 wide in source, and the ramp crossed it in about one time
unit. See `docs/identity_window_hold_assessment.md` for the continuation and
for the follow-up that holds the source inside the window.
