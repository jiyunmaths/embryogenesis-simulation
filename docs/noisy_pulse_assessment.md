# noisy-pulse-v1: assessment

Run 25 November 2026, 15:31–15:40 (518 s; 4 workers, nice 19, no GPU), after the user's "Yes, run it". Protocol: `docs/noisy_pulse_protocol.json`. Output:
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/noisy-pulse-v1/`; score and post hoc logs in `noisy-pulse-v1-logs/`. Scored with the pinned scorer. One run. All 103 pins matched before
and after, the result carries the registered protocol hash (`3521677d…`), and no job failed.

## Verdict: qualified (all checks). Six of nine items hold; one registered reading is contradicted by the reported data

| Item | Result | Line | Holds | Forecast |
|---|---|---|---|---:|
| K1 high48 R | 1.00 (Codex, noise off: 0) | ≥ 0.50 | yes | 0.75 |
| K2 high48 against fresh R | 1.00 against 0.985 | ≤ 0.15 | yes | 0.65 |
| K3 high48 memory M | 0.013 | ≤ 0.10 | yes | 0.93 |
| K4 low24 M | 0.147 [0.10, 0.19] | ≥ 0.50 | no | 0.35 |
| K5 low24 M, Omega 400 | 0.208 [0.17, 0.25] | ≥ 0.50 | no | 0.60 |
| K6 sham K | 1.00 NANOG, 0.996 GATA6 | ≥ 0.80 both | yes | 0.35 |
| K7 one-cell targets | 0.995 and 1.00 | sham K − 0.10 | yes | 0.60 |
| K8 one cell minus whole tissue | +0.58 and +0.61 | ≥ 0.30 | yes | 0.45 |
| K9 high48 R, Omega 400 | 1.00 | ≤ 0.25 | no | 0.60 |
| checks | all pass | – | yes | 0.85 |

Brier 0.194 over ten entries; over the eight that were not nearly predetermined or a check, 0.239, so about chance (0.25). The coarse timestep gives every verdict unchanged. Brackets are 90% bootstrap intervals over preparations.

## The registered K1+K2 reading is not supported

It says the tissue "returns to the start and formation repeats". **K2 could not test that at the end of the run**, because both tissues are near 100%. The reported data say otherwise:

| | 48 h high pulse | fresh |
|---|---|---|
| Both groups at 60 units, Omega 100 | 1.00 | 0.395 |
| Both groups at the end, Omega 400 | 1.00 | 0.00 |
| Median time to two groups, Omega 100 | 40 units | 66.5 units |

The correct statement is narrower: the pulsed tissue re-forms both groups **faster, and at weak noise where an unpulsed homogeneous tissue does not form any**. The pulse does not put the tissue back at its start. K1 (both groups re-form; the noise-free all-double-positive ending does not survive noise) stands.

## Why (post hoc, `archive/study-launches/2026-11-25-noisy-pulse/posthoc_checks.py` and `posthoc_checks2.py`)

Along the noise-free path back, cell-to-cell differences are unstable for about 28 units (high) and 26 units (low), with integrated growth 5.6 and 5.1 (about 270-fold and 160-fold). Linear noise then predicts a per-cell SD far above the marker bound (which only says that the linear
description breaks down) and the groups separate on the way. A homogeneous tissue that stays at the double-positive start has no growing direction (SD 0.12 at Omega 100, 0.06 at 400). Codex's all-double-positive ending followed the same unstable path, and survived it only because the cells were equal to 1e-3 and there was no noise.

## Reading the rest

1. **High pulse: no origin memory** (M 0.013, interval −0.03 to 0.06, both Omega). Groups re-form at 53% NANOG and 46% GATA6 of cells, unrelated to origin.
2. **Low pulse: weak but real origin memory, far below the line.** A GATA6-origin cell ends GATA6 in 53% against 39% of NANOG-origin cells (57% against 38% at Omega 400). The registered reading, "not evidence of memory", is too strong against the interval: memory is small, not shown to be zero. The noise-free 142 of 142 does not survive noise.
3. **K6: unpulsed groups last**, but the endpoint flatters them: GATA6 retention at the end of the noise is 0.85 (0.98 at Omega 400), back to 0.996 once noise stops, so cells leave their band transiently. Codex's double-positive cells are not static: 41% of cells at the checkpoint, 10% at the end at Omega 100.
4. **K7 and K8: one flipped cell keeps its state with noise on** (199 of 200 and 200 of 200; the same 40 targets in 5 replicates), while the same cell after a whole-tissue pulse ends in the pulsed class in 41% (GATA6) and 39% (NANOG), close to the share of that class in the re-formed tissue.

## What I got wrong

- **K2 and K9.** I expected noise to have nothing to work on near the start and so weak noise to fail. I never looked at the stability of the path back. That is a 1-second calculation I could have done in the design stage, and it would have changed K9's forecast and shown that K2 could not discriminate.
- **K6 (0.35) and K8 (0.45)** were too low; **K5 (0.60)** was too high, as the residual difference at withdrawal was large but the path amplified the noise more than the difference.

## Limits

One cohort of 40 preparations (formed at Omega 100), five replicates, shared noise across arms. One circuit, 16 cells, equal gains, no division. Omega uncalibrated. "R" is at least two cells of each class: it says both groups exist, not that they last. Nothing here is about embryos or lineage commitment.
