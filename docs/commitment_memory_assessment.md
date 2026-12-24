# Commitment memory in the coupled model: assessment (`commitment-memory-v1`)

Claude, 8 December 2026. Protocol: [commitment_memory_protocol.md](commitment_memory_protocol.md).
Registered 8 Dec 06:36 EST; run once; output in
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/commitment-memory-v1/`.
The independent verifier (`reviews/2026-12-08-claude-commitment-memory-verify.py`) matches `summary.json`.

## Result

**The study is incomplete: 95 of 105 runs finished, and only the slowest memory (time constant 16) can be scored.
That variant fails exactly as the model without memory did.** Ten runs of history 1312 (five each at time
constants 4 and 8) stopped at t = 19.875 on a model fault, so the registered scores for those two variants and
every cross-variant forecast are void. Two of twelve forecasts are scored (one on the right side, Brier 0.486).

The completed runs of the two faster memories do show the stage dependence the mechanism was built for, but that
reading is **post hoc and on four histories**, not a registered score.

## Registered score (time constant 16 only)

| Litter | Block window (model time) | Predicted control / treated / effect | Observed | Effect error |
|---|---|---|---|---|
| 041114_R5 | 10.0–28.125 | 0.475 / 1.000 / 0.525 | 0.286 / 0.974 / 0.688 | −0.163 |
| 072814_R3P | 12.125–27.125 | 0.475 / 1.000 / 0.525 | 0.419 / 0.815 / 0.396 | +0.129 |
| 032514_R4 | 19.375–31.875 | 0.475 / 1.000 / 0.525 | 0.400 / 0.561 / 0.161 | +0.364 |
| 051514_R3 | 18.625–33.625 | 0.475 / 1.000 / 0.525 | 0.509 / 0.740 / 0.231 | +0.294 |

Mean absolute effect error 23.75 points, identical to the memory-free model (23.75) and worse than both
baselines (others-mean 23.09, exposure-hours 13.78). The 0.10 limit is not met. The memory of GATA6-high cells
had reached only 0.4–0.46 when the later blocks began, which is too little to hold GATA6 (full memory is needed
at this strength), so every cell converted.

Frozen predictions for the later stages (unscored; the late litters remain unopened): treated 1.000 at the
104-cell stage, 0.912 at the 140-cell stage (two of five histories keep some GATA6-high cells).

## Forecasts

| | Forecast | Probability | Outcome |
|---|---|---|---|
| C1 | all 105 runs complete | 0.85 | **false** (95) |
| C6 | time 16: treated ≥ 0.95 in both later litters | 0.50 | true |
| C2–C5, C7–C12 | need time-4 or all variants complete | | not scored |

## Completed runs of the faster memories (post hoc, four histories, 1312 excluded)

| Variant | Early litters: treated | Later litters: treated (032514_R4, 051514_R3) | Effect error, four litters | Mean |
|---|---|---|---|---|
| time 4 | 1.000, 1.000 | 0.504, 0.504 (no cell converts) | −0.192, +0.100, −0.161, −0.231 | 17.1 |
| time 8 | 1.000, 1.000 | 0.516, 0.570 | −0.192, +0.100, −0.149, −0.165 | 15.1 |
| time 16 (same four) | 1.000, 1.000 | 1.000, 1.000 | −0.188, +0.104, +0.339, +0.269 | 22.5 |

Control fraction is 0.504 in the two faster variants. What this suggests, without being a score:

- The memory makes the response stage-dependent: full conversion when the block starts at 37–46 cells, almost
  none from about 77 cells. Errors of 15–17 points sit between the two baselines, as the protocol expected (17).
- The response is close to all-or-none. Only time 8 gives a partial response, in one later litter (0.594 and 0.688
  in two of four histories). The embryos show partial responses in both later litters (0.56, 0.74) and in one
  early litter (0.815); the model's early litters convert completely.
- The model then under-responds late (0 against observed 0.16–0.23), where without memory it over-responded.
- The two faster variants predict no response at either later stage (unscored, unopened).

## The fault

In history 1312 with time constants 4 and 8 the cavity body was promoted at t = 19.875 with almost no water
(0.0014 pL), closed again within the same step, and the contact list handed to the movement step still referred
to the removed body (`IndexError: index 64 … size 64` in `move_cells`). With time constant 16, and in the two
runs where the block began early, the body was promoted with more water and survived. The fault is in my
pocket-body code (a body closing in the step of its promotion), not in the memory rule; the memory only shifted
the timing. Earlier studies never hit it. It is not fixed here, because a fix needs a new study version.

## Limits

- Ten runs missing; nothing about time 4 or 8 is a registered result. The four-history table was computed after
  seeing which runs failed.
- Benchmark forecasts are retrospective (the calibration outcomes were known), and the design used a pilot.
- Memory strength 3, threshold 1 and the fourth-power drive are my choices from one-cell analysis, not measured.
- The stage map (1.6 h per model unit) is unverified and conflicts with the hydraulic time unit.
- Couplings on: moving cells, cavity as pocket body with shell envelope, ligand compartment. Control fractions
  barely change with memory, and the cavity formed in every completed run.

## Next

A second version needs the body fault fixed first. Its forecasts would no longer be blind for four of five
histories; its value would be a complete, scoreable table and a threshold or strength chosen to give graded
rather than all-or-none responses.
