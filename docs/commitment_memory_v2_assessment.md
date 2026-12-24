# Commitment memory in the coupled model, version 2: assessment (`commitment-memory-v2`)

Claude, 8 December 2026. Protocol: [commitment_memory_v2_protocol.md](commitment_memory_v2_protocol.md).
Registered 8 Dec 17:19 EST, run once, finished about 20:05; output in
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/commitment-memory-v2/`.
The independent verifier (`reviews/2026-12-08-claude-commitment-memory-v2-verify.py`) matches `summary.json`.

## Result

**All 105 runs completed. A slow GATA6-driven memory makes the response to a signalling block depend on stage,
and it lowers the effect error from 23.75 to 14.4 points at best, but it does not pass the benchmark and does not
beat the exposure-hours baseline (13.78).** The response is close to all-or-none: full conversion when the block
starts at 37–46 cells, almost none from about 77 cells.

The 95 runs that version 1 completed were reproduced exactly, so the fault fix changed nothing where the fault
did not occur.

## Scores

Mean absolute effect error over the four calibration litters, in points (baselines: exposure hours 13.78, mean of
the other litters 23.09, no effect 36.90; limit 10 on every arm and effect error).

| Memory time | Effect error | Meets the limit |
|---|---|---|
| none (previous study) | 23.75 | no |
| 4 | 17.09 | no |
| 8 | 14.43 | no |
| 16 | 23.75 | no |
| chosen without each litter (always 8) | 14.43 | – |

Predicted control / treated / effect against observed:

| Litter (start) | Observed | Time 4 | Time 8 | Time 16 |
|---|---|---|---|---|
| 041114_R5 (37.5 cells) | 0.286 / 0.974 / 0.688 | 0.478 / 1.000 / 0.522 | 0.478 / 1.000 / 0.522 | 0.475 / 1.000 / 0.525 |
| 072814_R3P (46 cells) | 0.419 / 0.815 / 0.396 | 0.478 / 1.000 / 0.522 | 0.478 / 1.000 / 0.522 | 0.475 / 1.000 / 0.525 |
| 032514_R4 (82.5 cells) | 0.400 / 0.561 / 0.161 | 0.478 / 0.478 / 0.000 | 0.478 / 0.494 / 0.016 | 0.475 / 1.000 / 0.525 |
| 051514_R3 (77.3 cells) | 0.509 / 0.740 / 0.231 | 0.478 / 0.478 / 0.000 | 0.478 / 0.569 / 0.091 | 0.475 / 1.000 / 0.525 |

What the table shows:

- **Stage dependence appears, as a switch.** The memory of GATA6-high cells is 0.05–0.5 when the early blocks
  begin and 0.6–0.9 when the later ones begin (time 4). Below roughly 0.6 every cell converts; above it none does.
- **Partial response only at time 8, and only weakly.** In 051514_R3 the treated fraction is 0.569 (four of five
  histories convert some cells; one converts 12 of 32). The embryos show 0.56 and 0.74 in the later litters and
  0.815 in one early litter, where the model converts everything.
- **Remaining error is not about the memory.** The control arm is 0.478 in every litter while embryos range
  0.29–0.51, and the earliest litter's control alone is off by 0.19.
- **Fate formation is undisturbed.** Control fraction 0.478 with memory against 0.475 without; one cavity formed
  in every run.

Frozen predictions for the later stages (unscored, late litters unopened): time 4 and 8 predict no response at
104 and 140 cells; time 16 predicts 0.525 and 0.438. The constants check on the same day found that the Saiz
paper's body text describes embryos treated from 120–150 cells as like controls, so these predictions are no
longer blind to the direction of that result.

## Forecasts

Thirteen of thirteen on the right side, Brier 0.017. **This measures almost nothing:** the probabilities were
re-made after seeing 95 of the 105 runs.

| | Statement | Probability | Outcome |
|---|---|---|---|
| C1 | all runs complete | 0.85 | true |
| C2 | control within 0.05 of 0.475, every variant | 0.92 | true |
| C3 | time 4: no effect in both later litters | 0.93 | true |
| C4 | time 4 beats mean-of-others | 0.95 | true (17.09) |
| C5 | time 4 beats exposure hours | 0.03 | false |
| C6 | time 16: treated ≥ 0.95 in both later litters | 0.97 | true |
| C7 | some variant meets the limit | 0.01 | false |
| C8 | chosen-without-litter beats mean-of-others | 0.93 | true (14.43) |
| C9 | chosen-without-litter beats exposure hours | 0.03 | false (14.43 against 13.78) |
| C10 | some partial response in a later litter | 0.60 | true (0.569 against a line of 0.528) |
| C11 | time 4: no effect at both later stages | 0.95 | true |
| C12 | time 4: treated ≥ 0.95 from 46 cells | 0.97 | true |
| R1 | version-1 runs reproduced exactly | 0.90 | true (95 of 95) |

Against the blind version-1 forecasts the same outcomes would give 11 of 12 on the right side (C10, at 0.35, on
the wrong side), Brier 0.109. That figure is the fairer one and is post hoc.

## Limits

- Four litters, with stage confounded with exposure hours. Three time constants on four litters is a calibration;
  "chosen without the litter" picked the same variant every time, so it is no stricter than the in-sample best.
- The partial response at time 8 rests on five histories and clears its line by 0.04.
- Memory strength 3, threshold 1 and the fourth-power drive are my choices. The constants check found the form
  doubtful: published statements have both lineages committing, and GATA6 self-activation is reported to run
  through ERK, which the inhibitor removes.
- The model stops dividing at 64 cells, forms fates about a stage early and nearly synchronously, and opens its
  cavity after fates settle; embryos do the reverse. The stage map (1.6 h per unit) agrees with published
  doubling times.
- Couplings on: moving cells, cavity as pocket body with shell envelope, ligand compartment.

## Reading

The memory supplies the missing ingredient (fates that stop responding) but as a step in time. Embryo cells commit
one by one over about a day, and that spread is what a partial response measures. The next test should give
cells different commitment times and a lock on both lineages, and score the same four litters.
