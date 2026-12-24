# Commitment memory in the coupled model, version 2: protocol

Study `commitment-memory-v2`. Written 8 December 2026 after version 1 was run and assessed
([commitment_memory_assessment.md](commitment_memory_assessment.md)), before any version-2 run.
Runner: [commitment_memory_v2.py](../benchmarks/commitment_memory_v2.py).

## Why a second version

Version 1 finished 95 of 105 runs. Ten runs of history 1312 (time constants 4 and 8) stopped at t = 19.875: the
cavity body closed in the step of its promotion, and the movement step followed a contact row still naming it.
Only time constant 16 could be scored. This version reruns the same registered design with that one fault fixed,
so that all three variants and the cross-variant statements can be scored.

## What changed

- **Model:** when no body is left, `BodyCavity.move` drops contact rows that name a closed body before the
  movement step (`embryo/pocket_body.py`). Those rows hold no water, so nothing else changes. Unit test:
  `tests/test_body_closing.py`. Before registration the failed version-1 run (time constant 4, control, history
  1312) was rerun to t = 20.5 only to confirm it passes the fault; nothing but completion was read.
- **Nothing else:** mechanism, constants, histories, step, windows, stage and time maps, reading rule, baselines,
  scoring of C1–C12 and the frozen, unscored later stages are imported from the pinned version-1 runner.
  The later Saiz litters stay unopened.

## Forecasts are not blind

I have seen 95 of these 105 runs. The statements are those of version 1; the probabilities are re-made with that
knowledge and say so. One statement is new.

| | Statement | Version 1 | Now |
|---|---|---|---|
| C1 | All 105 runs complete | 0.85 | 0.85 |
| C2 | Control fraction at the last time within 0.05 of 0.475 in every variant | 0.80 | 0.92 |
| C3 | Time 4: effect within ±0.05 of zero in both 64–90-cell litters | 0.85 | 0.93 |
| C4 | Time 4: effect error below the mean-of-others baseline (23.09) | 0.75 | 0.95 |
| C5 | Time 4: effect error below the exposure-hours baseline (13.78) | 0.20 | 0.03 |
| C6 | Time 16: treated ≥ 0.95 in both 64–90-cell litters | 0.50 | 0.97 |
| C7 | Some variant meets the benchmark limit on every error | 0.04 | 0.01 |
| C8 | Chosen-without-litter error below the mean-of-others baseline | 0.60 | 0.93 |
| C9 | Chosen-without-litter error below the exposure-hours baseline | 0.15 | 0.03 |
| C10 | Some variant gives a partial response in a 64–90-cell litter | 0.35 | 0.60 |
| C11 | Time 4: effect within ±0.05 of zero at both later stages | 0.90 | 0.95 |
| C12 | Time 4: treated ≥ 0.95 in the litter treated from 46 cells | 0.50 | 0.97 |
| R1 | Every run version 1 completed is reproduced exactly (fate labels at every snapshot, cells at every mark) | – | 0.90 |

The uncertain ones are C1 (another latent fault later in history 1312), C10 (on four histories time 8 clears the
partial-response margin by under 0.02, and the fifth history can move it either way) and R1 (the fix should be
inert wherever the fault did not occur; the risk is a run that passed the same state with no water in any contact).

## Qualification and limits

C1 is the gate; statements needing an incomplete variant stay unscored; one run; failures kept. The verifier
`reviews/2026-12-08-claude-commitment-memory-v2-verify.py` was written before version-2 outcomes and agrees with
the scorer on three made-up table pairs.

Limits: as version 1 (four litters, stage confounded with exposure, no trophectoderm, no measurement model,
unverified time map, mechanism constants my choice). In addition the forecasts are informed by version 1, so the
Brier score of this version measures little; the value of the run is the complete table and the replication check.
