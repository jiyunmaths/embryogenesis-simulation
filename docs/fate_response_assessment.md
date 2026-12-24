# Fate response: assessment

Claude session, 7 December 2026. Study `fate-response-v1`, [protocol](fate_response_protocol.md). Output: `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/fate-response-v1/` (`summary.json`, `verification.txt`, `runs/`). Shape feedback was on in every arm.

## Result

**Settled fates are fully responsive at every stage tested, and the embryo regenerates two fates after they are erased. Blocking the signal turns every cell NANOG-high within two time units; when the block is lifted all cells pass through the undecided state and split again into two fates, only partly as before.**

- All 40 runs complete. 9 of 12 forecasts on the right side, Brier 0.186. The independent verifier matches.

| Arm | During treatment | At t = 42 (NANOG-high : GATA6-high : undecided, 5 histories) | Cells in their control class (of 64) |
|---|---|---|---|
| `control` | – | 32:32 ×4, 24:40 | 64 |
| `block_late` (from t = 24) | all NANOG-high by t = 26 | 64:0 ×5 | – |
| `half_late` | no change in 4; 16 convert in 1312 | 32:32 ×4, 40:24 | 64 ×4, 48 |
| `block_pulse1` (t = 24–25) | GATA6-high cells go undecided, none NANOG-high | as control ×5 | 64 ×5 |
| `block_pulse6` (t = 24–30) | all NANOG-high | 36:28, 35:24:5, 38:26, 35:27:2, 36:28 | 60, 37, 46, 40, 56 |
| `add_late` (+3 from t = 24) | NANOG-high cells convert over 4–6 units | 0:64, 11:53, 1:63, 0:64, 1:63 | – |
| `add_pulse6` (t = 24–30) | nearly all GATA6-high (1312: 45 of 64) | 30:34, 24:40, 31:32:1, 32:32, 30:34 | 38, 64, 40, 48, 40 |
| `block_early_pulse` (t = 8–16) | all NANOG-high at t = 16 | 35:29, 32:32, 34:30, 34:30, 35:29 | 35, 40, 52, 50, 55 |

## Forecasts

| | Statement | p | Outcome |
|---|---|---|---|
| R1 | All 40 runs complete | 0.80 | true |
| R2 | `block_late`: ≥ 60 NANOG-high in all 5 | 0.85 | true (64 in all) |
| R3 | `add_late`: ≥ 60 GATA6-high in all 5 | 0.75 | **false** (4 of 5; 1312 keeps 11 NANOG-high) |
| R4 | `half_late`: ≥ 8 cells differ in ≥ 4 of 5 | 0.50 | false (1 of 5) |
| R5 | `block_pulse1`: ≤ 2 cells differ at t = 42 | 0.25 | **true** — I expected one unit to be enough to convert |
| R6 | `block_pulse6`: ≥ 60 NANOG-high at t = 30 | 0.85 | true |
| R7 | `block_pulse6`: two fates at t = 42 in ≥ 4 of 5 | 0.60 | true (5) |
| R8 | `block_pulse6`: ≥ 48 cells in control class in ≥ 4 of 5 | 0.35 | false (2 of 5), as forecast |
| R9 | `add_pulse6`: two fates at t = 42 in ≥ 4 of 5 | 0.55 | true (5) |
| R10 | `block_early_pulse`: two fates in all 5 | 0.70 | true |
| R11 | `block_early_pulse`: ≥ 48 cells in control class in ≥ 4 of 5 | 0.40 | false (3 of 5), as forecast |
| R12 | `block_late`: pocket water within 5% | 0.80 | true (within 1.5%) |

## What the runs show

- **Block: complete and fast.** GATA6-high cells are undecided within half a time unit and NANOG-high within two. Ligand doubles (4.5 → 9.6) because every cell now secretes.
- **A one-unit block is fully reversible.** GATA6-high cells drop to undecided but have not become NANOG-high when the block ends, and all return to GATA6-high within three units. So conversion needs between one and two time units (10–20 gene time constants), longer than I assumed.
- **Excess ligand: nearly complete and slower** (4–6 units). It limits itself: converted cells stop secreting, the level falls to 0.1–0.4, and the reading settles near the added 3. In 1312, whose level started lower, 11 cells stay NANOG-high. R3 failed on that history; I had named this risk but still gave 75%.
- **Half-strength reading converts nothing in four histories.** The level rises to compensate (4.5 → 4.9). 1312 again differs: 16 GATA6-high cells convert.
- **After erasure, two fates re-form in every history.** On release all 64 cells become undecided within one unit, stay so for four to six units, and then split, ending near 35:29 after a block and near 31:33 after excess ligand. A few cells are still undecided at t = 42 in two histories.
- **Proportions regulate.** 1312 is 24:40 in the control and 32:32 or 35:24 after erasure.
- **Identity is partly remembered.** Chance agreement with the control would be about 32 of 64. After the late block it is 37–60, after excess ligand 38–48 (64 in 1312, which was never fully converted), and after the early block 35–55. Something that persists through erasure, presumably position and size, biases which cells take which fate, but does not determine it.
- **No loss of responsiveness with stage.** The block acts the same at t = 8–16 and at t = 24; nothing in the model commits a cell.
- **Shape does not respond.** Pocket water stays within 1.5% of the control even when every cell changes fate.

## Against embryos (from memory, unverified)

- Agrees in direction: pathway inhibition gives all NANOG-positive inner cells, and excess ligand gives all GATA6-positive.
- Agrees qualitatively: recovery of both fates after an inhibitor is washed out early.
- Disagrees: embryos are reported to lose this responsiveness at the late blastocyst stage; the model never does. There is no commitment step.
- Not comparable yet: durations. Model time for the gene network is uncalibrated.

## Limits

- Treatments act on every cell instantly and equally.
- Five histories, one step (0.125); offsets and gains are illustrative.
- Recovery was followed for twelve time units; a few cells were still undecided.
- Agreement with the control is counted by class at t = 42, so it cannot tell a remembered fate from a position-determined one.
