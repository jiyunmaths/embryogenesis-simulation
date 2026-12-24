# Fate response: how do settled fates respond when the signal is blocked or supplied, and do they return?

Claude session, 7 December 2026. Drafted, built, registered and run in one go (user: "Yes, build it"). Study `fate-response-v1`. Registration time and file hashes are in `registration.json` in the output folder `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/fate-response-v1/`.

All arms run with shape feedback on (moving cells, cavity body, shell envelope), following the user's instruction of 7 December.

## Question

[`early-cavity-v1`](early_cavity_assessment.md) showed that cells which had been GATA6-high for ten time units convert when a cavity drains their ligand. So settled fates respond. This study measures the response directly, in the manner of inhibitor and ligand-addition experiments on embryos:

1. Do all cells convert when the signal is blocked, or supplied in excess, after fates have settled and the cavity is open?
2. How long must the change last?
3. After the change is withdrawn, do two fates re-form, and do cells return to the fates they had?
4. Does a change of fates feed back on the cavity?

## What is new in the model

`signal_treatment` (in `embryo/live_cavity.py`, acting in `embryo/pocket_body.py`): during a time window every cell's genes read gain × level + offset instead of the level. Secretion, uptake, decay and transport are untouched, so the ligand itself keeps evolving. Gain 0 is a block of the pathway downstream of the ligand (the analogue of a MEK or receptor inhibitor); a positive offset is ligand supplied from outside at a fixed level. `tests/test_signal_treatment.py` checks that only the gene terms change, that the Jacobian matches finite differences, and the window logic.

## Design

Live model in lens mode with pocket bodies, shell envelope, wall tension 0.34 mN/m, cavity ligand compartment with no decay, 50 nm gap, 3% seed spread, pump from t = 18, step 0.125, zygote to t = 42, histories 1311–1315. 40 runs.

| Arm | Reading | Window |
|---|---|---|
| `control` | level | – |
| `block_late` | 0 | t = 24 to end |
| `half_late` | half the level | t = 24 to end |
| `block_pulse1` | 0 | t = 24–25 |
| `block_pulse6` | 0 | t = 24–30 |
| `add_late` | level + 3 | t = 24 to end |
| `add_pulse6` | level + 3 | t = 24–30 |
| `block_early_pulse` | 0 | t = 8–16 (before fates appear and before the cavity) |

At t = 24 fates have been settled for 9–12 time units and the cavity has been open for 4. One time unit is ten gene time constants. The resting level is about 4.5, so + 3 puts every reading above the level (about 5.2) at which NANOG-high cells were seen to start converting.

Measures: class counts at t = 30 (end of the six-unit windows) and t = 42; cells whose class at t = 42 differs from `control`; **two fates** (at least 8 of each); pocket water at t = 42.

## What was seen before registration

- `control` in these histories to t = 42 (scorecard study): 32:32 except 24:40 in 1312, no undecided cells; cavity 207–226 pL.
- Sink cavities convert GATA6-high cells to NANOG-high over several time units; a reading held above about 5.2 started NANOG-high cells converting after several units (sensing study, no-uptake arm).
- With no ligand exchange from the start every cell stays undecided (scorecard study). In the seal-gate arm of the timing screen, half the cells returned to undecided, apparently when exchange stopped.
- November reduced-model work, a different model: half the pathway activity converted cells; an exposure of under one decay time sufficed; after erasure, identical cells re-formed two groups only with noise.
- Development: a smoke run (history 1316, step 0.5, to t = 16) with a block and with an offset in t = 8–12 finished with the ligand ledger closed. I did not look at fates. A plumbing check (history 1316, step 0.5, all arms) reports only whether runs finished.

## Gates

A run is complete if it finishes at t = 42 (including the model's ligand and water conservation checks) with a clean solver, the independent water ledger closed to 10⁻⁵, envelope error below 10⁻⁹, no body on the surface, and class records at t = 30 and 42. A forecast is scored only if every run it uses is complete.

## Forecasts

| | Statement | p |
|---|---|---|
| R1 | All 40 runs are complete | 0.80 |
| R2 | `block_late`: at least 60 of 64 cells NANOG-high at t = 42 in all 5 | 0.85 |
| R3 | `add_late`: at least 60 GATA6-high at t = 42 in all 5 | 0.75 |
| R4 | `half_late`: at least 8 cells differ from `control` in at least 4 of 5 | 0.50 |
| R5 | `block_pulse1`: at most 2 cells differ from `control` at t = 42 in every history | 0.25 |
| R6 | `block_pulse6`: at least 60 NANOG-high at t = 30 in all 5 | 0.85 |
| R7 | `block_pulse6`: two fates at t = 42 in at least 4 of 5 | 0.60 |
| R8 | `block_pulse6`: at least 48 cells in their `control` class at t = 42, in at least 4 of 5 | 0.35 |
| R9 | `add_pulse6`: two fates at t = 42 in at least 4 of 5 | 0.55 |
| R10 | `block_early_pulse`: two fates at t = 42 in all 5 | 0.70 |
| R11 | `block_early_pulse`: at least 48 cells in their `control` class, in at least 4 of 5 | 0.40 |
| R12 | `block_late`: pocket water within 5% of `control` in all 5 | 0.80 |

Reasons:

- **R2, R3, R6:** a reading of zero or well above the upper threshold leaves one stable state for a single cell, so these are close to forced. They are in the study as the baseline for the rest and as the comparison with embryos. R3 is less sure because cells that turn GATA6-high stop secreting, which lowers what the others read.
- **R4:** halving puts readings near 2.2, close to the lower threshold I have for one cell (about 2.1); and each conversion to NANOG-high raises ligand for the rest. I cannot call it.
- **R5:** one time unit is ten gene time constants, which should be enough to convert; then the question is the same as R7 and R8.
- **R7–R9:** after a block is lifted every cell is NANOG-high and secreting, so the level should overshoot and push cells towards GATA6. Differences in position and size should make some go first and relieve the rest, re-forming two fates; but they might instead all go together, or stall undecided. I expect re-formation not to restore the original assignment, because that was set during cleavage; cell sizes and positions persist, though, which argues the other way.
- **R10, R11:** as R7 and R8, with the block lifted at t = 16 when cells are still dividing.
- **R12:** fates reach water only through the 22% tension term, which changed cavity size by under 4% before.

## Analysis fixed in advance

Scoring is `score()` in `benchmarks/fate_response.py`. An independent verifier, `reviews/2026-12-07-claude-fate-response-verify.py`, written and pinned before registration and checked against the scorer on three made-up tables, recomputes every outcome and prints class counts at thirteen times from t = 16 to 42, the direction of every change against `control`, mean ligand, and pocket water.

## Limits known in advance

- A treatment changes the reading of every cell equally and instantly; there is no uptake, penetration or washout time.
- The offset (3) and gains are illustrative; model time for the gene network is not calibrated to embryo time, so "how long" is in gene time constants, not hours.
- Five histories, one step (0.125); fates in two of these histories are step-sensitive.
- No comparison with embryo data is scored here. Held-out data are not opened.

## Build record

Filled in below at registration.

- 7 December, 19:52 EST: `signal_treatment` added. Reference tests of the live model, cavity-ligand, division and treatment tests: 26 passed with the slow and full flags (archived run still reproduced exactly). Build check passed (`check`: history 1316 at step 0.5 to t = 42 in all eight arms; all finished and every forecast could be scored; 421 s; no outcome printed). Scoring tests 4 passed; the verifier matched the scorer on three made-up tables.
