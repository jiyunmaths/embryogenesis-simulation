# One clock (`one-clock-v1`): assessment

Registered 9 Dec 2026 09:19 EST, finished about 10:47 EST. All 45 runs finished with clean solver status and no
body on the surface. Independent verifier matches `summary.json`. Forecasts: 10 of 11 on the right side, Brier
0.136 (informed by a declared pilot, not blind).
Protocol `docs/one_clock_protocol.md`; runner `benchmarks/one_clock.py`; verifier
`reviews/2026-12-09-claude-one-clock-verify.py`. Reference: `docs/reference_model.md`.

## Result

The model can run on one clock, but only with water inflow about nine times below what the measured
permeability and pump pressure give. With that limit and the pump starting at the 32-cell stage, the cavity
opens before the fates resolve and reaches the embryo's size at 64 cells, and the fates and the stage response
are almost unchanged. Putting the cavity first does not couple it to the fates.

| | Reference (two clocks) | clock | limited | early |
|---|---|---|---|---|
| Seconds per unit in the water model | 400 | 5,760 | 5,760 | 5,760 |
| Water permeability | measured | measured | measured / 8.6 | measured / 8.6 |
| Pump on at | 18 | 18 | 18 | 9.125 (32 cells) |
| First pocket opens | 19.8 | 18.1 | 18.1 | 9.23–9.24 |
| Fates settled at (by history) | 9.9–16.4 | same | same | 9.75–11.5; 19.75 in history 1313 |
| Cavity at 64 cells (pL) | 0 | 0 | 0 | 177–185 |
| Cavity at t = 20 / 28 / 34.5 (pL) | ~1 / ~90 / ~155 | 251–275 / 716–769 / 779–828 | 44–51 / 191–218 / 277–307 | 246–262 / 381–398 / 465–479 |
| Growth, t = 20 to 28 (pL/h) | ~7 | ~38 (and ~80 in the first two units) | 12.4 | ~10.5 |
| NANOG-high of 64 at end | 32, 32, 30, 32, 32 | same cells | same cells | 32, 32, **39**, 32, 32 |

## What the numbers show

1. **Measured permeability on the developmental clock is far too fast.** 250–275 pL two units (3.2 h) after the
   pump starts, about 800 pL at the end, three times the embryo's dry volume. Embryos grow the cavity at about
   10 pL/h. Something other than membrane permeability times pump pressure limits inflow in embryos, and the
   model has no such process. The factor 8.6 is a stand-in for it.
2. **With the limit, growth is 12.4 pL/h** (10.5 with the early start), and end labels equal the reference cell
   by cell in all five histories. A late cavity on either clock does not touch the fates.
3. **An early cavity fits the embryo's order of events.** It opens at t = 9.2 (36 cells) in every history, before
   the last undecided cell resolves, holds 177–185 pL at 64 cells (embryos: at least about 130 pL), stays one
   cavity through eight division rounds, and ends at 465–479 pL.
4. **Fates are unchanged in four of five histories; in one they change.** History 1313 ends with 39 NANOG-high
   cells against 30 and settles at t = 19.75 against 16.4. This is the history whose founders were already not
   pure in the reference. One of five, so it shows the cavity can matter near a tie, not a systematic effect.
5. **The stage response survives.** Effect error 9.25 points against 7.22 for the reference; with a noise floor
   of about 7 this is a tie. The undecided fraction at the 37.5-cell start is 0.583 against 0.578.

| Litter | Observed control / treated / effect | early | Reference |
|---|---|---|---|
| 041114_R5 | 0.286 / 0.974 / 0.688 | 0.522 / 0.981 / 0.459 | 0.494 / 0.981 / 0.487 |
| 072814_R3P | 0.419 / 0.815 / 0.396 | 0.522 / 0.872 / 0.350 | 0.494 / 0.866 / 0.372 |
| 032514_R4 | 0.400 / 0.561 / 0.161 | 0.522 / 0.669 / 0.147 | 0.494 / 0.653 / 0.159 |
| 051514_R3 | 0.509 / 0.740 / 0.231 | 0.522 / 0.672 / 0.150 | 0.494 / 0.662 / 0.169 |

The higher control (0.522) is history 1313 alone.

## Forecasts

| | Statement | Probability | Outcome |
|---|---|---|---|
| K1 | All 45 runs finish | 0.75 | true |
| K2 | clock: at least 200 pL at t = 20 in four histories | 0.80 | true (251–275) |
| K3 | limited: growth 6–16 pL/h | 0.70 | true (12.4) |
| K4 | early: at least 130 pL at 64 cells in four histories | 0.70 | true (177–185) |
| K5 | early: opens before fates settle, all five | 0.85 | true |
| K6 | early: one cavity holds at least 95% at the end in four | 0.70 | true (1.0 in all) |
| K7 | early: NANOG-high within 2 cells of reference in every history | 0.70 | false (1313: 39 against 30) |
| K8 | limited: labels equal the reference in four histories | 0.60 | true (five) |
| K9 | early: effect error below 13.78 | 0.70 | true (9.25) |
| K10 | early: effect error at most 10.22 | 0.55 | true |
| K11 | early: undecided at the 37.5-cell start within 0.15 of reference | 0.60 | true (0.583 against 0.578) |

## Frozen predictions, not scored

early, late R4 window: effect 0.125; late R6 window: 0.097. Late litters stay closed.

## Conclusions

- A one-clock model exists: time unit 5,760 s, inflow limited 8.6-fold, pump on at 32 cells. It has the embryo's
  order of events and cavity size at 64 cells, and keeps the reference's stage response within noise.
- The inflow limit is the open physical question. It is one fitted number, not a mechanism.
- The cavity is still not an input to the fates, even when it comes first. The ligand compartment without decay
  is fate-neutral here as in the earlier studies; what embryos do with the cavity (Ryan 2019: less expansion,
  less primitive endoderm) is not reproduced.

## Limits

One limiter value; one onset time; five histories; division stops at 64 cells; the pump ramp (3,600 s) is now
0.6 units where the reference had 9; the cavity at the end (about 470 pL) has not been checked against late
blastocyst volumes; runs with an early cavity cost about four times more computing.
