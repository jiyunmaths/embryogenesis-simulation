# Pump capacity in the live model: protocol (pump-capacity-v1)

Claude, 10 December 2026. Requested by the user ("Pump limit in model"), following inflow-limit-v1.

## Question

Does a limit on ion supply, with the measured membrane permeability restored, give the live model the same
embryo-like cavity growth and the same fates as the fitted permeability cut of one-clock-v1?

## Model change

New option `pump_capacity_um3_s` (off by default; the full reference tests were rerun with it off). When on, the
pump level is lowered at every contact by a common factor, just enough that the opened pockets together gain no
more water than the capacity. The stall pressure (1,990 Pa) and measured permeability (0.9e-12 m/s/Pa) are kept.
The limit is one number for the whole embryo and does not change with cell number. Its value, 4.813 µm³/s
(17.3 pL/h), is the calibrated result of inflow-limit-v1 and is not adjusted here.

This differs from the reduced preparation in one way: there the capacity arm had no stall; here the old law still
caps the level, so growth can fall below the limit near the stall pressure.

## Arms (30 runs, 64 cells, histories 1311–1315, step 0.125)

- **supply:** one clock (5,760 s per unit), measured permeability, capacity limit, pump on at t = 18. Control only.
- **early:** the same with the pump on at t = 9.125 (32 cells). Control and the four calibration litters (block
  from each litter's stage).

Couplings on: moving cells, pocket-body cavity, shell envelope, ligand compartment. GPU: GTX 1080 Ti, 4 workers.
Comparison arms are the finished `limited` and `early` runs of one-clock-v1 and the frozen reference; none is rerun.

## Forecasts

| | Forecast | p |
|---|---|---|
| P1 | All 30 runs complete and clean | 0.70 |
| P2 | supply: mean growth between t = 20 and 28 is 15–18 pL/h | 0.75 |
| P3 | supply: end labels equal the reference in at least 4 of 5 histories | 0.70 |
| P4 | early: water at 64 cells is 185–205 pL in all five | 0.65 |
| P5 | early: water at the end is 640–700 pL in all five | 0.60 |
| P6 | early: one cavity (share ≥ 0.95) at the end in at least 4 | 0.75 |
| P7 | early: effect error on the four calibration litters at most 0.11 | 0.60 |
| P8 | early: cavity opens before fates settle in all five | 0.80 |
| P9 | early: NANOG-high count at the end within 2 of the reference in all five | 0.35 |
| P10 | early: end labels equal those of one-clock-v1 `early` in at least 3 of 5 | 0.40 |

No outcome pilot. The coarse build check (history 1316, step 0.5) printed no outcome. P2, P4 and P5 follow
arithmetic from the capacity if it binds throughout, so they test that it binds and that nothing else leaks water;
P5 is the least certain because the old law starts to bind near 1.8 kPa.

Scoring: Brier over the ten. Independent verifier `reviews/2026-12-10-claude-pump-capacity-verify.py`.

## Limits known in advance

The capacity is calibrated to a growth target read from one paper (twofold window). It is constant, with no
dependence on cell number, pumping-cell identity or energy supply. With a larger cavity than one-clock-v1 at the
end (about 690 against 470 pL), fates may differ for reasons of geometry and ligand dilution, which this study
cannot separate from the change of law. No collapse or junction rupture exists in the model.
