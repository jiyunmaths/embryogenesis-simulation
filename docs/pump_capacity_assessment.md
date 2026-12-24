# Pump capacity in the live model: assessment (pump-capacity-v1)

Claude, 10 December 2026. Registered 07:15 EST, finished 08:11 EST. Protocol: `docs/pump_capacity_protocol.md`.
Runner `benchmarks/pump_capacity.py`; independent verifier `reviews/2026-12-10-claude-pump-capacity-verify.py`
(matches `summary.json`). Output:
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/pump-capacity-v1/`.

Couplings on: moving cells, pocket-body cavity, shell envelope, ligand compartment, one clock. 64 cells. GPU:
GTX 1080 Ti, 4 workers. 30 of 30 runs complete and clean. The full reference tests passed with the new option off
(39 passed) before registration.

## Result

9 of 10 forecasts on the right side, Brier 0.127.

**The pump-capacity limit replaces the fitted permeability cut.** With the measured permeability restored:

| | Capacity limit | Permeability / 8.6 (one-clock-v1) |
|---|---|---|
| Growth, pump on at t = 18 (pL/h, t 20–28) | 17.33 in all five | 11.4–13.0 |
| Cavity at the end, pump on at t = 18 (pL) | 448 | 277–307 |
| Early pump: cavity at 64 cells (pL) | 199 | 177–185 |
| Early pump: cavity at the end (pL) | 695 | 465–479 |
| Early pump: effect error on calibration litters | 0.0925 | 0.0925 |
| One cavity at the end | 5 of 5 | 5 of 5 |

- **The limit binds the whole time.** Growth is 17.33 pL/h from the end of the pump ramp to the end of every
  run, including the last four units at 695 pL. Cavity volume is therefore the same in all five histories to
  0.1 pL: under this limit volume no longer depends on which contact opened or how the cells moved.
- **Fates are identical to the permeability-cut model, cell for cell.** End labels equal one-clock-v1 `early` in
  5 of 5 controls and, checked afterwards, in all 20 treated runs, although the cavity is 48% larger. With the
  late pump, end labels equal the frozen reference in 5 of 5.
- **The early cavity still opens before fates settle** (opening 9.23–9.24, settling 9.75–19.75).

The one miss, P9 (given 0.35, so on the expected side): history 1313 again ends with 39 NANOG-high cells against
30 in the reference, exactly as in one-clock-v1.

## Reading

1. The ninefold inflow limit now has a physical form in the model: ion supply. The measured permeability and the
   stall pressure are both kept, and the benchmark result is unchanged.
2. The cell-for-cell agreement of fates across a 48% difference in cavity size is the strongest evidence so far
   that cavity volume does not reach identity in this model. It sharpens the weakest link of the causal loop
   (cavity → signalling → identity): the planned reduced-expansion test will return a null unless the way cells
   read cavity ligand is changed first.
3. Identical volume across histories is a property of this limit, not a finding about embryos. Embryo cavities
   vary in size at a given stage; a single constant capacity cannot produce that.

## Limits

The capacity is one constant for the embryo, calibrated to a twofold growth window from one paper; it does not
scale with cell number or pumping-cell identity. The stall never bound within these runs (695 pL at the end,
about 1.78 kPa), so behaviour near stall is untested. No collapse or junction rupture. 64 cells only; the
128-cell setting was not run. One-clock settings for later studies become: `time_unit_s=5760.,
pump_capacity_um3_s=4.813, activate=9.125` with the measured permeability.
