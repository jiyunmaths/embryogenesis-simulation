# Inflow limit: assessment (inflow-limit-v1)

Claude, 9 December 2026. Registered 22:52 EST, run immediately (about one minute, CPU). Protocol:
`docs/inflow_limit_protocol.md`. Runner `benchmarks/inflow_limit.py`; verifier
`reviews/2026-12-09-claude-inflow-limit-verify.py` (outcomes and Brier match `summary.json`; volumes agree to 2e-9).
Output: `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/inflow-limit-v1/`.

This is a reduced one-cavity preparation. Moving cells, identity and shape feedback are absent by design.

## Result

7 of 8 forecasts on the right side, Brier 0.130. Three of them (W3, W4, W5) were close to derived beforehand.

**Inflow in the embryo is limited by ion supply, not by membrane permeability.** With the measured permeability:

| Arm | 12 h | 24 h | 30 h (pL) | Pressure at 30 h | Passes |
|---|---|---|---|---|---|
| Live law, measured permeability | 674 | 771 | 780 | 1.91 kPa | growth fails (target 130–270 at 12 h) |
| Live law, permeability / 8.6 (stand-in) | 145 | 284 | 342 | 1.14 kPa | growth passes; contradicts measurement |
| Pump–leak, pump 0.4e-6 osmol/m²/s | 442 | 643 | 693 | 1.78 kPa | growth fails |
| Pump–leak, pump 1.6e-6 | 604 | 746 | 767 | 1.89 kPa | growth fails |
| Pump–leak, calibrated | 200 | 369 | 434 | 1.34 kPa | needs pump 1.04e-7, four times below my range |
| Junction water leak, calibrated | 200 | 200 | 200 | 0.78 kPa | stops growing at 12 h |
| Fixed pump capacity, calibrated | 200 | 407 | 511 | 1.48 kPa | all four gates |

- **Fixed pump capacity** is the one arm that passes everything: 1.44e-15 osmol/s for the embryo, about 145,000
  sodium pumps per cell on the stated assumptions. Growth is steady at 17.3 pL/h.
- **A water leak cannot be the limit.** A leak strong enough to slow growth to the target also sets a ceiling:
  the cavity stalls at 200 pL and 0.78 kPa.
- **The pump–leak arm works only with a weaker pump** than the range I had set on 6 December. That range was
  derived by requiring the pump to hold blastocoel pressure through the old law, so it is not an independent
  measurement; the calibrated value (1.04e-7 osmol/m²/s) is the same order as the capacity arm spread over the
  cavity wall. The two passing descriptions are one physical statement: the pump is the bottleneck.
- **The 8.6 stand-in is a pump limit in disguise.** In the live law the initial inflow is permeability × stall
  pressure, which equals pump rate / bath concentration, so dividing permeability by 8.6 at fixed stall pressure
  cut the pump by 8.6 as well.
- **Osmotic excess stays under 1 mOsm** in every solute arm (0.55–0.74), and budgets close to 1e-6.

## A prediction that separates the mechanisms

Halving the pump (a partial ouabain dose) gives, at 12 h: capacity limit 101 pL (half), pump–leak 83 pL,
permeability stand-in 60 pL, water leak 67 pL. Ryan et al. report a dose-dependent ouabain effect on cavity volume
without the numbers in text; their figure 4B would test this.

## What failed

**W1, fidelity of the reduction.** The reduced preparation is within 11% of the live model at the end of all ten
unfitted runs but 7–22% low at 12 h. The fitted area law hit its lower bound (area ∝ V^0.2, i.e. nearly constant),
so the live cavity's membrane area depends on which cell faces line it, not on a sphere. The ranking of mechanisms
does not rest on this (the misses are several-fold), but the calibrated numbers carry about 20% uncertainty.

Verifier differences that change no outcome: its trapezoid water budget for the water-leak arm is 2% (a plateau
with large cancelling fluxes; the scorer's integrated ledger closes), and its monotonicity check flags the
calibrated pump–leak arm, which I have not traced.

## Limits

No stall in the capacity arm: pressure reaches 1.48 kPa at 30 h and would pass 2 kPa later, where embryos
collapse and reseal (Chan et al. 2019), which is not modelled. The growth target is a twofold window from one
paper. The pump count uses textbook numbers. One solute, one sphere.

## Next step this licenses

Add the capacity limit to the live model as an off-by-default option (pump supply fixed per pumping cell, measured
permeability restored), then repeat the one-clock control arm. That is a model change and waits until no
registered run is in progress.
