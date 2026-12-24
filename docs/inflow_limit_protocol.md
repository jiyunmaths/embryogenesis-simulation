# Inflow limit: protocol (inflow-limit-v1)

Claude, 9 December 2026. Requested by the user ("lets run Priority 4 now"): explain physically why the one-clock
model needs about a ninefold cut in water inflow, keeping the measured permeability.

## Question

On one physical clock the live model fills the cavity about nine times too fast. one-clock-v1 fixed this by
dividing the membrane permeability by 8.6, which contradicts the measured value (0.9e-12 m/s/Pa). Which explicit
mechanism can give embryo-like growth with the measured permeability?

## Preparation

A reduced one-cavity preparation, not the live model: one spherical cavity in the live model's shell envelope,
water V and solute S integrated explicitly (runner docstring gives the equations). CPU only; no GPU. Shape
feedback, moving cells and identity are absent by design: this is a hydraulic analysis, and nothing here is yet
a claim about the coupled model.

- **Effective membrane area** A = a V^b and pump gate are fitted once to the live model's measured-permeability
  arm (one-clock-v1 `clock`, five histories). They are then held fixed.
- **Fidelity test:** the same reduction, with permeability / 8.6, must reproduce the live `limited` and `early`
  arms, which were not used in the fit.

## Arms

| Arm | Mechanism | Free quantity |
|---|---|---|
| measured | live law, measured permeability | none |
| fitted | live law, permeability / 8.6 | none (the stand-in) |
| leak-lo, leak-hi | pump per area with solute leak; stall pressure held at 1,990 Pa | none: pump 0.4 and 1.6e-6 osmol/m²/s |
| leak-cal | same | pump solved for 200 pL at 12 h |
| water-cal | live law plus water leak through junctions (flow = G × pressure) | G solved for 200 pL at 12 h |
| cap-cal | fixed pump capacity per embryo, no solute leak | capacity solved for 200 pL at 12 h |

Each calibrated arm is also run with the pump halved (reported, not scored).

## Growth target (independent of the fit)

Ryan et al. 2019: fluid accumulation starts at about E3.0 and the cavity occupies at least half of the embryo's
volume by E3.5, twelve hours later, and keeps expanding to E4.0. With a 268 pL embryo this is 130–270 pL at
12 h (the two readings of "half of total volume"). Target for calibrated arms: 200 pL. The 8.6 factor was chosen
from a rougher reading of the same paper, so the target is independent of the mechanisms but not of that paper.

## Gates per arm

1. **Budgets:** water and solute ledgers close to 1e-6.
2. **Sensible state:** pressure never above 2 kPa in 30 h, osmotic excess within 5% of the bath, volume never falls.
3. **Growth:** 130–270 pL at 12 h and volume at 24 h at least 1.3 times that at 12 h.
4. **Sourced parameter:** pump per area inside 0.4–1.6e-6 osmol/m²/s (my 6 December calibration note); pump
   capacity at most 1e6 sodium pumps per cell (30 pumping cells, 100 cycles/s, 2 osmoles per cycle — textbook
   orders of magnitude, not embryo measurements). The water leak has no sourced value, so it cannot pass gate 4.

## Known before registration

I derived on paper that the pump–leak arm gives a net flux (j/c0 − Lp·λ·P)/(1+λ) with λ the leak relative to
osmotic water coupling, so it acts as an effective permeability Lp·λ/(1+λ); and that the literature pump range
then gives only a 1.3–2.3-fold slowdown. W3 and W4 are therefore close to derived. No arm was run to an outcome
before registration; the build check prints none. During the build I saw that a strong water leak stops the
pocket leaving its seed size (the solver failed there), and added a seed-size floor.

## Forecasts

| | Forecast | p |
|---|---|---|
| W1 | Reduced preparation within 15% of the live `limited` and `early` arms at 12 h and at the end, all 10 runs | 0.50 |
| W2 | Budgets close in every arm | 0.90 |
| W3 | Pump–leak at both literature pump values overshoots (more than 270 pL at 12 h) | 0.75 |
| W4 | Calibrated pump–leak needs a pump below 0.4e-6 osmol/m²/s | 0.80 |
| W5 | Calibrated water leak stops growing (24 h volume under 1.3 × 12 h volume) | 0.70 |
| W6 | Fixed pump capacity passes all four gates | 0.65 |
| W7 | Calibrated pump–leak keeps the osmotic excess under 1 mOsm | 0.60 |
| W8 | Exactly one mechanism arm passes all four gates | 0.45 |

Scoring: Brier over the eight. Verifier `reviews/2026-12-09-claude-inflow-limit-verify.py` re-integrates every
arm with its own equations and a different solver.

## Limits known in advance

One cavity, a sphere, fixed fitted area law; no collapses, no junction rupture; one solute; the pump range and
pump count are not embryo measurements; the growth target is a twofold window from one paper. A pass here
licenses only the next step (the mechanism as an off-by-default option in the live model), not a claim about
embryos.
