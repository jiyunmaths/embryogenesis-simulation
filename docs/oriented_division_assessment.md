# Oriented divisions: assessment (oriented-division-v1)

Run 10 December 2026, registered before outcomes. 35 of 35 runs finished; 29 clean. The six
unclean runs (tilt03 1311, tilt1 1314, radial 1312 and 1314, radial_polar 1311 and 1312, all early
clock) are flagged because the cavity touched the embryo surface at some step; their ledgers and
volumes are within tolerance. The independent verifier
(`reviews/2026-12-10-claude-oriented-division-verify.py`) matches `summary.json`.
Forecasts: 13 of 14 on the forecast side, Brier 0.133 (R12 was the miss: fates were unaffected).

Couplings on: moving cells, cavity as a pocket body, shell envelope, ligand compartment, fates,
one-clock settings. The axis rule lives in a runner subclass (`benchmarks/oriented_division.py`);
with zero bias the run equals the pump-capacity early control cell for cell (R2, 5 of 5).

## Result

Radial divisions at the 8-to-16 and 16-to-32 rounds make an inner cell mass of the embryo's size at
32 cells. The cavity then removes it.

Inner cells per history (1311–1315):

| arm (clock) | 16 cells | 32 cells | t = 12.1 | 64 cells | t = 28.1 | end |
|---|---|---|---|---|---|---|
| none (early) | 0,0,0,0,0 | 3,4,2,3,3 | 5,4,5,5,5 | 4,1,2,2,3 | 0,0,1,1,1 | 0,0,0,0,0 |
| tilt03 (early) | 0,0,0,0,0 | 4,5,6,5,6 | 7,5,7,5,7 | 6,1,5,2,4 | 0,0,1,0,1 | 0,0,0,0,0 |
| tilt1 (early) | 1,1,0,1,1 | 10,10,13,8,10 | 11,10,7,8,7 | 7,8,3,4,5 | 0,0,0,2,1 | 0,0,0,1,0 |
| radial (early) | 1,1,1,1,0 | 12,10,11,13,12 | 8,6,6,10,10 | 4,4,2,6,6 | 0,1,1,0,1 | 0,0,0,0,0 |
| radial_polar (early) | 0,0,0,0,0 | 9,11,12,8,10 | 9,12,8,8,9 | 7,3,4,7,4 | 1,0,0,0,1 | 1,0,0,0,0 |
| radial (supply) | 1,1,1,1,0 | 12,10,11,13,12 | 15,13,12,16,14 | 20,16,19,19,20 | 8,11,13,12,11 | 3,9,7,4,7 |
| radial_polar (supply) | 0,0,0,0,0 | 9,11,12,8,10 | 14,14,12,14,13 | 21,21,22,20,19 | 9,12,11,12,13 | 4,2,4,2,5 |

- **Making the mass.** β = 1 and fully radial give 8–13 inner cells at 32 cells (embryos: about
  10–12); β = 0.3 gives 4–6. The mean radial cosine of the axis goes from 0.10–0.23 (model) to
  0.30–0.37 (β = 0.3), 0.995 (β = 1) and 1.0. Radial division at 8-to-16 alone makes almost no
  inner cells (0–1 at 16 cells); the mass comes from the 16-to-32 round. No overshoot (R14 false).
- **Losing it.** With the cavity opening at 32 cells the count falls steadily as the cavity fills
  (radial 1311: 10 at t = 10, 5 at t = 16, 2 at t = 20, 0 by t = 26) and every arm ends at 0–1.
  With the cavity opening late the mass peaks at 16–22 at 64 cells and ends at 2–9, no better than
  the unbiased model on that clock (3–7).
- **Polarity changes** (unequal inheritance, apolar tension ratio 1.5) add nothing: same counts at
  32 cells, same or fewer at the end.
- **Cavity position.** No one-sided mass: depth 0.01–0.10 (0.15 needed). On the late clock the
  surviving inner cells lie opposite the cavity offset (cosine −0.86 to −1.0), as before.
- **Fates.** NANOG-high at the end is within 3 of the control in every early radial run (32, 32,
  40, 32, 32 against 32, 32, 39, 32, 32). Inner cells at the end on the late clock are mixed
  (radial: 9 NANOG-high, 21 GATA6-high over five histories). Position does not set fate here.
- **Numerics.** Biased arms have rejected relaxation steps (up to 1,372 in radial_polar 1312); the
  early-clock end counts are 0–1 in clean and unclean runs alike.

## What this means

1. The post hoc reading of polar-inheritance-v1 is confirmed by a registered test: the division
   axis, not polarity inheritance or contractility, limited inner-cell number. One rule gives the
   right number at 32 cells.
2. The remaining failure is retention. The cavity grows to about 695 pL and the tissue thins to
   one layer; nothing holds the inner cells together or lets outer cells spread instead.
   inner-cells-v1 found that a higher outer-face tension kept 10–13 inner cells on the late clock
   but had none to keep on the early clock. Radial divisions now supply them, so the combination
   is the natural next test.
3. The rule is imposed. A polarity-dependent axis (apical domain captures the spindle) should
   replace it once retention is solved.

## Limits

Imposed rule; five histories; six runs unclean by the surface-contact flag; the β = 1 and radial
arms are nearly the same intervention. The time course in "losing it" is read from one history.
