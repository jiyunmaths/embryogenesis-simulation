# Polarity inheritance and apolar contractility: assessment (polar-inheritance-v1)

Run 10 December 2026, registered before outcomes. 30 of 30 runs complete and clean. The independent
verifier (`reviews/2026-12-10-claude-polar-inheritance-verify.py`) matches `summary.json`.
Forecasts: 12 of 12 on the forecast side, Brier 0.1275 (all the "mechanism works" forecasts, held
below 0.5, were false).

Couplings on: moving cells, cavity as a pocket body, shell envelope, ligand compartment, one-clock
settings. The two changes live in a runner subclass (`benchmarks/polar_inheritance.py`), not in the
model; with both off the run equals the pump-capacity early control cell for cell (Q2, 5 of 5).

## Result

Neither change, nor both together, makes an inner cell mass.

Inner cells per history (1311–1315):

| arm (clock) | at 32 cells | t = 12.1 | at 64 cells | t = 28.1 | end |
|---|---|---|---|---|---|
| none (early) | 3,4,2,3,3 | 5,4,5,5,5 | 4,1,2,2,3 | 0,0,1,1,1 | 0,0,0,0,0 |
| inherit (early) | 3,3,3,3,3 | 5,5,5,5,5 | 4,2,2,2,3 | 1,0,0,1,1 | 1,0,0,0,0 |
| tension (early) | 3,4,2,3,3 | 5,4,5,5,5 | 5,1,1,2,3 | 1,0,0,1,1 | 0,0,0,0,0 |
| both (early) | 3,4,2,3,4 | 6,4,6,6,6 | 8,1,3,4,3 | 1,0,0,0,1 | 0,0,0,0,0 |
| strong (early) | 4,4,5,3,4 | 5,4,7,4,6 | 8,2,5,4,4 | 1,0,0,1,2 | 0,0,0,1,2 |
| both (supply) | 3,4,2,3,4 | 6,5,7,6,7 | 14,14,15,14,15 | 11,9,11,10,11 | 6,6,5,7,2 |

- The target of at least 8 inner cells at 32 cells was met in no run (maximum 5).
- With the cavity opening at 32 cells, every arm ends with 0–2 inner cells; the cavity (about
  695 pL) flattens the tissue to one layer whatever the tension rule.
- With the cavity opening late, "both" has 14–15 inner cells at 64 cells and 2–7 at the end. The
  unchanged model on this clock ended with 3–7 (inner-cells-v1), so the gain at the end is nil.
- No one-sided inner mass anywhere: cavity depth 0.01–0.09, against the 0.15 required.
- NANOG-high counts are within 3 of the control in every run (Q11); cavity opens on time (Q10).

## Why it fails (post hoc)

The limit is division orientation, not polarity or tension. Divisions follow the cell's long axis,
which for a surface cell lies in the surface, so both daughters usually keep a surface face. In the
16-to-32 round only about 18 of 80 divisions (3–4 per embryo) leave one daughter with under a
quarter of the surface, the same in every arm. That gives the 3–4 inner cells seen at 32 cells.
Embryos have about 10–12. Apolar cells that still have a surface face repolarise or stay outside
(0–4 apolar outer cells at 64 cells); extra surface tension does not pull them in at a ratio of
1.5 and only slightly at 2.17, where rejected steps also rise (up to 297).

## What this means

1. An inner cell mass needs oriented (radial) divisions or active internalisation at the 8-to-16
   and 16-to-32 rounds; a division-axis rule is the next thing to test.
2. Independently, the early-clock cavity removes whatever inner cells exist. Keeping them needs
   something the model lacks (an inner group that resists being spread, or a smaller cavity).
3. Nothing here should be ported into the model.

## Limits

One division-axis rule; five histories; the "why" is read from the division log after the run.
