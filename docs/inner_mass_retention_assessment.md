# Inner-mass retention: assessment (inner-mass-retention-v1)

Run 10–11 December 2026, registered before outcomes. 30 of 30 runs finished; 25 clean. The five
unclean runs (radial 1312 and 1314, face15 1312, cohesion 1314, all early clock) are flagged because
the cavity touched the embryo surface; the two radial ones repeat oriented-division-v1 exactly. The
independent verifier (`reviews/2026-12-11-claude-inner-mass-retention-verify.py`) matches
`summary.json`. Forecasts: 10 of 12 on the forecast side, Brier 0.137 (misses: S3, face2 keeping 8
at 64 cells; S12, cavity size).

Couplings on: moving cells, cavity as a pocket body, shell envelope, ligand compartment, fates,
one-clock settings. Every arm has radial divisions at the 8-to-16 and 16-to-32 rounds (runner
subclass); the tension options are the model's own. The radial arm equals oriented-division-v1
radial-early cell for cell (S2, 5 of 5).

## Result

No tension rule keeps the inner mass when the cavity opens at 32 cells. Doubling the cavity-face
tension of outer cells keeps 11–14 when the cavity opens late.

Inner cells per history (1311–1315):

| arm (clock) | 32 cells | t = 12.1 | 64 cells | t = 28.1 | end | cavity at end, pL |
|---|---|---|---|---|---|---|
| radial (early) | 12,10,11,13,12 | 8,6,6,10,10 | 4,4,2,6,6 | 0,1,1,0,1 | 0,0,0,0,0 | 694 |
| face15 (early) | same | 9,6,5,11,7 | 5,4,3,8,0 | 2,3,1,4,0 | 2,0,0,2,0 | 680–694 |
| face2 (early) | same | 7,7,4,7,9 | 3,6,1,7,3 | 3,6,1,6,3 | 3,5,1,6,3 | 538–692 |
| cohesion (early) | same | 9,9,7,11,14 | 7,4,2,9,6 | 2,2,0,0,2 | 0,1,0,0,1 | 694 |
| face2_cohesion (early) | same | 9,11,7,10,10 | 4,8,3,7,4 | 4,5,3,6,4 | 4,5,1,5,4 | 567–694 |
| face2 (supply) | same | 15,13,12,16,14 | 20,16,19,19,20 | 14,14,15,13,13 | 12,14,12,12,11 | 366–417 |

- **Early clock.** With the doubled tension the count falls during the first expansion (t ≈ 10–18)
  and then holds: 1–7 at 64 cells, 1–6 at the end. Halved inner cohesion alone does nothing;
  combined with the doubled tension it adds at most one cell.
- **Late clock.** The doubled tension keeps 11–14 to the end, against 3–9 with radial divisions
  alone.
- **Cavity.** The doubled tension makes the cavity smaller (by up to 23% early, 7–18% late). It
  never sits to one side: depth ≤ 0.044, and on the late clock the cavity is nearly central
  (near/far wall 7–8 against 9–11 µm). The inner cells lie opposite the small offset (cosine
  −0.76 to −0.99), so the geometry has the right sense but not the size.
- **Fates.** NANOG-high at the end equals the radial arm in every history. Inner cells on the
  late clock are mixed (24 NANOG-high, 37 GATA6-high over five histories): inside position does
  not set fate.

## Post hoc comparison (not registered)

End inner counts with the doubled tension, with and without radial divisions:

| clock | without radial divisions (inner-cells-v1 face_high) | with (this study) |
|---|---|---|
| early | 3, 0, 2, 3, 3 | 3, 5, 1, 6, 3 |
| supply | 12, 11, 10, 13, 12 | 12, 14, 12, 12, 11 |

On the late clock the number kept is the same whether 3–5 or 10–13 inner cells existed at 32
cells. The kept number looks set by the tension rule and cavity size, not by the supply:
packing makes the extra cells by 64 cells anyway. On the early clock radial divisions add about one
cell. So the early cavity, not inner-cell supply, is the limit.

## What this means

1. The model can now make an embryo-sized inner group at 32 cells (radial divisions) and keep about
   12 of 64 cells inside if the cavity opens at 64 cells (doubled outer cavity-face tension). It
   cannot do both with the cavity opening at 32 cells, as in embryos.
2. The loss happens in the first expansion, when the cavity grows from 0 to about 200 pL around a
   tissue of 32–44 cells. Retention there needs something that acts before or during that
   expansion; the options tested act only through tensions of faces that touch the cavity.
3. The cavity is still central. An off-centre cavity needs an asymmetry the current rules lack
   (the inner group is spread around, not clustered on one side).
4. Nothing is ported into the model.

## Limits

Imposed division rule and position-keyed tensions; five histories; five runs unclean by the
surface-contact flag (end counts in the flagged runs lie within the range of the clean ones); the
post hoc comparison crosses two studies with the same histories and clocks.
