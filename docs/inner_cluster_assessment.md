# Inner cluster: assessment (inner-cluster-v1)

Run 11 December 2026, registered before outcomes. 30 of 30 runs finished; 10 clean. The 20
unclean runs are all on the early clock and are flagged because the cavity touched the embryo
surface. That covers 2 of 5 base runs (the same two as oriented-division-v1 radial_polar), 4 of 5
free15, 4 of 5 free3 and 5 of 5 in each cohesion arm. The independent verifier
(`reviews/2026-12-11-claude-inner-cluster-verify.py`) matches `summary.json`. Forecasts: 11 of 12
on the forecast side, Brier 0.142. The one miss is C10, the late clock keeping 12.

Couplings on: moving cells, cavity as a pocket body, shell envelope, ligand compartment, fates,
one-clock settings. Every arm has radial divisions, unequal polarity inheritance and apolar surface
tension (runner subclass). The state-keyed cavity-face and cohesion rules are applied in the runner
by handing the model's relaxation step a changed tension matrix. The base arm equals
oriented-division-v1 radial_polar-early cell for cell (C2, 5 of 5).

## Result

Making apolar inner cells contractile on the cavity, and adhesive to each other, does not cluster
them. On the early clock it removes them faster: 0–1 inner cells at the end in every arm. On the
late clock it changes nothing. The cavity stays central in all 30 runs and no run has a one-sided
inner mass.

Inner cells per history (1311–1315):

| arm (clock) | 32 cells | t = 12.1 | 64 cells | t = 28.1 | end |
|---|---|---|---|---|---|
| base (early) | 9,11,12,8,10 | 9,12,8,8,9 | 7,3,4,7,4 | 1,0,0,0,1 | 1,0,0,0,0 |
| free15 (early) | 9,11,12,8,10 | 9,9,8,7,8 | 5,3,5,3,5 | 1,0,0,0,0 | 1,0,0,0,0 |
| free3 (early) | 8,8,8,7,8 | 9,7,5,5,6 | 2,2,1,2,4 | 0,0,0,0,0 | 0,0,0,0,0 |
| free3_coh (early) | 8,8,8,7,8 | 9,7,6,6,6 | 3,2,1,1,4 | 0,0,0,1,0 | 0,0,0,1,0 |
| free5_coh (early) | 8,8,7,8,8 | 5,7,5,5,8 | 5,3,3,5,6 | 1,0,2,0,1 | 0,0,1,0,1 |
| free3_coh (supply) | 8,8,8,7,8 | 13,10,12,14,10 | 23,23,23,23,21 | 9,10,9,12,10 | 6,3,3,2,5 |

- **Early clock.** The stronger surface tension (k = 2 or 4) already lowers the count at 32 cells
  from 8–12 to 7–8. The cavity rule (free3) then lowers the count at 64 cells from 3–7 (base) to
  1–4. Cohesion adds at most a cell. The strongest arm (free5_coh) keeps 3–6 at 64 cells but ends
  at 0–1 like the others.
- **Late clock.** free3_coh against oriented-division-v1 radial_polar-supply (same rules without
  the cavity and cohesion terms): 21–23 against 19–22 at 64 cells, and 2–6 against 2–5 at the
  end. The rules are neutral here. They do not give the about 12 that doubled outer cavity-face
  tension gave in inner-mass-retention-v1 (C10 fails).
- **Lining.** At the end every remaining inner cell still touches the cavity, even at a cavity-face
  tension 3 or 5 times that of polar cells. The rule does not make the cells leave the cavity
  face; it makes them leave the inside.
- **Cavity.** Depth at the end ≤ 0.035 early and ≤ 0.068 late; water 694 pL early and 448 pL late,
  as without the rules. Where inner cells remain, they sit opposite the small offset (cosine −0.5
  to −1.0), as in the last study.
- **Fates.** NANOG-high at the end equals base in every history (32,32,37–38,32,32; C11 holds).
- **Solver.** Rejected steps rise from 0–1,400 (base) to 1,100–2,460 per early run; run time
  roughly triples. The surface-contact flag rises from 2 of 5 to 4–5 of 5. End counts in the clean
  runs (base 1313–1315, free15 1315, free3 1314: 0 inner cells) lie within the range of the
  flagged ones.

## Forecasts

| | statement | p | outcome |
|---|---|---|---|
| C1 | all 30 runs complete and clean | 0.25 | no (20 unclean) |
| C2 | base equals radial_polar-early, 5 of 5 | 0.85 | yes |
| C3 | free3 ≥ 8 inner at 64 cells | 0.45 | no (1–4) |
| C4 | free3 ≥ 8 inner at end | 0.35 | no (0) |
| C5 | free15 ≥ 8 inner at 64 cells | 0.40 | no (3–5) |
| C6 | free3_coh ≥ 8 inner at end | 0.30 | no (0–1) |
| C7 | free3_coh one-sided | 0.20 | no |
| C8 | free5_coh ≥ 8 inner at end | 0.25 | no (0–1) |
| C9 | free5_coh depth ≥ 0.15 | 0.30 | no (≤ 0.029) |
| C10 | free3_coh supply ≥ 12 inner at end | 0.70 | no (2–6) |
| C11 | free3_coh NANOG-high within 3 of base | 0.55 | yes |
| C12 | no pair one-sided | 0.60 | yes |

The protocol said that I could not tell whether the rule would cluster the cells or push them out.
It pushed them out. My late-clock forecast wrongly assumed that any cavity-face penalty acts like
the doubled outer-face tension of the last study. That rule acted on outer cells, and only by
position.

## What this means

1. Tension rules keyed to cell state, at up to five times the measured contrast, do not keep an
   inner mass through an expansion that starts at 32 cells. Together with the last study, no
   tension rule tried so far does: position-keyed or state-keyed, on cavity faces, surface faces or
   cell–cell faces.
2. Making a cell's cavity face costly does not move it off the cavity. Inner cells stay on the
   cavity until they reach the surface. In this model, the cavity body wets every inner cell it
   reaches, and the cells' only way out is outward.
3. The central cavity is untouched by every rule. An off-centre cavity needs something that sets
   where the cavity grows (for example where water enters, or a stiff inner cluster it cannot
   wet), not how cells feel its faces.
4. Nothing is ported into the model.

## Limits

Imposed division and tension rules; five histories; 20 of 30 runs flagged for surface contact (end
counts in clean and flagged runs agree); the late-clock comparison crosses two studies with the
same histories and clock; tension ratios 3 and 5 exceed the measured 1.5.
