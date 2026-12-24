# Why the model has almost no inner cells: assessment (inner-cells-v1)

Claude, 10 December 2026. Registered 14:37 EST, finished about 16:00 EST. Protocol: `docs/inner_cells_protocol.md`.
Verifier `reviews/2026-12-10-claude-inner-cells-verify.py` matches `summary.json`.

## Result

A tension difference between inner and outer cells keeps the inner cells the model already has, but makes no new
ones. When the cavity opens late (about 12 inner cells present), doubling the cost of outer cells' cavity faces
keeps 10–13 of them to the end against 3–7 with equal tensions. When the cavity opens at 32 cells, as in the
current one-clock setting, no arm ends with more than 3 inner cells. The cavity stays close to the centre in
every run, and fates do not change.

30 of 30 runs finished; 29 clean (in `face_low-early-1315` the cavity touched the embryo surface). 4 of 10
forecasts true, 5 of 10 on the forecast side, Brier 0.276, which is worse than an even guess.

## Couplings on

Moving cells, pocket-body cavity, shell envelope, ligand compartment, pump capacity, fates with the reference
fate-to-mechanics coupling. 64 cells, step 0.125, end 34.5. GPU: GTX 1080 Ti, 4 workers.

## Numbers (five histories, 1311–1315)

Inner cells at the end, with the peak over the run in brackets:

| Arm | Pump on at 32 cells (early) | Pump on at t = 18 (supply) |
|---|---|---|
| Equal tensions (pump-capacity-v1) | 0, 0, 0, 0, 0 | 3, 3, 5, 6, 7 |
| cohesion (inner–inner contacts ×0.5) | 0, 0, 0, 0, 1 (5–7) | 11, 12, 5, 10, 5 (11–16) |
| face_low (outer cavity faces ×0.5) | 0, 0, 0, 0, 0 (5–8) | 6, 10, 7, 8, 5 (11–16) |
| face_high (outer cavity faces ×2) | 3, 0, 2, 3, 3 (4–5) | 12, 11, 10, 13, 12 (11–16) |

- Cavity position at the end: depth (centre distance over embryo radius) 0.01–0.10 in all 30 runs. On the supply
  clock the inner cells lie opposite the cavity's offset (cosine −0.87 to −1.00) and the tissue is 2.5–4 µm thick
  on the near side against 12–14 µm on the far side in the cohesion arm; face_high gives 7–8 against 9–10 µm.
- Cavity water: equal to base in cohesion-early and face_low; 1% lower in three cohesion-supply runs; 8–16% lower
  in face_high-supply (375–417 against 448 pL) and up to 8% lower in face_high-early.
- NANOG-high count at the end: within 1 of base in all 30 runs.
- Rejected relaxation steps: 0 in all ten face_high runs; 91–449 in cohesion-supply and 241–423 in
  face_low-supply; 0–332 on the early clock. The base runs did not record this number.

## Forecasts

| | Forecast | p | Outcome |
|---|---|---|---|
| I1 | All 30 runs complete and clean | 0.55 | false (one unclean) |
| I2 | cohesion, early: ≥ 3 inner at the end in ≥ 4 of 5 | 0.45 | false |
| I3 | cohesion, supply: ≥ 8 inner at the end in ≥ 4 of 5 | 0.55 | false (3 of 5) |
| I4 | face_low: inner at the end no more than base in ≥ 8 of 10 | 0.70 | false (7 of 10) |
| I5 | face_high, supply: ≥ 8 inner at the end in ≥ 4 of 5 | 0.60 | true (5 of 5) |
| I6 | face_high, early: ≥ 3 inner at the end in ≥ 4 of 5 | 0.50 | false (3 of 5) |
| I7 | early clock: no run ends with 10 or more inner cells | 0.70 | true |
| I8 | No arm gives a one-sided inner mass in ≥ 4 of 5 | 0.65 | true |
| I9 | NANOG-high within 3 of base in ≥ 24 of 30 runs | 0.55 | true (30 of 30) |
| I10 | Cavity water within 2% of base in every run | 0.80 | false |

## Reading

- **Retention is solvable; supply is the gap.** On the early clock the inner count never exceeds 8 at any time in
  any arm, so there is nothing to retain. The model makes inner cells only by packing, which gives about a fifth
  of 64 cells, and an early cavity pre-empts even that. An embryo has 10–13 inner cells at 32 cells, made at the
  8-to-16 and 16-to-32 divisions.
- **face_high is the clean result.** It holds nearly every inner cell with no rejected steps. It also raises the
  cavity's surface cost, so the cavity is smaller; the two effects are not separated here.
- **cohesion and face_low are uncertain.** Both keep more inner cells than base on the supply clock, but with
  hundreds of rejected relaxation steps, so part of the retention may be cells that were not allowed to move. My
  argument that face_low could not help was wrong or was masked by this; I cannot say which from these runs.
- **No off-centre cavity.** The pre-set depth threshold (0.15) was not met anywhere (largest 0.10). The inner
  group does sit opposite the cavity's small offset, so the arrangement has the right sense but not the size.
- **Fates are untouched by any of this**, as in the earlier coupled studies.

## Limits

The tension difference follows a cell's position at that moment and has no memory. Factors 0.5 and 2 are probes.
One strength per factor, no combinations. Rejected steps were not recorded in the base, so their effect cannot be
compared. The envelope has a fixed shape. 64 cells only.

## What this points to (not run)

Inner cells have to be made at division and kept by a property the cell carries: polarity inherited unequally by
the two daughters, with apolar cells more contractile (about 1.5 times; Maître et al. 2016). That needs a new,
off-by-default model option, and its test is whether 32 cells then hold about ten inner cells before the cavity
opens, and whether the cavity is pushed to one side of them.
