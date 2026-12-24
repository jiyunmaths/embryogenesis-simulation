# Sealed outer layer: assessment (sealed-outer-layer-v1)

Run 11 December 2026, registered before outcomes.

- **Completion.** 19 of 20 runs finished. `seal_coh-early-1313` stopped at t = 21.75. It failed a
  contact-area consistency check in the model's graph extraction (`live_cavity.extract`), on a face
  of area 2e-4 that was 2% off. The failure is kept, and S5 and S13 cannot be scored.
- **Cleanliness.** 8 runs are clean: all five seal_plain runs and three of five seal-supply runs.
  Every seal-early run and every finished seal_coh run is flagged because the cavity touched the
  embryo surface.
- **Verification.** The independent verifier (`reviews/2026-12-11-claude-sealed-outer-layer-verify.py`)
  matches `summary.json`.
- **Forecasts.** 11 of 13 scored, 9 of 11 on the forecast side, Brier 0.182. The misses are S8
  (cavity size) and S10 (seal_plain kept 8).

Couplings on: moving cells, cavity as a pocket body, shell envelope, ligand compartment, fates,
one-clock settings, pump capacity. Every arm has unequal polarity inheritance and apolar surface
tension. seal, seal_coh and the comparisons also have radial divisions. The seal acts once a cavity
body exists.

## Result

The seal keeps every inner cell, and the inner population grows to about a third of the embryo.
It does not cluster: every inner cell lines the cavity, as a second layer around it. The cavity moves
only slightly off-centre, away from the thicker inner layer, and grows to half the volume or less,
because the cells lining it no longer pump.

| arm (clock) | inner at 32 cells | t = 12.1 | 64 cells | end | inner lining the cavity | cavity at end, pL | depth | near / far wall, µm |
|---|---|---|---|---|---|---|---|---|
| comparison, no seal (early) | 9,11,12,8,10 | 9,12,8,8,9 | 7,3,4,7,4 | 1,0,0,0,0 | — | 694 | 0.012–0.039 | — |
| seal (early) | 9,11,12,8,10 | 15,16,17,16,12 | 22,22,25,18,18 | 22,22,25,18,18 | 22,22,23,18,18 | 234–360 | 0.035–0.112 | 3.9–7.4 / 11.0–15.5 |
| seal_coh (early, 4 of 5) | 9,11,—,8,10 | — | — | 22,22,—,18,20 | 21,22,—,18,20 | 296–344 | 0.035–0.105 | — |
| seal_plain (early) | 3,4,2,3,4 | 6,4,7,6,6 | 9,8,9,7,9 | 9,8,9,7,9 | all | 519–575 | 0.028–0.059 | 3.8–5.8 / 9.0–10.7 |
| comparison, no seal (supply) | 9,11,12,8,10 | 14,14,12,14,13 | 21,21,22,20,19 | 4,2,4,2,5 | — | 448 | 0.061–0.085 | — |
| seal (supply) | 9,11,12,8,10 | 14,14,12,14,13 | 21,21,22,20,19 | 21,21,22,20,19 | all | 308–356 | 0.111–0.131 | 2.3–4.0 / 15.4–16.3 |

- **The seal holds.** No inner cell is lost in any run. At most 3 sealed cells sit on the surface at
  once, on at most 7 steps. Outer cells that become inner are sealed in, so the count rises to
  18–25 of 64 at 64 cells and then stays fixed (no division after 64 cells).
- **Lining, not cluster.** At the end every inner cell touches the cavity (S12 fails). The inner
  layer is thicker on one side: the cavity sits towards the near wall (2–7 µm) with the inner cells
  opposite (side cosine −0.89 to −1.00, S7). The depth reaches only 0.11–0.13 even on the late
  clock, short of 0.15 (S3, S4, S6 fail).
- **Smaller cavity.** Water enters a cavity only through the faces of outer cells (`pump_gate =
  "polar"`). A cavity lined mostly by sealed inner cells therefore gets a small share of the pump. It
  ends at 234–360 pL against 694 pL early and 308–356 against 448 late (S8 fails). This is a coupling
  from position to hydraulics that the design did not anticipate.
- **Fates.** NANOG-high at the end equals the comparison in every history (32,32,37,32,32; S9).
  Inner cells are mixed: 9–13 NANOG-high and 8–12 GATA6-high per embryo (S11).
- **Without radial divisions** (seal_plain), internalisation alone raises the inner count from 2–4
  at 32 cells to 7–9 (S10 holds, against my 0.30).
- **Cohesion** among apolar cells adds nothing in the four runs that finished.
- **Solver load.** The guard costs 34–1,710 seal rejections and 216–675 nudges per early run, and
  enclosure rejections stay high (800–2,165). One run failed.

## What this means

1. With radial divisions and a seal, the model makes an inner population of the right order (18–25
   of 64 cells) and keeps it through the first expansion. The early-clock loss of the last three
   studies is solved, but by imposed rules.
2. Kept inner cells spread over the whole cavity as a lining layer. A one-sided mass needs inner
   cells to avoid the cavity. In inner-cluster-v1, making their cavity faces costly pushed them out
   to the surface. With the seal they cannot leave, so seal plus inner cavity-face contractility
   (Dumortier et al. 2019) is the next test.
3. Who lines the cavity now sets how fast it grows. Once inner cells stop lining it, outer cells
   would pump again. In the embryo the mural trophectoderm lines most of the lumen and pumps.
4. Nothing is ported into the model.

## Limits

- The seal and the radial divisions are imposed.
- Five histories per arm; one failed run.
- The surface-contact flag affects every early seal run. The pattern in the clean late runs is
  the same.
- Comparison runs come from two earlier studies with the same histories and clocks.

## Correction, 12 December 2026 (outer-thinning-v1)

The inner cells kept here were held by the seal's centre nudge, not by its energy rule. The nudge moves an exposed
sealed cell 3% towards the embryo centre, up to 30 times per step.

- In outer-thinning-v1 the same seal without the nudge kept 0–2 inner cells at the end, as with no seal at all, and
  the cavity reached 694 pL.
- The seal's other rule, rejecting steps that expose a sealed cell, did not stop exposure: up to 16–25 sealed cells
  were exposed at once.
- The nudge also explains why the kept cells line the cavity: it pushes them towards the centre, where the cavity is.

See `docs/outer_thinning_assessment.md`.
