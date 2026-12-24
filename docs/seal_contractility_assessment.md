# Seal and contractility: assessment (seal-contractility-v1)

Registered 11 December 2026 at 13:47, before any outcome. The runs finished at 18:21 and were
scored the same day.

- **Completion.** 15 of 20 runs finished. All five failures are early-clock runs, and none was
  rescued:
  - History 1314 failed in every early arm (sc15 at t = 22.6, sc2 and sc3 at 21.6). The cause was
    a cell whose power cell vanished under the small weight perturbation the energy gradient uses
    (`TypeError` in `local_delta`). The gradient was called from the seal's guarded descent.
  - History 1313 failed in sc15 and sc2 at t = 28.25. One face failed the contact-area consistency
    check in `live_cavity.extract`, off by 1.1e-5 and 1.9e-6 against a tolerance of 1e-7. This is
    the failure seal_coh-early-1313 had in sealed-outer-layer-v1.

  The seal-early runs of both histories finished without contractility.
- **Cleanliness.** One finished run is clean (sc2-supply-1315). In the other 14, the cavity touched
  the embryo surface at some point; the largest contact area was 4e-7 to 1.6e-3. The comparison
  seal runs show the same: every early run and two of five late runs. Solver status, water ledger
  and envelope pass in every finished run.
- **Verification.** The independent verifier (`reviews/2026-12-11-claude-seal-contractility-verify.py`,
  written before outcomes) matches `summary.json`.
- **Forecasts.** The registered scorer leaves an item unscored when any run of its arm did not
  finish. Only C1 (all runs clean) and C8 (one-sided mass on the late clock) can be scored. Both are
  false, on the side I forecast (0.15 and 0.35); Brier 0.073 on two items. The other 11 items are
  unscored.

Couplings on: moving cells, cavity as a pocket body, shell envelope, ligand compartment, fates,
one-clock settings, pump capacity. Every arm also has radial divisions, unequal polarity
inheritance, apolar surface tension and the seal. Contractility acts once a cavity body exists.

## Result

Making inner cells' cavity faces 1.5 to 3 times as costly changes nothing that matters.

- **No one-sided mass.** In every finished run, every inner cell still lines the cavity at the end,
  except one cell in sc2-supply-1312. No run forms a one-sided inner mass.
- **Placement unchanged.** The cavity sits as close to the centre as without contractility.
- **Fates unchanged.** NANOG-high counts equal the comparison's in every history.

| arm (clock), histories finished | inner at end | inner lining the cavity | depth at end | cavity water at end, pL | NANOG-high |
|---|---|---|---|---|---|
| comparison, m = 0 (early) | 22, 22, 25, 18, 18 | 22, 22, 23, 18, 18 | 0.112, 0.058, 0.075, 0.035, 0.076 | 313, 297, 234, 347, 360 | 32, 32, 37, 32, 32 |
| sc15, m = 0.5 (early): 1311, 1312, 1315 | 22, 22, 18 | all | 0.100, 0.064, 0.068 | 308, 296, 354 | 32, 32, 32 |
| sc2, m = 1 (early): 1311, 1312, 1315 | 20, 22, 18 | all | 0.088, 0.069, 0.056 | 327, 297, 348 | 32, 32, 32 |
| sc3, m = 2 (early): 1311, 1312, 1313, 1315 | 20, 22, 25, 18 | all | 0.082, 0.068, 0.083, 0.045 | 324, 295, 227, 342 | 32, 32, 37, 32 |
| comparison, m = 0 (supply) | 21, 21, 22, 20, 19 | all | 0.112, 0.131, 0.111, 0.113, 0.128 | 316, 328, 308, 323, 356 | 32 each |
| sc2, m = 1 (supply): all | 21, 21, 22, 20, 19 | 21, 20, 22, 20, 19 | 0.099, 0.119, 0.083, 0.102, 0.098 | 309, 314, 295, 314, 330 | 32 each |

**Post hoc** (`reviews/2026-12-11-claude-seal-contractility-posthoc.py`, written after the outcomes):

- **Over time.** In every run the cavity starts well off-centre (depth 0.50–0.75 when it forms) and
  moves to the centre as it grows. Contractility does not change this path: the mean depth difference
  from the comparison over a run is −0.030 to +0.017. While the cavity is small, 5–10 inner cells
  (16–19 on the late clock) do not touch it, as in the comparison; it reaches them as it grows.
- **Inner cells still line most of it.** At the end they hold 51–78% of the cavity's lining by area,
  or 32–56% by face count.
- **Late clock.** Paired on the same histories, contractility leaves the cavity slightly more
  central in 5 of 5 (depth 0.011–0.030 lower) and slightly smaller in 5 of 5 (7–26 pL less). That is
  the opposite of what was hypothesised. I have not checked the mechanism.
- **Which items the failures could not have changed.**
  - C3, C4, C5, C6, C7, C10 and C13 would be false whatever the missing runs had done.
  - C2, C11 and C12 stay open.
  - C9 stays open too. The finished-run medians do not rise with m: 0.075 for the comparison, then
    0.068, 0.069 and 0.075.

  These bounds are not a score. On them, C10 (more water) would be my one miss.
- **Solver load.**
  - Early clock: enclosure rejections are of the order the seal arm already had (1,283–2,398 per
    finished run, against 800–2,163).
  - Late clock: they are 2–6 times higher (674–849, against 125–377).
  - Seal breaches: the failed runs had 4–8 breach steps before failing. The finished runs had 0–2,
    except sc3-early-1313, which had 5.

## What this means

1. **This route is closed in this model.** With the seal and radial divisions, inner cells do not
   leave the cavity even when their cavity faces cost three times as much. Either lining the cavity
   is still the lower-energy arrangement at these tensions, or the relaxation cannot reach the other
   arrangement. This study cannot tell which. For an inner cell to come off the cavity, an outer
   cell has to spread over the cavity in its place: a thin, one-cell wall like the mural
   trophectoderm. The model's cells are near-isotropic power cells of fixed volume, so that thinning
   may be out of reach (a hypothesis, not tested here).
2. **A one-sided mass needs a different ingredient.** The candidates:
   - an outer layer that can thin over the cavity;
   - a cavity that starts, and stays, away from the inner cells;
   - inner–inner adhesion strong enough to hold the inner cells together as the cavity grows.
   Making the inner cells' cavity faces costly is not enough.
3. **Fates do not follow.** Position and contractility leave the labels unchanged, as in every
   recent shape study: fates settle before the cavity forms.
4. **Robustness.** Contractility exposes two fragile points in the geometry code:
   - the energy gradient fails when a cell's power cell vanishes under its small perturbation;
   - the contact-area check fails by 1e-6 to 1e-5 against its 1e-7 tolerance.

   Both arise during the seal's guarded descent or just after it. Nothing is ported into the
   model.

## Limits

- The seal and radial divisions are imposed. Contractility is a multiplier on cavity-face
  tension only; cell–cell tensions are unchanged.
- Five of 15 early-clock runs failed. 11 of 13 items cannot be scored under the registered rule.
- The surface-contact flag affects 14 of 15 finished runs, as it did the comparison.
- The comparison runs come from sealed-outer-layer-v1: same histories, clocks and code apart from
  contractility. Their area share was not recorded, so area comparisons are within this study only.

## Correction, 12 December 2026 (outer-thinning-v1)

The inner cells kept here were held by the seal's centre nudge, not by its energy rule. The nudge moves an exposed
sealed cell 3% towards the embryo centre, up to 30 times per step.

- In outer-thinning-v1 the same seal without the nudge kept 0–2 inner cells at the end, as with no seal at all, and
  the cavity reached 694 pL.
- The seal's other rule, rejecting steps that expose a sealed cell, did not stop exposure: up to 16–25 sealed cells
  were exposed at once.
- The nudge also explains why the kept cells line the cavity: it pushes them towards the centre, where the cavity is.

See `docs/outer_thinning_assessment.md`.
