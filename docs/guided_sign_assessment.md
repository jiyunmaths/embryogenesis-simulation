# Guided division with the embryo's sign: assessment (guided-sign-v1)

Registered 11 December 2026 at 23:32, before any outcome. It ran from 23:33 to about 01:10 on 12 December, on 2 GPU
workers, and was scored on 12 December.

- **Completion.** 15 of 20 runs finished. Five stopped at a guided 16→32 division, at t = 8.0–8.5:
  - four of five gs_full runs (1311, 1312, 1313, 1315);
  - gs_half_strong-1311.

  All five failed inside `patch_shares`, the apical-patch construction copied from Codex's guided cleavage. The
  half-area cap either could not be bracketed or lost area. This is the flat-facet edge case Codex met and fixed in
  te-icm-two-wave-half-guidance-v1 by giving tied facets fractional coverage. The failures are kept, with no rescue.
- **Flags.** Of the finished runs, gs_half and four of five gs_half8 runs are clean. The other five touched the
  embryo surface with the cavity: gs_half8-1314, gs_full-1314 and all four finished gs_half_strong runs.
- **Verification.** The independent verifier (`reviews/2026-12-11-claude-guided-sign-verify.py`, written before
  outcomes) matches `summary.json`. In every run the sign started at the first guided birth (t = 6.0) with the
  registered k.
- **Forecasts.** 8 of 11 items scored; 6 of 8 on the forecast side; Brier 0.124.
  - **Unscored.** H6, H7 and H8 cover arms with failed runs, which the registered rule leaves unscored. Post hoc
    bounds are given below.
  - **Misses.**
    - H4: I gave 0.55 that halfway guidance would reach 8 inner cells at 44 cells; it did in 3 of 5.
    - H9: I gave 0.50 to more inner cells than the reference sign at 64 cells; there were more in 3 of 5.

Couplings on: moving cells, cavity as a pocket body, shell envelope, ligand compartment and fates. One-clock settings,
early clock, no seal.

## Result

**The embryo's sign adds one to three inner cells under halfway guidance. That is not enough for 8 at 32 cells, and
the early cavity still removes them.**

Inner cells per history (1311–1315):

| arm | 32 cells | 44 cells | 64 cells | end | comparison at 32 cells (reference sign) |
|---|---|---|---|---|---|
| gs_half: halfway, both rounds | 7, 7, 6, 6, 5 | 9, 9, 8, 7, 6 | 10, 7, 3, 3, 3 | 0, 0, 0, 0, 1 | g_half 5, 4, 3, 4, 4 |
| gs_half8: halfway, 8→16 only | 6, 4, 5, 5, 5 | 11, 7, 9, 7, 8 | 4, 3, 6, 7, 6 | 0, 0, 0, 0, 1 | g_half8 5, 4, 3, 4, 4 |
| gs_half_strong: ratio 2.17 | –, 7, 7, 7, 7 | –, 8, 7, 5, 7 | –, 7, 5, 1, 6 | –, 0, 1, 0, 0 | g_half 5, 4, 3, 4, 4 |
| gs_full: full, both rounds | –, –, –, 8, – | –, –, –, 7, – | –, –, –, 8, – | –, –, –, 0, – | g_full 13, 11, 12, 12, 12 |

(– failed run)

- **More inner cells at 32 cells (H2, H5).** gs_half has more than g_half in all 5 histories, by 1–3. gs_half8 has
  more than g_half8 in 4 of 5, and ties in 1312.
- **Not enough (H3).** No history reaches 8 at 32 cells.
- **Briefly enough at 44 cells.** 3 of 5 reach 8 in each halfway arm, short of the 4 that H4 needed.
- **The early cavity still removes them.** By 64 cells most counts are falling. At the end there are 0–1 inner cells,
  and the cavity holds 694 pL at depth 0.01–0.05 (H10 true). There are more inner cells than with the reference sign
  at 64 cells in only 3 of 5 (H9 false).
- **Every inner cell at 32 cells descends from the lower-polarity daughter of its 8→16 division**, under both
  halfway schedules.
- **Guiding the 16→32 round too now adds cells.** gs_half has more than gs_half8 in 4 of 5 histories, by up to 3.
  With the reference sign the two schedules gave identical counts. The extra cells still come from the
  lower-polarity 8→16 lineages.
- **Fates.** NANOG-high cells at the end are within 3 of the reference sign in every history (H11).

**Post hoc** (`reviews/2026-12-12-claude-guided-sign-posthoc.py`, written after the outcomes):

- **Two separate implementations agree.** Codex ran the same question on its reference schedule, at a four-times-finer
  step, with the sign from compaction and ending at 32 cells. The 32-cell counts match mine within one cell in every
  history:
  - halfway at 8→16 only: mine 6, 4, 5, 5, 5; Codex 7, 4, 6, 5, 5;
  - halfway at both waves: mine 7, 7, 6, 6, 5; Codex 7, 7, 7, 6, 5.
- **The unscored items, in the runs that finished.**
  - H6: the four finished gs_half_strong runs all have 7 inner cells at 32 cells, so at most 1 of 5 could reach 8.
    It would be false whatever the failed run did.
  - H8: all five gs_full histories had 0 inner cells at their last 16-cell sample, taken before every failure. It
    would be false.
  - H7: the one finished gs_full run has 8 inner cells at 32 cells, against 12 with the reference sign.
- **Where the failures happened.** Every failure came at a guided 16→32 division. Every 8→16 division succeeded.

## What this means

1. **The sign helps, modestly.**
   - With the embryo's surface tension, the apolar daughters of halfway-guided 8→16 divisions go inside more often.
     The 32-cell count rises from 3–5 to 5–7.
   - Two implementations with different clocks, steps and start times agree.
   - The embryo has about 10–12 inner cells at 32 cells, so halfway guidance with the measured tension ratio still
     falls short. A stronger ratio (2.17) adds 0–2 more in the four runs that finished.
   - Under halfway guidance, the radial axis is still needed for the full count.
2. **Retention is still the block.** Even where the count reaches 8 at 44 cells, the early cavity removes the inner
   cells, as in every unsealed run. outer-thinning-v1 showed that the earlier sealed runs kept their inner cells only
   because the nudge moved them by hand.
3. **Full guidance with the sign was not tested here.**
   - The patch construction fails on flat facets in 4 of 5 histories.
   - Codex's patched runner gives 8–10 inner cells at 32 cells with full guidance in both waves (te-icm-two-wave-guidance-v2).
   - Rerunning gs_full would need a new version with the fractional-coverage fix.
4. **Nothing is ported into the model.**

## Limits

- **Failures.** Five runs failed in a copied geometry routine. The gs_full arm is essentially untested, and H6–H8 are
  unscored.
- **No run settles retention.** Early clock only, 64 cells, one stronger ratio.
- **The sign's start is a design choice.** It starts at the first guided birth; Codex started it from compaction.
  The counts agree anyway.
- **Not blind.** The comparison runs and the swap study were known.
