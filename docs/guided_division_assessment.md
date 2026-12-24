# Guided division: assessment (guided-division-v1)

Registered 11 December 2026 at 14:57, before any outcome. Run 19:00–20:20 and scored the same
day.

- **Completion.** 20 of 20 runs finished. Solver status, water ledger and envelope pass in every
  run. One run, g_half_seal-early-1311, is flagged because the cavity touched the embryo surface
  (largest contact area 2.4e-7).
- **Verification.** The independent verifier (`reviews/2026-12-11-claude-guided-division-verify.py`,
  written before outcomes) matches `summary.json`. It recomputes the YAP/CDX2 readout from the saved
  inputs and gets the same pair counts.
- **Forecasts.** All 12 items scored; 10 of 12 on the forecast side; Brier 0.128. The misses are G7
  and G8. I gave 0.45 and 0.40 that full guidance would match the radial rule and give both targets
  in the same history.

Couplings on: moving cells, cavity as a pocket body, shell envelope, ligand compartment, fates,
one-clock settings, early clock. No arm has apolar surface tension or surface-share inheritance.
Only g_half_seal has the seal.

## Result

- **Full guidance gives both targets.** Dividing along the cell's own apical axis gives 6–8 exposed
  low/high-YAP sister pairs at 16 cells and 11–13 inner cells at 32 cells. That matches the imposed
  radial axis in every history.
- **A halfway tilt gives neither convincingly.**
- **The early cavity still removes the inner cells.**

| arm | inner at 16 cells (post hoc) | at 32 cells | 64 cells | end | exposed low/high-YAP pairs at 16 cells (of 8) | lowest YAP of a low daughter | NANOG-high at end |
|---|---|---|---|---|---|---|---|
| none (comparison) | 0 each | 3, 4, 2, 3, 3 | 4, 1, 2, 2, 3 | 0 each | — | — | 32, 32, 39, 32, 32 |
| radial (comparison) | 1, 1, 1, 1, 0 | 12, 10, 11, 13, 12 | 4, 4, 2, 6, 6 | 0 each | — | — | 32, 32, 40, 32, 32 |
| g_full | 0, 0, 1, 1, 1 | 13, 11, 12, 12, 12 | 7, 4, 3, 5, 4 | 1, 0, 0, 0, 0 | 8, 8, 7, 7, 6 | 0.04–0.18 | 32, 32, 40, 32, 32 |
| g_half | 0 each | 5, 4, 3, 4, 4 | 4, 2, 4, 2, 3 | 1, 0, 0, 0, 1 | 2, 2, 2, 1, 2 | 0.45–0.50 | 32, 32, 38, 32, 32 |
| g_half8 | 0 each | 5, 4, 3, 4, 4 | 4, 1, 5, 5, 4 | 0, 0, 1, 0, 0 | 2, 2, 2, 1, 2 | 0.45–0.50 | 32, 32, 40, 32, 32 |
| g_half_seal | 0 each | 5, 4, 3, 4, 4 | 11, 9, 9, 11, 12 | 11, 9, 9, 11, 12 | 2, 2, 2, 1, 2 | 0.45–0.50 | 32, 32, 38, 32, 32 |

- **Full guidance matches the radial rule.**
  - g_full makes 11–13 inner cells at 32 cells, within 2 of the radial rule in every history (G2, G8).
  - It also gives 36 of 40 exposed low/high-YAP sister pairs at 16 cells (G6, G7). Codex reported
    34/40 with the same rule.
  - Every g_full division gives one daughter the whole apical patch and the other none (smaller
    share 0.00).
- **Halfway is not enough.** With a halfway tilt the count at 32 cells is 3–5, about the unguided
  count (2–4; G3, G4).
  - Its sister pairs are marginal: 9 of 40. The low daughter's YAP dips only to 0.45–0.50, against
    the 0.5 cutoff, so G5's pass rests on a small margin.
  - Codex reported 30/40 halfway pairs on reference settings and a four times finer step.
- **The early cavity still wins.** g_full's inner cells fall to 3–7 at 64 cells and 0–1 at the end,
  as with the radial rule (G9).
- **With the seal and halfway guidance** (G10, G12 fail):
  - 9–12 inner cells are kept from 64 cells on, and all of them line the cavity;
  - the cavity grows to 478–543 pL, against 234–360 with radial division and the seal;
  - it sits near the centre (depth 0.04–0.08), with no one-sided mass.
- **Fates.** NANOG-high at the end is within 1 of none-early's in every arm (G11).

**Post hoc** (`reviews/2026-12-11-claude-guided-division-posthoc.py`, written after the outcomes):

- **Where the inner cells come from.**
  - At 8→16, the daughter without the patch is born on the surface in 39 of 40 g_full divisions
    and 40 of 40 g_half divisions, as Codex found (38/40). So every arm has 0–1 inner cells at 16
    cells, the radial rule included.
  - Inner cells appear in the 16→32 round. There, full guidance places the patch-less daughter
    inside in 64 of 77 divisions; halfway guidance does so in 19 of 80.
- **Inner cells are the apolar lineage.**
  - At 32 cells every inner cell in g_full, g_half and g_half_seal has polarity 0.
  - In g_full the outer cells have median polarity 1, with 1–5 apolar outer cells per embryo. So
    the inner/outer split coincides with the apolar/polar split.
  - This follows from the patch rule: a daughter with no patch starts at polarity 0, and its YAP
    relaxes to it in 0.5 units. The low-YAP pairs under full guidance are close to built in. The
    open part was whether those daughters are still exposed at 16 cells; nearly all are.
- **Halfway guidance at 16→32 adds nothing to the count.** g_half and g_half8 have the same inner
  count at 32 cells in every history. The cells differ, though: g_half8's inner cells include cells with
  polarity up to 0.33–0.83.
- **Fewer lining cells, more water.** With the seal, the runs with 9 inner cells end at 513–543 pL;
  those with 11–12 end at 478–493 pL. Only outer faces pump, so this fits; n = 5.

## What this means

1. **The radial rule can be stated locally, but it is not emergent.** "Divide along your own apical
   axis" supplies the inner group as the radial rule does. For an outer cell the apical normal points
   outwards, so full guidance makes every division of an exposed cell asymmetric. A halfway bias
   gives about the unguided count. Guided cleavage therefore moves the imposed element from the axis
   to the guidance strength, and the strength must be near full.

   Embryos mix symmetric and asymmetric 8→16 divisions (Johnson & Ziomek 1981). The model cannot
   reach the embryo's inner count with a partial bias.
2. **No inner cells at 16 cells.** Daughters are placed at the model's separation along the axis,
   which leaves the inner daughter touching the surface at 8→16 in nearly every case. The model
   therefore has 0–1 inner cells at 16 cells under every rule; embryos have a few. This placement
   limit is shared with Codex's runs.
3. **Supply is no longer the bottleneck.** The early cavity and one-sidedness are. Guided division
   changes neither, and fates do not respond.
4. **Nothing is ported into the model.**

## Limits

- The patch rule sets daughter polarity from patch share, so the low-YAP daughters follow from it.
- The YAP readout is computed at step 0.125. A brief low spell can be missed, so a "no" is weaker
  than a "yes". The halfway pairs sit at the cutoff.
- Five histories on the early clock only. The comparisons come from oriented-division-v1, with the
  same plain settings.
- **The surface-tension sign is the model's, not the embryo's.** Every arm ran on the reference rule, under which a
  polarised cell's surface face costs 1.15 times an apolar one. Embryos have the opposite sign (Maître et al.
  2016).
  - With the reference rule, daughters without the patch are favoured on the surface. That may add to the 0–1
    inner cells at 16 cells.
  - Guidance was not tested with the corrected sign (k = 0.725 in polar-inheritance-v1).
  - Added 11 December, 21:05, after reviewing Codex's polarity swaps.

**Added 12 December, after outer-thinning-v1.** g_half_seal's 9–12 kept inner cells were held by the seal's centre
nudge, not by its energy rule. Without the nudge, the same seal keeps 0–2 inner cells, as with no seal
(`docs/outer_thinning_assessment.md`).
