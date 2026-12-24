# Outer-layer thinning: assessment (outer-thinning-v1)

Registered 11 December 2026 at 20:58, before any outcome. It ran from 21:00 on 11 December to 00:40 on 12 December
and was scored on 12 December.

- **Interruption.** The first launch stopped when the session ended at about 21:27. By then three records were saved:
  spread-early-1311 and 1312, finished, and spread-early-1314, failed. All pins were checked unchanged. The remaining
  17 jobs were resumed at 21:28 with `benchmarks/resume_runs.py`, which keeps saved records and never reruns them.
  Jobs that had been running when the session ended left nothing and restarted from scratch with the same inputs.
- **Completion.** 18 of 20 runs finished. Two failed on the contact-area check in `live_cavity.extract`, the same
  check that stopped seal-contractility-v1 runs, and both are kept:
  - spread-early-1313 at t = 23.0 (off by 1.1e-6 against a tolerance of 1e-7);
  - spread-early-1314 at t = 24.0 (off by 5.6e-3).

  Every finished run carries the cavity-on-the-surface flag, as the sealed comparison runs did, so no run is clean.
- **Verification.** The independent verifier (`reviews/2026-12-11-claude-outer-thinning-verify.py`, written before
  outcomes) matches `summary.json`.
- **Forecasts.** 11 of 13 items scored; 8 of 11 on the forecast side; Brier 0.112.
  - **Unscored.** T11 and T13 are unscored under the registered failure rule, because the two failed spread runs
    could have changed them.
  - **Misses.**
    - T9: I gave 0.50 that the seal without the nudge would keep nearly as many inner cells. It kept almost none.
    - T10: I gave 0.55 that spreading would give more water. It did in 1 of 3 finished runs, by 0.5 pL.
    - T12: I gave 0.50 to a deeper cavity with contractility. The cavity is central.

Couplings on: moving cells, cavity as a pocket body, shell envelope, ligand compartment, fates and pump capacity.
Early clock. Every arm is the sealed-outer-layer-v1 seal arm (radial divisions, unequal inheritance, embryo surface
sign k = 0.725), with the changes below.

## Result

**No arm gives a one-sided inner mass (T2–T6 false).** The main finding is about the seal itself: **it keeps inner
cells only through its centre nudge.**

Inner cells per history (1311–1315), at t = 9.125 (32 cells), 18.625 (64 cells) and the end, with cavity water at the
end:

| arm | nudge | outer faces | inner, 32 cells | 64 cells | end | water at end, pL | depth at end |
|---|---|---|---|---|---|---|---|
| seal comparison (sealed-outer-layer-v1) | yes | ×1 | 9, 11, 12, 8, 10 | 22, 22, 25, 18, 18 | 22, 22, 25, 18, 18 | 234–360 | 0.035–0.112 |
| spread | yes | ×0.6 | 9, 11, 12, 8, 10 | 22, 22, 24, 18, 18 | 22, 22, –, –, 18 | 297–353 | 0.062–0.095 |
| free | no | ×1 | 9, 11, 12, 8, 10 | 5, 4, 5, 3, 4 | 1, 0, 0, 0, 2 | 691–694 | 0.020–0.026 |
| spread_free | no | ×0.6 | 9, 11, 12, 8, 10 | 5, 4, 5, 2, 4 | 1, 0, 0, 0, 2 | 691–694 | 0.020–0.026 |
| spread_free_c | no | ×0.6, plus contractility m = 1 | 9, 11, 12, 8, 10 | 5, 4, 5, 2, 5 | 1, 0, 0, 0, 2 | 691–694 | 0.020–0.026 |

(– failed run)

- **With the nudge, outer spreading changes nothing.**
  - The finished spread runs end like the comparison: 22, 22 and 18 inner cells, every one lining the cavity.
  - The cavity is near the centre, and the inner cells' share of its faces is 0.33–0.44, against 0.33–0.51 in the
    comparison.
- **Without the nudge, the seal keeps almost nothing.**
  - Inner cells fall from 8–12 at 32 cells to 0–2 at the end.
  - The cavity grows to 691–694 pL, the size it reaches with no seal at all, and ends central (depth 0.02).
  - Outer spreading and inner contractility make no difference. spread_free differs from free by at most one cell
    at any mark, and contractility by at most one more.
- **The seal's other rule does not stop exposure.** The seal also rejects any relaxation step that would give a
  sealed cell a surface face. In the no-nudge arms it rejected 976–2,250 candidate steps per run. Even so:
  - a sealed cell was exposed at 195–200 steps per run, nearly every step after sealing;
  - up to 16–25 sealed cells were exposed at once.

  The exposure comes from moves the seal cannot veto: the cavity's growth and the envelope's expansion. Before, the
  nudge undid it.
- **Fates are unchanged.** In every finished run, the number of NANOG-high cells at the end matches the comparison
  run of the same history (32, 32, 37, 32, 32).

**Post hoc** (`reviews/2026-12-12-claude-outer-thinning-posthoc.py`, written after the outcomes):

- **Without the nudge, the seal is the same as no seal.**
  - The no-nudge arms lose half their peak inner count by t = 13.6–16.9, when the cavity holds 115–206 pL.
  - The same chassis with no seal at all (oriented-division-v1 radial_polar-early) does so by t = 14.9–19.4, at
    150–275 pL.
  - Both end with 0–2 inner cells and 694 pL.
- **With the nudge, the count grows.** It rises from 8–12 at 32 cells to 18–25 at 64 cells and holds there. The
  inner cells divide while the nudge keeps them inside.
- **Heavy nudging goes with the failures.** The two failed spread runs had made 644 and 966 nudges by t = 23–24. The
  finished spread runs made 237–315 in the whole run, and the comparison 216–608. The contact-area check fails where
  nudging is heaviest, as it did in seal-contractility-v1.

## What this means

1. **The sealed results came from moving cells by hand.**
   - The 18–25 inner cells kept in sealed-outer-layer-v1, seal-contractility-v1 and guided-division-v1's seal arm
     were held by the nudge. The nudge moves any exposed sealed cell 3% towards the embryo centre, up to 30 times
     per step. The seal's energy rule did not hold them.
   - The nudge also explains why they line the cavity: it pushes them towards the centre, which is where the cavity
     is.
   - "Retention is solved by imposed rules" (sealed-outer-layer-v1) should read: retention is solved only by an
     imposed displacement.
2. **The model has no mechanism that keeps inner cells inside against an early cavity.** Tension rules have not
   (inner-cluster-v1, seal-contractility-v1), the seal's energy rule has not (this study), and outer spreading has
   not.
3. **The study's premise is gone.** It asked whether outer cells could take over the lining once the nudge stopped
   holding the inner cells there. Without the nudge there are no inner cells left to line anything. With it, outer
   spreading cannot displace them.
4. **What a real fix needs.** Retention needs something physical that the cavity's growth cannot override. Options:
   - an inner mass attached to the outer layer (polar TE) on one side;
   - a cavity that opens and grows away from the inner cells, which the TE/ICM layer's stage 2 (TE pumping and
     sealed TE–TE junctions) would test;
   - a slower cavity. On the late clock, inner cells survive to 64 cells.
5. **Nothing is ported into the model.**

## Limits

- **Two failures.** Only 3 of 5 spread runs finished. Both failures are the contact-area check under heavy nudging.
- **No run is clean.** Every finished run has the cavity-on-the-surface flag, as in the comparison.
- **Early clock only.** Spreading was tested at one value, f = 0.6, and contractility at one, m = 1.
- **Not blind.** The design followed the last three studies, and the comparison runs were known.
