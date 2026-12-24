# Polarity swap under the embryo's sign: assessment (polarity-sign-swap-v1)

Registered 11 December 2026 at 21:24, before any outcome. Run and scored the same day.

- **Interruption.** The first launch stopped when the session ended at about 21:27, before any record was saved (its
  log is empty). All 131 pins were checked unchanged, and the study was relaunched unchanged at 21:28 through its own
  run command, detached from the session. It finished at 23:00; runs took 143–312 s (median 208).
- **Completion.** 156 of 156 runs finished, all clean (no lens status, no cavity on the surface). In every record
  the intervention is as registered: assigned polarity, switch at the target birth, k = 0.725, and Codex's sisters
  and inward sister.
- **Verification.** The independent verifier (`reviews/2026-12-11-claude-polarity-sign-swap-verify.py`, written
  before outcomes) recomputes every count from the records and Codex's files and matches `summary.json`.
- **Forecasts.** All 8 items scored (no pair missing); 6 of 8 on the forecast side; Brier 0.126. The misses:
  - S5: I gave 0.60 that an outward sister made apolar would be pulled inside; none was.
  - S8: I gave 0.45 that inside descendants would fall by at least 10; they fell by 61.

Couplings: Codex's runner unchanged. Reference settings, step 0.03125, end t = 9.5 (32 cells), guided 8→16
cleavage with the patch rule at the archived strength, moving cells with the polarity law. The pump starts at t = 18,
after this window. Only positions are read.

## Result

**The swap effect reverses, and it is larger.** With the embryo's sign, apolar inward sisters enter in 64 of 78
pairs. Giving them their sister's full polarity keeps all but 5 out.

| arm | surface sign | inward lineages with an inside descendant (of 78) | outward lineages | inside descendants |
|---|---|---|---|---|
| Codex native (comparison) | reference | 41 | 0 | 44 |
| Codex swap (comparison) | reference | 61 | 0 | 66 |
| native_k | embryo | 64 | 0 | 67 |
| swap_k | embryo | 5 | 0 | 6 |

- **Per history** (native_k / swap_k): 1311 15/2 of 16; 1312 13/2 of 16; 1313 13/1 of 16; 1314 12/0 of 15;
  1315 11/0 of 15. swap_k is lower in all 5 histories (S7).
- **By guidance strength and birth time** (native_k / swap_k): strength 0.5 at 6.0, 13/0 of 20; 0.5 at 6.75, 18/3
  of 20; 1.0 at 6.0, 16/0 of 20; 1.0 at 6.75, 17/2 of 18.
- S2, S3 and S4 hold by wide margins (5 < 64; 64 > 41; 5 < 61). S8 holds: 6 inside descendants against 67.
- **Placement still gates (S5 false, S6 true).** No outward sister was inside at any snapshot after the birth, in
  either arm.
  - This includes swap_k, where the outward sister starts with her sister's low polarity and pays 1.58–1.73 per
    surface face against 1.15.
  - Within the 2.75–3.5 units between the birth and t = 9.5, a costlier surface does not bring an outward-placed
    cell inside.

**Post hoc** (`reviews/2026-12-11-claude-polarity-sign-swap-posthoc.py`, written after the outcomes):

- **Every pair is polar outside, near-apolar inside.**
  - In all 78 pairs the outward sister has polarity 1.00, and the inward one 0–0.30 (median 0.12).
  - This follows from Codex's selection (both exposed at birth, the less polar placed inward) and the patch rule.
  - So the swap is the largest change available: the inward sister goes from about 0.1 to 1.
- **The embryo's sign adds entries rather than replacing them.** Against Codex's native runs:
  - 37 pairs entered under both signs;
  - 27 only under the embryo's sign;
  - 4 only under the reference sign;
  - 10 under neither.
- **swap_k's five entries are led by placement.**
  - All five come from the later birth batch (6.75).
  - All five entered in all four conditions: both signs, both polarity assignments.
  - One entered a single step after the birth.
- **Native non-entries are not explained by polarity.**
  - 11 of the 14 native_k pairs that stayed out come from the earlier batch (6.0).
  - Five of the 14 inward sisters had polarity 0.
  - Entry was 60/72 below polarity 0.25, and 4/6 from 0.25 to 0.30.
- **Timing.**
  - In native_k, inward sisters first entered a median 1.78 units after the birth (range 0.03–3.44).
  - By batch, that is 2.53 units for the 6.0 births and 1.28 for the 6.75 births. Codex's swap runs show the same
    overall median, 1.78.
  - One native_k sister entered and left again before t = 9.5.

## What this means

1. **The model's surface-tension sign sets the direction of the polarity effect.**
   - Codex's result that polar inward sisters enter more (41 → 61) belongs to the reference rule, 1 + 0.15 p.
   - With the embryo's measured ratio, the effect reverses and grows. Apolar, inward-placed cells go inside; a
     polarised cell stays on the surface. That is the embryo's rule (Maître et al. 2016; Korotkevich et al. 2017),
     now shown for one targeted pair per run.
   - **Codex's sign-only pilot agrees.** It ran independently, as te-icm-sign-only-swap-v1, from 21:11 to 21:45, on
     10 of the pairs.
     - Reversing only the sign of the 15% contrast reversed the swap effect: 4 → 2 inward lineages, against 3 → 5 on
       the reference sign.
     - A flat tension gave no swap effect at all.
2. **In this model internalisation needs both cues.**
   - Inward placement without apolarity gives 5 of 78 entries.
   - Apolarity without inward placement gives none within the window.
   - In embryos the two coincide, because the daughter that inherits no apical domain is the one born inward. The
     swap separates them, and with the corrected sign each acts as a gate.
3. **Where the sign matters, and where it did not.**
   - Since polar-inheritance-v1, my shape studies have carried this corrected sign, together with unequal polarity
     inheritance. That covers oriented division (radial_polar arm), inner cluster, sealed outer layer,
     seal + contractility and outer thinning.
   - Guided-division-v1 did not carry it. It ran on the reference sign, as Codex's runs do.
   - In those studies the sign changed little:
     - under the model's own divisions it did not pull exposed apolar cells inside (polar-inheritance-v1: not at
       ratio 1.5, slightly at 2.17);
     - under radial division the count at 32 cells was the same with or without it (9–12 against 10–13;
       oriented-division-v1).
   - This fits the gate found here: the sign acts on a cell that placement has already started inward.
     - Radial division reaches the same count without the sign.
     - The model's own divisions start too few cells inward.
     - Codex's guided divisions leave both sisters exposed, with one placed inward, and there the sign decides.
   - The untested combination is partial guidance with the corrected sign. On the reference sign, halfway guidance
     gave only 3–5 inner cells at 32 cells (guided-division-v1).
4. **Nothing is ported into the model.** The corrected sign lives in the runner subclass, as a "felt" polarity
   handed to the move. The model files are pinned by the running outer-thinning study.

## Limits

- **Only the targeted pair is measured.** The sign applied to every cell from the birth on, but no other cell's
  position was recorded. Its effect on the total inner count at 32 cells in Codex's guided setup is unknown. Under
  radial division it made no difference (oriented-division-v1).
- **Short window.** The test runs from the birth (t = 6.0 or 6.75) to t = 9.5. The outward sister might enter later.
- **Polarity is not followed.** It keeps evolving under the polarity law after the birth, and the records do not
  follow it. How long the swapped values last is unknown.
- **One k.** k = 0.725 gives a ratio of 1.5 (Maître et al. 2016). It changes only the surface-face tension; junction
  tensions and polarity's other uses keep the reference rule.
- **One kind of pair.** All 78 pairs pair a fully polar outward sister with a nearly apolar inward one.
  Intermediate polarity differences were not tested.
- **No cavity.** On reference settings the pump starts at t = 18, so the cavity plays no part here.
- **Not blind.** Codex's reference-sign outcomes were known. I still missed one item in direction (S5) and one in
  size (S8).
