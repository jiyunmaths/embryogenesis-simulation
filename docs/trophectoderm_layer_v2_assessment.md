# Trophectoderm/ICM layer, stage 1: assessment (trophectoderm-layer-v2)

Registered 12 December 2026 at 00:53, before any outcome; run 00:54–01:58 on 4 GPU workers; scored the same night.
It replaces trophectoderm-layer-v1, withdrawn before any run (`output/benchmarks/trophectoderm-layer-v1/WITHDRAWN.md`).

- **Completion.** 30 of 30 runs finished, all clean and aligned.
- **Passivity at full scale.** The layer-only arms reproduce the archived chassis runs exactly: inner flags and labels
  at every mark, in all ten histories. The switch is a pure read-out unless an FGF4 rule is on.
- **Verification.** The independent verifier (`reviews/2026-12-12-claude-trophectoderm-layer-v2-verify.py`, written
  before outcomes) matches `summary.json`. It recomputes every position change with its own code.
- **Forecasts.** All 11 scored; 7 of 11 on the forecast side; Brier 0.161. The misses:
  - M1: I gave 0.40 that all 30 runs would be clean; they were.
  - M4: I gave 0.55 that cells moving outward would convert; 1 of 19 did.
  - M6 and M8: I expected the ICM-only FGF4 rule to leave some PrE. It left none, so the location test could not
    separate the arms.

Couplings on: moving cells, cavity as a pocket body, shell envelope, ligand compartment, fates and the reference
commitment memory.

## Result

### 1. Shape → identity: the switch reads position, about 3–4 units late

On the radial chassis (inner cells per history 1311–1315):

| mark | inner cells | of them ICM-class | outer cells TE-class |
|---|---|---|---|
| 32 cells (t = 9.125) | 9, 11, 12, 8, 10 | 2, 3, 1, 3, 2 | 15/23, 12/21, 11/20, 15/24, 12/22 |
| 44 cells (t = 12.125) | 14, 14, 12, 14, 13 | 12, 12, 11, 14, 11 | 26/30, 26/30, 26/32, 23/30, 27/31 |
| 64 cells (t = 18.625) | 21, 21, 22, 20, 19 | all | 42/43, 43/43, 39/42, 44/44, 45/45 |

- **A lag at 32 cells (M3).** The inner cells are born at 16→32 (t = 7.5–9.0) from mothers in the TE state, so few
  are ICM yet.
- **The pattern by 64 cells (M2).** At least 90% of inner cells are ICM and at least 90% of outer cells TE.
- **Timing, post hoc.** 90% of inner cells are ICM by t = 11.6–12.8, 3–4 units after their birth. In the embryo, inner
  cells already show SOX2 at the 16-cell stage, so the model's ICM identity appears about one stage late.

### 2. Identity follows position inward, not outward

- **Moving outward, cells keep their ICM identity.** After t = 9.125, 19 cells moved outward in the reference arm and
  70–80 in each radial arm. None was already TE. Within 6 units, 1 of 19 converted on the reference chassis and none
  of the 70–80 on the radial.
- **The cause, post hoc.**
  - At the end, 7–14 outer cells per radial run are still ICM-class.
  - Their polarity has a median of 0.06–0.18 and a maximum of 0.69–0.83, and their YAP a median of 0.04–0.12.
  - The model's polarity law drives polarity by the square of the exposed share of a cell's surface (half-drive at
    8%). A cell pushed out with only a small exposed patch therefore hardly polarises, and the switch never sees the
    change.
- **These are the cells the growing cavity pushes out of the inner mass.** By the end, the radial runs keep only 2–5
  inner cells. Their former ICM cells sit on the surface, still ICM.
- **Moving inward is the easy direction.** Of 12 inward moves in rad_layer, 10 were already ICM, and the other 2
  converted within 0.6–2.5 units.

### 3. Identity → signalling: FGF4 from the ICM alone makes no primitive endoderm

| arm | GATA6-high cells at any step, per history | matched factor (mean) |
|---|---|---|
| ref_layer | up to 32, 32, 25, 32, 32 | – |
| ref_icm | 0 in every history | – |
| ref_matched | 0 in every history | 0.24–0.26 |
| rad_layer | up to 32 in every history | – |
| rad_icm | 0 in every history | – |
| rad_matched | 0 in every history | 0.42–0.44 |

- **No PrE at all (M8 false).** When TE cells stop secreting, no cell ever becomes GATA6-high, on either chassis. Every
  cell with a label is NANOG-high.
- **The amount alone does the same (M5, M7, M11 true).** Spreading the same reduced total over every cell also gives
  no GATA6-high cell.
- **On the reference chassis** the ICM is tiny, so the total falls to about a quarter. **On the radial chassis** it
  falls to about 0.43 of normal.
- **Location could not be tested (M6 false).** Both arms sit below the level at which the network makes any PrE, so
  their identities are the same through 64 cells.
- **With every cell secreting, the ICM is mixed (M9).** At 64 cells the radial ICM holds 9–10 NANOG-high and 9–14
  GATA6-high cells.
- **The cavity barely responds (M10).** Without PrE, cavity water at the end stays within 10% on the reference
  chassis.

## What this means

1. **Shape → identity now exists in the model.** A Hippo–YAP switch driven only by the model's own positions gives TE
   outside and ICM inside by 64 cells, about one stage later than the embryo. It is a read-out for now; nothing yet
   feeds back.
2. **The switch exposes the retention problem.** The cavity pushes inner cells onto the surface without making them
   outer in any polar sense, so they stay ICM. That is the same loss of the inner mass that outer-thinning-v1 found,
   now visible as ICM cells on the outside.
3. **The identity network's primitive endoderm depends on FGF4 from all cells, future TE included.**
   - In the embryo, FGF4 comes from the epiblast and is enough for PrE.
   - In the frozen reference, the EPI/PrE split uses a whole-embryo FGF4 pool. Cutting it to 25–45% of the normal
     secretion removes PrE completely.
   - So the reference's identity calibration and the embryo's FGF4 source disagree. Making FGF4 an ICM signal needs
     the network's FGF4 response recalibrated. That is stage 3 and your decision.
4. **The location question is still open.** Whether FGF4 made inside the ICM acts differently from FGF4 made
   everywhere needs a test at a total that still makes PrE, for example the ICM source scaled up to the normal total.

## Limits

- **Constants.** The switch constants are model choices, and the layer has no permanent commitment.
- **Chassis.** The radial chassis imposes its division axis.
- **One-sided matching.** The matched rule equals the ICM-only total at the start of each step, not through it.
- **Labels only.** The FGF4 results are about labels. Ligand levels were not saved.
- **Not blind.** The chassis outcomes and v1's forecasts were known.
