# Trophectoderm/ICM layer, stage 2: assessment (trophectoderm-pump-seal-v1)

Registered 12 December 2026 20:35 EST; run 20:37–22:40 on 5 GPU workers. All 50 runs finished. The independent
verifier (`reviews/2026-12-12-claude-trophectoderm-pump-seal-verify.py`) matches the runner's summary.

- Protocol: `docs/trophectoderm_pump_seal_protocol.md`.
- Runner: `benchmarks/trophectoderm_pump_seal.py`.

## Result

Keying the water pump and the junction seal on the TE class does not keep the inner cells or move the cavity. It
changes where and when the cavity opens, and with the TE pump the cavity ends 10–20% smaller. NANOG/GATA6 labels at
the end are identical to the control in every run.

11 of 13 forecasts fell on the forecast side; Brier score 0.117.

## What each key did

**The TE pump (early clock).** At pump onset 13–16 of the 32 cells are unresolved and 8–10 outer cells are not TE.
The two keys disagree on 33–67% of the pump weight.
- The first opening comes 0.06–0.09 units later in all five histories.
- The cavity ends at 611–694 pL against 694 pL.
- Inner cells at the end: 1, 0, 0, 0, 0, the same as the control.

**The TE pump (late clock).** Identity and position agree at onset (0–4 cells differ).
- The origin contact is the control's in 4 of 5 histories.
- The cavity ends at 360–400 pL against 448 pL. Late in the run ICM-class cells reach the surface and line the
  cavity; under the identity key their faces do not pump.
- Inner cells at the end are 1, 7, 5, 5, 7 against 4, 2, 4, 2, 5. At equal cavity volume (270 pL) they are 10, 12,
  10, 12, 13 against 9, 12, 11, 12, 13. The end-of-run gain is the smaller cavity, not better retention.

**The TE–TE seal (early clock).** It changed nothing: every recorded number equals the control's. The control's
first contact already has an unresolved cell in it, so it was never a TE–TE contact.

**The TE–TE seal (late clock).** It behaves exactly like the position seal, because TE and outer coincide.
- The cavity now starts at a contact with an ICM-class cell in 5 of 5 histories (control: 1 of 5).
- Inner cells are lost slightly sooner: at 150 pL there are 13, 15, 12, 15, 16 against 15, 18, 17, 15, 18.
- At the end: 1, 0, 4, 2, 8 against 4, 2, 4, 2, 5.

**Both together.** On each clock the combination equals the arm that had an effect there: the pump on the early
clock, pump plus seal on the late clock. At 270 pL on the late clock it has 10, 8, 9, 12, 10 inner cells against
9, 12, 11, 12, 13.

## Forecasts

| item | claim | P | outcome |
|---|---|---|---|
| M1 | all 50 runs finish with clean solver, closed ledger, complete records | .80 | true |
| M2 | both clocks' `pos` runs replay the archived chassis (all 10) | .80 | true |
| M3 | supply, `te_both`: origin includes an ICM-class cell in ≥4/5 | .85 | true (5/5) |
| M4 | early, `te_both`: origin includes an ICM-class cell in ≥3/5 | .20 | false (0/5) |
| M5 | early: `te_seal` and `pos_seal` share the origin contact in ≥3/5 | .55 | **false (0/5)** |
| M6 | supply, `te_pump`: same origin as `pos` and identical end labels in ≥4/5 | .75 | true (4/5) |
| M7 | early, `te_pump`: first opening ≥0.02 units later in ≥4/5 | .80 | true (5/5) |
| M8 | supply, `te_both`: first body promoted deeper than in `pos` in ≥4/5 | .30 | false (2/5) |
| M9 | some stage-2 arm keeps ≥8 inner cells at the end in ≥4/5 | .07 | false |
| M10 | supply, `te_both`: ≥3 more inner cells than `pos` at 270 pL in ≥4/5 | .15 | false (0/5) |
| M11 | supply: every stage-2 arm has end labels identical to `pos` in ≥4/5 | .55 | true (5/5 in every arm) |
| M12 | early, `te_both`: an end label differs from `pos` in ≥3/5 | .30 | false (0/5) |
| M13 | every stage-2 arm ends within 1% of `pos`'s water in ≥4/5 | .75 | **false** |

**The two misses.**
- **M5.** I expected the early TE–TE seal to move the origin to an inner contact in about half the histories. It
  moved nothing, because the control's lowest-threshold contact was never TE–TE.
- **M13.** I expected the pump-capacity limit to fix the growth rate whatever the key. With the TE pump the drive
  falls below the limit: the cavity ends 0–12% smaller on the early clock and 11–20% smaller on the late clock.

## Other observations

- **The surface flag.** A cavity body touched the embryo surface at some step in 13 early-clock runs, including the
  two control runs where the archived chassis already did. It is reported and was not scored.
- **Labels.** One cell differed from the control at 64 cells in history 1313 on the early clock (TE pump, both, and
  position seal). No label differed at the end in any of the 40 stage-2 runs.
- **Warnings.** The log has 4 divide-by-zero warnings from the pressure of a body with no water and 1 solver
  warning. Every run passed its checks.

## Post hoc: the ICM-class cells stay together on one side

This was read after the outcomes, from the control runs, and was not a registered measure.

On the late clock the "inner" count falls to 2–5 by the end, but the ICM class tells a different story:

| time | ICM-class cells | of them with no free surface | exposed | ICM share of the cavity lining | side cosine |
|---|---|---|---|---|---|
| 28.125 | 17–21 | 9–13 | 5–10 | 46–50% | −0.98 to −1.0 |
| 34.5 | 11–16 | 2–5 | 7–14 | 26–41% | −0.97 to −1.0 |

- Every ICM-class cell lines the cavity at the end (all but one at t = 28.125), and they sit together on the side
  opposite the cavity's centre.
- The exposed ones are barely polarised (median polarity 0.06–0.18 against 1.0 for TE cells), so their free surface
  is small.
- "Inner" means no free surface at all. On the late clock the loss is therefore more a lost outer cover than a
  scattered inner mass.
- On the early clock it is a real loss: 0–1 ICM-class cells remain at the end.

## What it means

- Stage 2 as designed is closed: identity keys on the pump and the seal do not give a retained, one-sided ICM.
- Identity keying only differs from position keying where identity lags position: at the early onset, and late on
  when ICM-class cells reach the surface.
- A cavity that starts beside the ICM does not protect it.
- Retention has to be compared at equal cavity volume. Without that, the TE pump would have looked like a gain.
- The next question is what removes the outer cover over the ICM as the cavity grows. inner-retention-volume-v1
  records the ICM-class cells' exposure to answer that.
