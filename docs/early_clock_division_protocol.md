# Does an inner mass survive a cavity that opens at 32 cells while the embryo keeps dividing? (early-clock-division-v1)

Drafted on 13 December 2026 after the desk check of embryo cavity volume against cell number
(`reviews/2026-12-13-claude-cavity-volume-desk-check.md`) and the user's go-ahead. It was registered before any run,
and the registration time is in `registration.json`.

- Runner: `benchmarks/early_clock_division.py`.
- Tests: `tests/test_early_clock_division_study.py`.
- Verifier: `reviews/2026-12-13-claude-early-clock-division-verify.py`.

## Question

inner-retention-volume-v1 found that inner cells are lost as the cavity grows, by volume and not by time or fill
rate, and that 128 cells keep far more than 64 at the same volume. That study used the late clock only: the pump
starts at 64 cells, after the inner mass is complete. In the embryo the cavity starts at about 32 cells and the
embryo keeps dividing while it grows. On that clock the model has so far been run only to 64 cells, where it loses
every inner cell.

This study runs the early clock with division continuing to 128 cells and asks:

1. Does one more round (64→128) keep an inner mass beside a cavity that opened at 32 cells?
2. Does the volume law from the late clock carry over, or does opening the cavity before the inner mass is built
   cost more than the volume alone?
3. Does a slower fill help? Does making inner cells during the 32→64 round, beside the growing cavity, help?

## What was known before drafting

All of this is post hoc reading of archived runs.

**The embryo** (desk check). The cavity starts at about 32 cells. At about 64 cells it is at least half the embryo's
volume, which is 150–270 pL in model units. At 100–130 cells it may be near 450 pL; that figure is weakly supported.

**The radial chassis on the early clock, 64 cells** (trophectoderm-pump-seal-v1 `pos` early, the `early` arm here;
five histories; read on 13 December before drafting):

| time | cells | cavity (pL) | inner cells | ICM-class cells |
|---|---|---|---|---|
| 9.125 | 32 | 0 | 8–12 | 1–4 |
| 12.125 | 44 | 74 | 8–12 | 11–16 |
| 16 | 60 | 181 | 4–8 | 12–17 |
| 18.625 | 64 | 254 | 3–7 | 8–13 |
| 25 | 64 | 431 | 0–2 | 4–7 |
| 34.5 | 64 | 694 | 0–1 | 0–1 |

At 64 cells and about 254 pL it has 3–7 inner cells. The late clock has 9–13 at 270 pL. The inner mass at 32 cells
(8–12) never doubles: the 32→64 round runs beside a growing cavity.

**The late clock at 128 cells** (inner-retention-volume-v1 `grow128`). With the extra round the embryo passes 64
cells at about t = 16.6 and reaches 128 cells at about t = 24.6. Inner cells: 31–36 at 150 pL, 27–34 at 270 pL,
20–26 at 400 pL, 16–24 at the end (448 pL).

**Volumes expected here.** The pump fills about 27.7 pL per unit from t ≈ 9.3. With the full pump that is about
200 pL at 64 cells, 425 pL at the first 128-cell step and 694 pL at the end. At half the pump it is about 100, 212
and 347 pL. The full pump follows the embryo's rough volumes up to 128 cells and overshoots after; the half pump is
at or just under the low end.

No run of this chassis on the early clock with 128 cells existed when the forecasts were written.

**A concurrent study.** At 08:21 on 13 December, after this runner was written and before this study was registered,
Codex registered early-clock-lineage-v1. It imports this runner and runs `early128` and `half128` (as `full` and
`half`) in histories 1313 and 1314 at steps 0.125 and 0.0625, to t = 27 and t = 44, and counts covered lineages at
matched volumes. Its coarse-step runs are the first part of four runs here. I did not open its outputs or progress
files before registering, and the forecasts were written before it started. Because it pins this runner, the runner
was not changed after 08:21.

## Design

**Chassis.** Radial divisions for 8→16 and 16→32, unequal polarity inheritance, embryo sign k = 0.725, with stage 1's
TE/ICM layer running passively. Early clock: the pump comes on at t = 9.125 (32 cells). Histories 1311–1315, end at
t = 34.5, step 0.125, GPU energy gradient.

| arm | cells | pump | radial rounds |
|---|---|---|---|
| `early` | 64 | full | 8→16, 16→32 (the chassis, run again) |
| `early128` | 128 | full | 8→16, 16→32 |
| `half128` | 128 | half | 8→16, 16→32 |
| `r5_128` | 128 | full | 8→16, 16→32, 32→64 |
| `r5_half128` | 128 | half | 8→16, 16→32, 32→64 |

That is 25 runs.

- **128 cells** is the model's `extra_division_rounds = 1`, as in `grow128`.
- **Half pump** is inner-retention-volume-v1's capacity factor 0.5 (its class is imported unchanged).
- **Radial 32→64 round** (`r5`: mothers with a five-digit address). The chassis hands the model's split routine a
  matrix biased towards the radius from the embryo's centre, for mothers of the 8→16 and 16→32 rounds. Here the
  same bias is also applied to mothers of the 32→64 round. This is an upper bound on inner cells made beside the cavity, not the embryo's
  rule: in the embryo most 32→64 divisions of outer cells are parallel to the surface.
- The 64→128 round uses the model's own axis in every arm.

## Records

inner-retention-volume-v1's records are kept: per step, each cell's address, class and inner flag; labels at the
marks; the history (cells, inner cells, cavity water); the cavity trace; per water step, cavity pressure, embryo
radius, outer-cell thickness and where the ICM-class cells are. Added: the rounds made radial and the pump start.

## Measurements

- **Inner cells.** Cells with no free surface.
- **ICM-class cells.** Stage 1's class (v > 0.4 and v > u), inner or exposed.
- **First 128-cell step.** The first saved step with 128 cells.
- **At equal volume.** A reading "at V pL" is taken at the first saved step whose cavity water is at least V.
- **Lineage share kept.** As in inner-retention-volume-v1, from the first step with at least 10 pL of water.
- **One side.** The cosine between the ICM-class cells' mean position and the cavity's, read at the last water step;
  −1 is opposite sides, and "on one side" means at most −0.5.
- **Lineage label change.** For `early128` against `early`: a six-digit lineage counts as changed if either daughter's
  end label differs from the 64-cell run's cell.
- **Replay.** `early` equals the archived oriented-division-v1 radial_polar-early run in addresses, labels and inner
  flags at the five marks, and in end water within 0.01 pL.

## Forecasts

"In ≥4/5" means in at least four of the five histories.

| item | claim | P |
|---|---|---|
| D1 | all 25 runs finish with a clean solver, a closed water ledger and complete records | .65 |
| D2 | `early` replays the archived chassis (all 5) | .88 |
| D3 | `early128` has at least 8 inner cells at its first 128-cell step in ≥4/5 | .40 |
| D4 | `early128` ends with at least 8 inner cells in ≥4/5 | .12 |
| D5 | `half128` ends with at least 12 inner cells in ≥4/5 | .55 |
| D6 | `half128` has fewer inner cells at 270 pL than the late clock's `grow128` at 270 pL, in ≥4/5 | .85 |
| D7 | `half128` has at least half the late clock's count at 270 pL, in ≥4/5 | .50 |
| D8 | `r5_128` has at least 5 more inner cells than `early128` at the first 128-cell step in ≥4/5 | .70 |
| D9 | `r5_128` ends with at least 8 inner cells in ≥4/5 | .35 |
| D10 | `r5_half128` ends with at least 16 inner cells in ≥4/5 | .55 |
| D11 | `r5_half128` ends with at least 16 ICM-class cells on one side of the cavity in ≥4/5 | .45 |
| D12 | `r5_half128` ends with at least 2 NANOG-high and 2 GATA6-high cells among its ICM-class cells in ≥4/5 | .40 |
| D13 | `early128`: at most 2 of the 64 lineages carry a different end label from `early`, in ≥4/5 | .65 |

**Not blind.** The `early` arm is a replay whose outcome I have read (D2 is a check, not a forecast). Every forecast
was set after reading the two archived sets above. None of the four 128-cell arms has been run on this clock.

**Undefined values.** An item is unscored if a run it needs did not finish. A missing reading counts against the
claim.

**The surface flag** (a cavity body touching the embryo surface) is reported per run and not scored. Two archived
`early` runs (1311, 1312) carry it.

## Reasoning

- **D1.** Cavities of 425–694 pL beside 128 cells on this chassis are new. The 64-cell early runs finished, two with
  the surface flag.
- **D3, D4.** At 64 cells the early clock has 3–7 inner cells. In `early128` the cell number doubles between t = 16.6
  and 24.6 while the volume doubles too, so the volume per cell stays near 3.2 pL. If the survivors stay in and
  divide, 8 is within reach at 425 pL. By 694 pL the late clock's 128-cell curve (about 5 lost per 100 pL above
  270 pL) leaves little.
- **D5–D7.** At half the pump the cavity is about 100 pL at 64 cells, where the late clock has lost almost nothing.
  The inner mass still has to double beside a cavity. The 64-cell early runs are well under the late clock at equal
  volume, so I expect the same here (D6), by an uncertain margin (D7).
- **D8–D10.** A radial 32→64 round can make up to 20 more inner cells. At the 8→16 and 16→32 rounds the realised
  number was well under the possible one, and the cavity is taking cover away at the same time.
- **D11, D12.** ICM-class cells stayed on one side in every late-clock arm. Whether 16 remain depends on D10. Labels
  among inner cells were mixed on the late clock.
- **D13.** Fates settle before the cavity opens and were inherited through the 64→128 round in division-128-v1, but
  the two arms' division schedules differ after 32 cells.

## Interpretation fixed in advance

- **D3 holds.** At the embryo's rough volume for 128 cells the early clock keeps a mass. If D4 fails, the loss after
  that is the overshoot past the embryo's range, and the remedy is what limits the fill (leak, pressure), not a
  retention mechanism.
- **D5 holds and D6 fails.** The late-clock volume law carries over to the early clock.
- **D6 holds and D7 fails.** Opening the cavity before the mass is built costs more than its volume: the order of
  events matters, and either inner cells must still be made beside the cavity or the cavity must start later.
- **D8 and D9 or D10 hold.** Making inner cells during the 32→64 round is enough. The arm that holds is the chassis
  for the fresh-zygote milestone and for ICM-only identity scoring.
- **D11 and D12 hold.** That chassis has a one-sided ICM with both fates, the layout the three objectives need.
- **D3, D5, D9 and D10 all fail.** Within these bounds no setting of rate, cell number or radial rounds keeps a mass
  when the cavity opens at 32 cells. A mechanism is missing (for example ICM cohesion, or attachment to the polar
  trophectoderm).
- **D13 fails.** Continued division beside the cavity moves fates, and identity must be scored on the 128-cell model.

## Rules

- **Registration and runs.** The study is registered before any outcome. Each run happens once. Failures are kept
  and none is rescued.
- **The build check** runs history 1316 at step 0.5, every arm, through summary and scoring.
  - It asserts only the mechanism's bookkeeping: the cell number, the pump factor, the fill ratio of the half-pump
    arms and which rounds were made radial.
  - It prints no outcome, and no inner-cell count was read from it.
- **The verifier** was written before outcomes and is pinned.
- **Pinned files:** this protocol, the runner, the verifier and the tests; inner-retention-volume-v1's runner; stage
  1's runner and the design; the chassis runners and every model file the runs import; the five archived
  radial_polar-early runs and the five archived `grow128` runs.
