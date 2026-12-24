# Does an inner mass survive a cavity that opens at 32 cells? Assessment (early-clock-division-v1)

Registered 13 December 2026 08:42:54 EST; run 08:43–15:25 on 3 GPU workers. All 25 runs finished with no solver
flag, a closed water ledger and complete records. The 35 pinned files are unchanged. The independent verifier
(`reviews/2026-12-13-claude-early-clock-division-verify.py`) matches the runner's summary.

- Protocol: `docs/early_clock_division_protocol.md`.
- Runner: `benchmarks/early_clock_division.py`.

## Result

With the cavity opening at 32 cells, the fill rate decides whether an inner mass survives. One more division round
does not decide it, and neither does making inner cells during the 32→64 round.

- **Full pump:** no mass survives in any arm (0–3 inner cells at the end, 694 pL).
- **Half pump:** 13–20 inner cells at the end (347 pL), in a one-sided cap beside an off-centre cavity, with both
  fates present among the ICM-class cells.

Nine of the 13 forecasts came true; 10 were on the forecast side. Brier score 0.184.

## Inner cells in each arm

Inner cells (no face on the embryo's outside surface; a cell facing only the cavity counts as inner) in histories
1311–1315. Every arm has 9, 11, 12, 8, 10 at 32 cells, before the pump
starts.

| arm | first 64-cell step | first 128-cell step | end |
|---|---|---|---|
| `early` (64 cells, full pump) | 8, 6, 4, 7, 5 at 199 pL | — | 1, 0, 0, 0, 0 at 694 pL |
| `early128` (full pump) | 8, 6, 4, 7, 5 at 199 pL | 4, 4, 0, 0, 1 at 420 pL | 3, 2, 0, 0, 1 at 694 pL |
| `r5_128` (full pump, radial 32→64) | 12, 13, 10, 14, 10 at 199 pL | 5, 3, 1, 1, 1 at 420 pL | 1, 1, 0, 1, 0 at 694 pL |
| `half128` (half pump) | 12, 17, 13, 14, 10 at 99 pL | 21, 26, 20, 23, 15 at 210 pL | 18, 20, 16, 20, 13 at 347 pL |
| `r5_half128` (half pump, radial 32→64) | 19, 16, 15, 14, 15 at 99 pL | 20, 17, 22, 25, 22 at 210 pL | 12, 17, 21, 23, 18 at 347 pL |

## What each arm showed

**One more division round does not rescue the full pump.** The inner cells are mostly gone before the extra cells
arrive: 1–7 remain at 292 pL and 0–4 at the first 128-cell step. On the late clock the extra round kept 16–24 inner
cells; that relief does not carry over.

**Half the pump keeps a mass.** The inner count rises to 15–26 at the first 128-cell step and is 16–26 at 270 pL.

| history | `half128` at 270 pL | late clock `grow128` at 270 pL | ratio |
|---|---|---|---|
| 1311 | 20 | 31 | 0.65 |
| 1312 | 26 | 34 | 0.76 |
| 1313 | 23 | 30 | 0.77 |
| 1314 | 23 | 27 | 0.85 |
| 1315 | 16 | 28 | 0.57 |

Both runs have 128 cells at this volume. The early clock keeps about three quarters of what the late clock keeps:
opening the cavity before the mass is built costs something beyond the volume, but less than half.

**The half-pump mass is still shrinking at the end.** From 270 to 347 pL `half128` goes from 20, 26, 23, 23, 16 to
18, 20, 16, 20, 13. That is about 5 cells per 100 pL, the late clock's rate above 270 pL.

**A radial 32→64 round makes inner cells that are not kept.**

- Full pump: it adds 4–7 inner cells at the first 64-cell step, and all but 0–1 of the gain is gone by the first
  128-cell step.
- Half pump: it changes the count at the first 64-cell step by +7, −1, +2, 0 and +5, and the end counts are no
  higher (mean 18.2 against 17.4).

**Fates.** No lineage carries a different end label in `early128` from `early` (0 of 64 in all five histories).

## The half-pump embryo

All readings at the end (t = 34.5, 347 pL).

| reading | `half128` | `r5_half128` |
|---|---|---|
| inner cells | 18, 20, 16, 20, 13 | 12, 17, 21, 23, 18 |
| ICM-class cells | 24, 28, 24, 23, 19 | 23, 21, 24, 27, 21 |
| of these, with a face on the outside | 6, 8, 8, 3, 6 | 11, 4, 3, 4, 3 |
| side cosine (−1 = opposite the cavity) | −0.98 to −1.00 | −0.99 to −1.00 |
| NANOG-high / GATA6-high among ICM-class | 8/16, 7/21, 16/8, 8/15, 13/6 | 9/14, 4/17, 18/6, 9/18, 12/9 |

Every inner cell is ICM-class. The ICM-class cells with a face on the outside barely reach it: together they make up
under 1% of the embryo's outside surface. (Corrected on 13 December, evening: an earlier version of this note called
these cells "lining the cavity". The inner flag is about the embryo's outside surface, not the cavity.)

## Forecasts

| item | claim | P | outcome |
|---|---|---|---|
| D1 | all 25 runs clean | .65 | true |
| D2 | `early` replays the archived chassis | .88 | true (5 of 5) |
| D3 | `early128` ≥ 8 inner at its first 128-cell step in ≥4/5 | .40 | false (4, 4, 0, 0, 1) |
| D4 | `early128` ends with ≥ 8 inner in ≥4/5 | .12 | false (3, 2, 0, 0, 1) |
| D5 | `half128` ends with ≥ 12 inner in ≥4/5 | .55 | true (18, 20, 16, 20, 13) |
| D6 | `half128` fewer than the late clock at 270 pL in ≥4/5 | .85 | true (5 of 5) |
| D7 | `half128` at least half the late clock at 270 pL in ≥4/5 | .50 | true (5 of 5) |
| D8 | `r5_128` ≥ 5 more inner than `early128` at the first 128-cell step in ≥4/5 | .70 | false (+1, −1, +1, +1, 0) |
| D9 | `r5_128` ends with ≥ 8 inner in ≥4/5 | .35 | false (1, 1, 0, 1, 0) |
| D10 | `r5_half128` ends with ≥ 16 inner in ≥4/5 | .55 | true (12, 17, 21, 23, 18) |
| D11 | `r5_half128` ends with ≥ 16 ICM-class cells on one side in ≥4/5 | .45 | true (5 of 5) |
| D12 | `r5_half128` ends with ≥ 2 NANOG-high and ≥ 2 GATA6-high ICM-class cells in ≥4/5 | .40 | true (5 of 5) |
| D13 | `early128`: ≤ 2 changed lineage labels against `early` in ≥4/5 | .65 | true (0 in all) |

My largest miss was D8: I expected inner cells made during the 32→64 round to last to 128 cells under the full
pump.

## Reading against the interpretation fixed in advance

- **D3 fails.** At the full pump's volume for 128 cells the early clock keeps no mass, so the first reading (loss
  only from overshoot past the embryo's range) does not apply.
- **D5, D6 and D7 hold.** This falls between two of the fixed readings. The late-clock volume law does not carry
  over whole (D6 holds), and the cost of opening early is under half (D7 holds).
- **D8 fails and D10 holds.** The fixed reading "making inner cells during the 32→64 round is enough" needed D8, so
  it does not apply. D10 holds because of the half pump.
- **D11 and D12 hold.** The half-pump chassis has a one-sided ICM-class mass with both fates.
- **D13 holds.** Continued division beside the cavity does not move fates.

## Post hoc readings

None of these was registered. The script is
`reviews/2026-12-13-claude-early-clock-division-posthoc.py`.

- **The plain half-pump arm meets the same marks as the radial one.** `half128` ends with at least 16 inner cells in
  four of five histories, at least 19 ICM-class cells on one side in all five, and both fates in all five. The
  radial 32→64 round is not needed.
- **The cavity is off-centre in the half-pump arms.** Its wall is 14–16 µm on the mass side and 3–4 µm on the
  opposite side. Its centre sits at 0.09–0.12 of the embryo radius from the embryo's centre. Under the full pump
  the two walls are 6–9 µm and 4–6 µm and the offset is 0.00–0.04.
- **The mass is a thin cap, not a ball.** A model cell at 128 cells is about 16 µm across, so a 14–16 µm wall holds
  the outer layer and a flattened inner layer.
- **Fates against outside contact.** Pooled over five histories, GATA6-high cells are 64% of the ICM-class cells
  with no outside face and 32% of those with an outside face in `half128`; in `r5_half128` they are 55% and 56%.
  The records do not say which cells face the cavity, so whether GATA6-high cells line it (as in the embryo) is not
  read here. (Corrected on 13 December, evening: an earlier version read this as "lining the cavity".)
- **The fill rate barely touches fates.** Between `half128` and `early128`, end labels differ in 2 of 128 cells in
  history 1313 and in none in the other four. The radial 32→64 round changes none.
- **Rejected steps.** The solver retried up to 1,621 steps in the full-pump runs of histories 1311 and 1312, the
  same runs that carry the surface flag (a cavity body touching the embryo surface). The archived 64-cell runs of
  those histories carried the flag too. The half-pump runs retried 0–459 steps and none carries the flag.

## Coupling between the objectives

- **Shape → shape.** The fill rate sets whether a mass and an off-centre cavity exist at all.
- **Shape → identity.** The TE/ICM class follows position, so the half pump leaves 19–28 ICM-class cells and the
  full pump 0–4. NANOG/GATA6 labels do not respond: 0–2 cells change between pump rates.
- **Identity → shape.** Not tested here; the layer runs passively.

## Limits

- **Step size.** These runs use step 0.125. Codex's early-clock-lineage-v1 ran the half-pump arm at step 0.0625 in
  histories 1313 and 1314 and found fewer inner cells (14 against 20 and 20 against 23 at the first 128-cell step).
  The counts here are upper estimates.
- **The half pump is under my estimate of the embryo's fill.** It gives 99 pL at 64 cells, against an estimated
  150–270 pL. The full pump gives 199 pL and keeps nothing. Either the model loses inner cells too easily, or the
  estimate is too high.
- **The run stops at 347 pL with the mass still shrinking.** Codex's longer runs give 10–18 inner cells at 450 pL.
- **The radial 32→64 round is an upper bound**, not the embryo's rule.
- **Disclosure.** I read Codex's early-clock-lineage-v1 results at 12:20 on 13 December, after registering at 08:42
  and while these runs were in progress. The forecasts were already fixed. Its coarse-step runs are the same
  configuration as `early128` and `half128` in histories 1313 and 1314, and the counts agree (0 and 0; 20 and 23 at
  the first 128-cell step).

## What it means for the project

- The plain half-pump arm (`half128`) is the first chassis here with a cavity opening at 32 cells, a one-sided
  ICM-class mass, an off-centre cavity and both fates. It is the candidate chassis for ICM-only identity scoring.
- It is not yet a blastocyst: the mass is one cell thick, it is still shrinking, and the fill is slower than my
  estimate of the embryo's.
- The open question is what the embryo's fill rate really is between 32 and 128 cells. The answer decides whether
  the half pump is realistic or whether a retention mechanism is missing.

## Added later on 13 December: the fill rate

A desk check after this assessment (`reviews/2026-12-13-claude-embryo-fill-rate-desk-check.md`) answers the open
question. Ryan et al. 2019 measured 143–245 pL at the 64-cell stage and 335–525 pL twelve hours later. The full pump
gives 199 and 420 pL; the half pump gives 99 and 210 pL. So the full pump is the embryo's fill rate, `half128` is a
control and not the candidate chassis, and a retention mechanism is missing. The "150–270 pL" estimate under Limits
is superseded by the measured range.
