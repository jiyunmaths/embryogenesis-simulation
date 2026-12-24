# Does an inner mass survive the embryo's fill rate when apolar cells are engulfed and ICM-class cells cannot repolarise? Assessment (engulfment-threshold-v1)

Registered 13 December 2026 17:39:09 EST; run from 17:39 on four GPU workers and **stopped at 22:43 at the user's
instruction, with 12 of 25 runs finished.** The 31 pinned files are unchanged. The independent verifier
(`reviews/2026-12-13-claude-engulfment-threshold-verify.py`) matches the runner's summary.

- Protocol: `docs/engulfment_threshold_protocol.md`.
- Runner: `benchmarks/engulfment_threshold.py`.
- Disclosures: `output/benchmarks/engulfment-threshold-v1/DISCLOSURE.md` on the project data drive.

## Result

**Neither stronger apolar surface tension nor the polarity lock, nor both together, keeps an inner mass at the
embryo's fill rate.** The two complete arms end with 0–3 inner cells, against a target of 16 at 128 cells.

- **Stronger tension alone (`k15`, k = 1.5):** 0–6 inner cells at 128 cells, 0–3 at the end.
- **Tension with the lock (`lock_k15`):** 0–5 inner cells at 128 cells, 0–1 at the end. The lock does what it was
  built to do: 48–59 cells keep the ICM class, on one side of the cavity, with both fates. All but one of them have
  a face on the outside of the embryo.
- **The weaker arms were not completed.** Codex's replays of those arms in history 1313 give 0 inner cells at 128
  cells in each.

The study is incomplete. Eleven items can be scored; four came true and seven were on the forecast side. Brier
score 0.204 on those eleven.

## Why it was stopped

Codex replayed five of this study's 25 arm-history pairs to t = 27 while the study was running, and its `lock_k15`
replay of history 1313 agrees with this study's run at every step. Those replays already decided most of the
remaining items (table in `DISCLOSURE.md`, 22:45). The user judged further run time not worth it.

| arm | finished | missing |
|---|---|---|
| `k15` | 1311–1315 | none |
| `lock_k15` | 1311–1315 | none |
| `k10` | 1311, 1312 | 1313–1315 (in progress when stopped, lost) |
| `lock_k10` | none | 1311 (in progress, lost), 1312–1315 (not started) |
| `lock` | none | 1311–1315 (not started) |

No finished run has a solver flag, an open water ledger or an incomplete record.

## Inner cells

Inner means no face on the embryo's outside surface; a cell facing only the cavity counts as inner. Histories
1311–1315 in order.

| | 32 cells | first 64 cells (199 pL) | first 128 cells (421 pL) | end (694 pL) |
|---|---|---|---|---|
| control (archived `early128`) | 9, 11, 12, 8, 10 | 8, 6, 4, 7, 5 | 4, 4, 0, 0, 1 | 3, 2, 0, 0, 1 |
| `k15` | 8, 8, 7, 8, 7 | 3, 5, 4, 8, 6 | 1, 0, 5, 2, 6 | 0, 1, 3, 0, 2 |
| `lock_k15` | 8, 8, 7, 8, 7 | 5, 5, 4, 4, 5 | 2, 0, 5, 0, 1 | 1, 0, 0, 0, 0 |
| target | | 12 | 16 | 12 |

- **Stronger tension lowers the count at 32 cells**, before the cavity opens (7–8 against 8–12).
- **Neither arm differs from the control** at 64 or 128 cells by more than the spread between histories.

## What the lock arm keeps

`lock_k15`, histories 1311–1315.

| | first 64 cells | first 128 cells | end |
|---|---|---|---|
| ICM-class cells | 25, 29, 30, 27, 24 | 50, 58, 60, 54, 48 | 50, 58, 59, 53, 48 |
| of these, with an outside face | 20, 24, 26, 23, 19 | 48, 58, 55, 54, 47 | 49, 58, 59, 53, 48 |
| their share of the outside surface | 13–25% | 21–34% | 25–36% |
| side of the cavity (cosine; −1 is opposite the cavity) | −0.86 to −0.99 | −0.93 to −1.0 | −0.94 to −1.0 |

- **At the end the ICM-class cells carry both fates:** NANOG/GATA6 = 22/28, 26/32, 34/25, 24/29, 28/20.
- **No ICM-class cell gained polarity** in any step; the lock held 6,468–8,271 polarity rises per run.
- **The control ends with 0–4 ICM-class cells; `k15` with 2–9.** The lock is what keeps the class.
- **The cells are in the right place and of the right kind, but they are part of the outer layer.** This is the
  arrangement the embryo does not have.

## Couplings

- **Water:** `lock_k15` and `k15` end within 0.1% of the control's cavity volume in every history.
- **Fates:** end labels differ from the control in 0, 0, 2, 0, 0 cells (`k15`) and the same in `lock_k15`. The
  mechanical changes do not move fates.
- **Cavity on the surface:** all five `lock_k15` runs and `k15` 1315 carry the flag (largest face 0.0005–0.023 in
  model units). It is reported and not scored. Two control runs carry it too.
- **Rejected relaxation steps:** 1,031–1,384 per run in `lock_k15`, against 28–758 in `k15` and 0–916 in the
  control. The lock arm spends much of its time against the guard that keeps the cavity enclosed.

## Forecasts

| item | claim | P | outcome |
|---|---|---|---|
| E1 | all 25 runs clean and complete | .50 | not tested (scored false by the scorer because of the stop) |
| E2 | `k15` ≥ 12 inner at 32 cells, ≥4/5 | .25 | false |
| E3 | `k10` ≥ 12 inner at first 64, ≥4/5 | .15 | unscored |
| E4 | `k15` ≥ 12 inner at first 64, ≥4/5 | .25 | false |
| E5 | `k15` ≥ 16 inner at first 128, ≥4/5 | .12 | false |
| E6 | `lock` ≥ 12 inner at first 64, ≥4/5 | .12 | unscored |
| E7 | `lock_k10` ≥ 12 inner at first 64, ≥4/5 | .35 | unscored |
| E8 | `lock_k15` ≥ 12 inner at first 64, ≥4/5 | .50 | false |
| E9 | `lock_k15` ≥ 16 inner at first 128, ≥4/5 | .40 | false |
| E10 | `lock_k15` ends with ≥ 12 inner, ≥4/5 | .30 | false |
| E11 | `lock_k15` has more inner cells than `k15` at first 128, ≥4/5 | .65 | false (more in one history) |
| E12 | `lock` ≥ 5 ICM-class cells with an outside face at first 128, ≥4/5 | .60 | unscored |
| E13 | `lock_k15` ends with ≥ 95% of the control's water, 5/5 | .80 | true |
| E14 | `k15`: at most 8 end labels differ from the control, ≥4/5 | .60 | true |
| E15 | `lock_k15` ends with ≥ 16 ICM-class cells on one side, ≥4/5 | .30 | true |
| E16 | `lock_k15` ends with both fates among its ICM-class cells, ≥4/5 | .30 | true |

- The runner's summary counts E1 as false: 12 scored, 7 on the forecast side, Brier 0.208.
- Without E1: 11 scored, 7 on the forecast side, Brier 0.204.
- **The misses are informative.** I gave even odds that the lock with strong tension would keep a mass (E8) and
  expected it to beat tension alone (E11). It did neither. I also underrated how well the lock keeps a one-sided,
  two-fate ICM class (E15, E16).

## Reading, by the interpretation fixed in advance

- **"E4 and E5 fail, E8 and E9 hold" did not happen.** Repolarisation is not the route by which the mass is lost:
  with repolarisation blocked, the cells are still exposed.
- **"E3–E9 all fail" is the branch that applies**, with E3, E6 and E7 unscored here and failing in Codex's single
  replays of history 1313 (3, 2 and 5 inner cells at the first 64-cell step). Retention is not a matter of the
  outside tension or of repolarisation. The protocol names the next candidates: whether the outer layer can thin in
  this cell representation, and attachment of the mass to the polar trophectoderm.
- **E13 and E14 hold.** The arms are clean tests at the full pump, and identity does not need re-scoring.

## What was learned after registration (post hoc)

- **The threshold argument in the protocol was a lower bound.** It put the engulfment threshold at k > 0.85. A
  cell with a narrowed outside face needs more covering contact than the face it gives up, which moves the working
  threshold to about k ≈ 1.1–1.5 (rough estimate, in my review of 13 December, 21:00). k = 1.5 is therefore at the
  edge, not well above it.
- **Loss begins at cleavage and is not made good.** Codex's stage replay and my no-cavity comparison (review of
  13 December, 22:35) show that cleavage exposes inner cells even in a dry embryo, which then recovers; with a
  cavity the exposures are more frequent and are not reversed. Neither arm here acts on recovery.

## Limits

- **Incomplete.** Three of five arms are missing or partial, and four forecasts are unscored.
- **Not independent of Codex's replays.** Codex ran five of the 25 arm-history pairs itself and reported four of
  my finished runs before this study was scored. I read those results, and my own five `k15` runs, at 20:45 while
  the study was running. The forecasts, scorer and verifier were pinned at 17:39 and were not changed.
- **Coarse step only** (0.125). Earlier fine-step runs kept fewer inner cells than coarse ones.
- **The lock is an assumption**, not a mechanism.
- **Five histories.**

## What follows

- **The outside-tension and repolarisation routes are closed** for this chassis at the embryo's fill rate.
- **The hand-placement test (placed-inner-mass-v1) is built but not registered.** Its build check was stopped with
  this study and has no result. It asks whether a covered mass is reachable and stable at all; it does not test
  survival through a cleavage round.
- **The open target is recovery:** what lets an exposed cell go back under the outer layer while a cavity is
  present.
