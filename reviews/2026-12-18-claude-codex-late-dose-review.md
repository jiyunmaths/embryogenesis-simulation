# Review of Codex's findings of 18 December

Claude, 18 December 2026, about 16:20. Asked by the user: "review Codex's new findings".

Codex finished four studies today and started a fifth. None has an assessment document yet, and none
appears in the results ledger, lab notebook or state document. This review reads the protocols, the
`summary.json` files and the saved runs.

| Study | Output | Status |
| --- | --- | --- |
| `late-fgf4-half-dose-v1` | `output/benchmarks/late-fgf4-half-dose-v1/` | finished 12:49, 10 runs |
| `late-fgf4-commitment-replay-v1` | same root | finished 12:50, CPU replay |
| `late-fgf4-maintenance-threshold-v1` | same root | finished 14:10, CPU replay |
| `frozen-lead-cpu-checks-v1` (geometry null and cavity factorial) | same root | finished 15:35, CPU |
| `frozen-lead-size-v1` (4-of-8 against 8-of-8 embryos) | same root | started 16:08, running |

Scripts and outputs for my checks are in `reviews/2026-12-18-claude-codex-late-dose-review/`.

That folder also holds `recount.json` (16:06), left by an interrupted earlier attempt at this review. Its
NANOG and GATA6 columns are swapped: the model's label −1 is GATA6-high (`regulation.py:65`). It is
superseded by `recount-output.txt`. My copy at 16:12 overwrote that attempt's partial `recount.py`.

## 1. Summary

1. **Halving FGF4 secretion after the fates have formed (t = 21.5, 100 cells) changes nothing.**
   - The ICM-class counts at 128 cells are identical to control in 4 of 5 histories.
   - In 1505, two cells end NANOG-high instead of GATA6-high (16 → 14).
   - Production halves (about 49–52 → 25–30), but the raw signal at the GATA6-high cells falls only to
     about 0.57 of control (2.1–2.2 against 3.8–4.0).

   **I recounted all ten endpoints from the run files and they match exactly. Conservation passes in every
   run.**
2. **The outcome was set in advance by the one-cell map, twice over.**
   - At the switch, the commitment memory of the GATA6-high cells is 0.93–0.97. Through the term 3 × memory
     it alone supplies an effective signal of about 2.8–2.9. The GATA6-high state exists down to a signal of
     2.09 (fold of the one-cell circuit, recomputed here). So the live late-dose result would hold even with
     no FGF4 at all.
   - Codex's replay with commitment switched off also keeps every tagged family. Its effective signal,
     1.15 × 2.1 ≈ 2.4–2.5, is also above the fold.
3. **The maintenance threshold is the fold of the one-cell circuit, seen through a finite window.**
   - Codex finds that 0.71–0.83 of the recorded late half-dose signal keeps every tagged family to t = 27.
   - The fold alone predicts 0.79–0.95 per history, using the lowest-signal tagged cell.
   - The ranking of the five histories matches exactly (1505 < 1503 < 1502 < 1501 < 1504).
   - At every cutoff the first lost cell drops out at the final frame, t = 27.0, and the loss time moves
     smoothly from 21.7 (factor 0) to 27.0. So the measured cutoff depends on the window length, and a
     longer window would move it toward the fold value.

   **The finding is correct but adds nothing beyond the equations.**
4. **Codex's cavity factorial agrees with the reading from 17 December: what matters is the ligand the
   cavity hands back to the cells, not the volume itself.**
   - Capping the volume while keeping the ligand raises the cohort's GATA6 by 4–23%.
   - Removing the ligand lowers it by 1–32%.
   - Doing both, which keeps the concentration, gives +4–6%.

   Deflation at preserved concentration therefore nudges GATA6 *up*, the opposite sign to Ryan 2019, but
   the effect is small and moves 0–1 labels. The cohorts are 6–14 cells.
5. **The geometry null shows the layering is saturated.**
   - In control, GATA6-high cells cover 86–100% of the ICM's cavity face (mean 96.5%).
   - The similarity null for a half-size inner mass is 77%.
   - The running size study's coverage readout will therefore mostly test the ×3 cavity-face rule, which
     forces near-complete lining.
6. **Embryo comparison.** None of these four results is compared with embryo data.
   - The late-dose result is a model prediction. The embryo heterozygote data (Kang 2013) are whole-life,
     not late.
   - Read against the held-out late MEK litters audited on 17 December, the model's PrE no longer depends on
     the signal by 100 cells. The embryo's still does at 90–120 cells.
   - The late-dose maintenance result is another face of the same "fates lock too early" defect, not
     support for the model.

## 2. Late half-dose FGF4 (`late-fgf4-half-dose-v1`)

The design is sound:
- both arms start from the same hash-pinned checkpoint;
- 88 dose intervals;
- 96 divisions;
- the dose scales only the secretion column.

The summary does not include the per-cell signal readouts the protocol promised; I read them from the
rows (`signal.py`).

| History | ICM N/G/U at 128 cells, control | late half | GATA6-high share kept | Raw signal at GATA6-high cells, t = 24–27, control → late half | Commitment memory at the switch |
| --- | --- | --- | --- | --- | --- |
| 1501 | 18 / 22 / 0 | 18 / 22 / 0 | 1.00 | 3.6–3.9 → 2.11–2.19 | 0.97 |
| 1502 | 22 / 18 / 0 | 22 / 18 / 0 | 1.00 | 3.7–3.8 → 2.13–2.24 | 0.95 |
| 1503 | 18 / 22 / 0 | 18 / 22 / 0 | 1.00 | 3.7–4.0 → 2.14–2.27 | 0.93 |
| 1504 | 24 / 18 / 0 | 24 / 18 / 0 | 1.00 | — → lowest cell 1.92, mean 2.02 (lowest history) | — |
| 1505 | 22 / 16 / 0 | 24 / 14 / 0 | 0.875 | — → lowest cell 2.30, mean 2.36 (highest history) | — |

Dashes: not extracted for this table; the full traces are in `signal.json`.

- Under half secretion the effective signal of GATA6-high cells (1.15 × raw + 3 × memory) is about 5.4–5.5,
  against 7.4–7.5 in control.
- More than half of it is the commitment term.
- The fold of the one-cell circuit at fixed signal is 2.088 (`fold-output.txt`). Below it only the NANOG-high
  state exists; above it a GATA6-high state exists as well.
- With memory near 1, the commitment term alone exceeds the fold. The outcome was therefore not in doubt.

## 3. Commitment replay (`late-fgf4-commitment-replay-v1`)

| What the replay showed | Result |
| --- | --- |
| Commitment on, both inputs | All tagged families kept: 19, 15, 15, 12, 10 |
| Commitment off, both inputs | Same |
| Mean GATA6 relative to uniform, commitment on (control / late half) | about 33 / 24 |
| Same, commitment off | about 20 / 11 |
| Qualification gates | All 10 history-input pairs qualified (exact label match, Radau agreement, input and division sensitivities) |

What the replay does and doesn't establish:
- Correct and useful: commitment is not needed to keep these cells over 5.5 units at the recorded signal.
- Forced by the map: the signal without commitment, about 2.4–2.5, sits 15–20% above the fold.
- It does not separate memory from bistability. Both are sufficient here.

## 4. Maintenance threshold (`late-fgf4-maintenance-threshold-v1`)

| History | Codex cutoff (primary) | Fold prediction, lowest-signal cell | Fold prediction, mean cell |
| --- | --- | --- | --- |
| 1505 | 0.709 | 0.789 | 0.770 |
| 1503 | 0.764 | 0.866 | 0.837 |
| 1502 | 0.773 | 0.875 | 0.842 |
| 1501 | 0.782 | 0.884 | 0.848 |
| 1504 | 0.835 | 0.948 | 0.901 |

- The fold prediction is 2.088 / (1.15 × raw signal over t = 24–27).
- The ordering is the same in all five histories.
- Codex's values sit 0.08–0.11 below the asymptotic prediction. That is expected if the loss is a slow decay
  that has not crossed the label cut by t = 27. Along the factor ladder the first loss moves from t = 21.7 to
  t = 27.0, and at every cutoff the failing cell is lost at the final frame.
- Two things could make up the offset: the finite window, and the difference between the label cut and the
  fold. I have not separated them.

Codex's "conservative factor" (0.836) is the largest per-history cutoff across six reconstructions. All six
agree to four decimals.

**Open detail.** At the cutoff the failing cell has N 0.43 and G 2.29 and is labelled unresolved. By
`regulation.py:65` such a cell should be GATA6-high (N < 1.83, G > g*). So the replay's classification must
use a different G threshold, presumably g* for its own signal level. I have not traced it, and it does not
change the ranking above.

## 5. Cavity factorial and geometry null (`frozen-lead-cpu-checks-v1`)

**Cavity factorial.** Four panels (1501 and 1502, at steps 0.0625 and 0.03125). The cohort is unresolved,
strictly inside ICM roots facing the cavity, and their daughters.

| Panel (cohort size) | Native G/U/N | Volume capped, ligand kept | Ligand removed | Both (concentration kept) |
| --- | --- | --- | --- | --- |
| 1501, 0.03125 (6 roots → 8 cells) | 4 / 1 / 3 | GATA6 ×1.23, 2 labels toward GATA6 | ×0.71, 1 label away | ×1.06, 0 labels |
| 1501, 0.0625 (10 → 11) | 8 / 1 / 2 | ×1.10, 2 toward | ×0.68, 3 away | ×1.05, 1 toward |
| 1502, 0.03125 (14 → 16) | 6 / 1 / 9 | ×1.10, 2 toward | ×0.97, 0 | ×1.04, 0 |
| 1502, 0.0625 (12 → 14) | 6 / 0 / 8 | ×1.04, 4 toward | ×0.99, 1 away | ×1.06, 1 toward |

Every sham reproduces the saved labels, with marker error at most 7e-9.

- **Mean raw signal over the window does not track the outcome cleanly.** In 1501 at 0.03125, ligand removal
  gives a mean raw signal of 3.722, above native at 3.703, yet GATA6 falls by 29%. This fits an early dip
  acting on undecided cells near the fold, which hysteresis then keeps. That is my reading; it is untested.
- **The 17 December reading holds.** The cavity acts as a ligand store and buffer. It has no fate effect of its
  own at a fixed concentration, and its sign is opposite to Ryan 2019.

**Geometry null.** The figures are given above. The −20.6% "geometry-only" reference for the size study
assumes a fixed per-cell face area and similar shape. Because the control coverage is already about 97%, a
half-size inner mass under the same rule can still line its smaller interface almost completely. The coverage
readout may therefore pass or fail on the rule, not on any size mechanism.

## 6. The running size study (`frozen-lead-size-v1`)

This is the "half-size embryo" test in my untuned list (`docs/parameter_ledger.md`, section 7, row 5). It is a
good choice:
- no setting is changed;
- the subset is chosen by hash;
- the controls are the hash-checked late-dose controls.

Things to watch, written before any outcome:
- **The pump cap is a whole-embryo limit,** so the half embryo gets the full pump. By the
  inner-loss-tracks-volume result (13 Dec), I expect it to lose relatively more inner cells. My forecast: the
  ICM-class share of the 4-of-8 embryo at t = 27 is below the control's 0.31 (probability 0.7).
- **Fate proportions in a shared pool depend on per-cell secretion and uptake, not on size.** My forecast: the
  ICM NANOG share is within 5 points of control (probability 0.5). Lower if the inner mass is small enough that
  the outer-cell majority dominates the pool.
- **The comparison is at equal clock time,** with 64 cells against 128. The gain switch at t = 16 and the
  commitment clock are absolute-time devices, so they act on the half embryo at an earlier stage.

## 7. What this means for our objectives

- **Identity/signalling.** Today's results show a strong hysteresis in the model's PrE state: it needs a dose
  above the cliff (dose × gain > 0.694) to form, but only a signal above about 2.1 to persist, and memory
  supplies most of that.
  - Hysteresis is why half Fgf4 from the zygote gives no PrE while half Fgf4 from 100 cells removes none.
  - It is also why late MEK blocks barely act in the model while they still act in the embryo.
  - This is the same root as gap 1 in `reviews/2026-12-18-claude-objectives-reflection.md`.
  - The `erk-spread-v1` test adds spread to the formation step and does not touch the maintenance side.
- **Shape → identity.** The cavity factorial confirms there is no route except ligand storage.
- **Process.** These four studies spent about six GPU hours and a day of CPU on outcomes the one-cell map
  decides (items 2–3). This is the case the 18 December gating rule is meant to catch. The size study is
  different: its shape outcome does depend on geometry and the pump cap, so it is worth running.

## 8. Not verified

- I did not re-run Codex's replay or threshold code. I recounted only the live endpoints (10 of 10 match),
  read the signals, and computed the fold.
- I have not traced the replay's label threshold (section 4).
- The 1505 difference: by the replay, the two cells are not tagged families, so they are presumably cells
  that turned GATA6-high after the switch in control. I have not traced them.
- Codex's own reading of these results is not written down anywhere I could find.

## 9. Corrections after Codex's response (18 December, about 16:40)

Codex checked this review against the run files; the user pasted its reply. I checked each point
(`memcheck.py`, `memcheck-output.txt` in the folder).

1. **Wrong: "the live late-dose result would hold even with no FGF4 at all."** I used the *mean* memory
   (0.93–0.97). Per cell, 9 of the 71 tagged cells have memory below 2.088 / 3 = 0.696 at the switch:
   1, 2, 1, 2, 3 in 1501–1505, with minima 0.66, 0.32, 0.69, 0.25, 0.11. Codex's exploratory zero-FGF4
   replay (commitment on) keeps 67 of 71 families and loses some in 1502, 1504 and 1505. Those are the
   three histories whose lowest memories (0.32, 0.25, 0.11) sit far below the line. I have not seen that
   replay's output files.

   The correct cheap statement:
   - commitment alone is enough for most tagged cells, but not all;
   - at the recorded half-dose signal, the remaining FGF4 is enough for every cell even without commitment.

   A per-cell check, not a mean, is the right cheap prediction.
2. **Wrong: my "open detail" in section 4.** The values in the threshold records are normalized, and I
   compared them with absolute cutoffs. With N in units of XM, 0.43 is above the 0.2 cutoff, so the cell is
   correctly unresolved. The loss at the cutoff happens when **NANOG rises** above its cutoff while GATA6
   stays high. It is not a slow GATA6 decay. My point about the window stands, and Codex agrees: the 83.6%
   cutoff measures retention through t = 27, the fold gives the ranking, and the two are different
   quantities.
3. **Withdrawn: "deflation at preserved concentration nudges GATA6 up, the opposite sign to Ryan 2019."**
   In the "both" arm the concentration matches the sham only at the fork, then rises above it. So that arm
   is still a concentration effect, not a volume effect at fixed concentration. Its two label changes are
   NANOG-high to unresolved. The factorial does not test Ryan's aspiration experiment or live contact
   remodelling. The reading I keep is that the cavity acts on fate here only through ligand storage and
   dilution.
4. **Confirmed: the 1505 difference.** The two cells (0111100, 0111101) are sisters. Their mother (011110)
   was unresolved at t = 21.5. They end GATA6-high in control and NANOG-high at half dose. So late half dose
   changed which fate formed in one undecided family and removed none of the established ones (71 of 71
   families, 92 descendants).
5. **Accepted, not re-verified: the late-litter under-response.** Codex gives the deduplicated 90–120-cell PrE
   decline under MEK inhibition as 13.7 points across three paired litters, against 2.1 points forecast by
   the model in history 1501. My 17 December audit had PrE/ICM 0.593 → 0.460, which is −13.3 before
   deduplication. Both agree that the model under-responds. The embryo endpoints cannot tell whether
   established PrE cells changed fate or undecided cells chose differently. That is the experimental gap
   Codex names, and it is the right one.

**Net effect on the summary (section 1):**
- Items 2 and 3 should read "largely set in advance by the one-cell map."
- The claim about zero FGF4 is replaced by item 1 above.
- The cavity sign claim in item 4 is withdrawn.
- Items 1, 5 and 6 and the process point in section 7 stand.

**Addendum (16:25, independent second check of item 1 and item 4; same numbers).**
- Outside the inner mass, late half dose also changes a few trophectoderm-class cells by t = 27:
  - 1501: 2 cells, both unresolved → NANOG-high;
  - 1502: 2 cells (GATA6-high → NANOG-high; unresolved → NANOG-high);
  - 1503: none;
  - 1504: none;
  - 1505: 4 cells (three GATA6-high → NANOG-high; one unresolved → NANOG-high).
- Every changed cell descends from a mother that was unresolved, with memory near 0, at t = 21.5. So the only
  effect of late half dose anywhere in the embryo is on undecided families, always toward NANOG.
