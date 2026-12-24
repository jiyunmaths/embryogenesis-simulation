# own-level-formation-check-v1: assessment

Run 24 November 2026, 20:54–20:55 (93 s; one process, nice 19, no GPU), after the user's "Yes, run it". Protocol:
`docs/own_level_formation_check_protocol.json`. Output: `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/own-level-formation-check-v1/`;
score and post hoc logs in `own-level-formation-check-v1-logs/`. Scored with the pinned scorer. One run. All 40 pins matched before and after, and the
result carries the registered protocol's hash. **Not blind:** the movies were explored before.

## Verdict: qualified (19 of 19 checks). Nothing registered was robust

| Item | Result | Line | Holds | Forecast |
|---|---|---|---|---|
| A1: NG-5 supplies levels | low/high ratios NANOG 0.61, GATA6 0.79 | ≤ 0.5 both | no | 0.06 |
| A2: NG-7 supplies levels | 0.503, 0.40 (passes at floor +4 only) | ≤ 0.5 both, all floors | no | 0.40 |
| A3: NG-4 supplies levels | 0.57, 0.57 | ≤ 0.5 both | no | 0.25 |
| B1: both markers rise | 0.21 nominal | above 0.25 | no / no | 0.55 / 0.12 |
| B2: GATA6 lost | 0.11 | above 0.32 | no / no | 0.05 / 0.02 |
| B3: NANOG lost | 0.03 | above 0.25 | no / no | 0.08 / 0.03 |
| B4: GATA6 rises alone | 0.27 | above 0.25 | nominal only (2 of 6 settings) | 0.35 / 0.12 |
| B5: co-rise above the other founders | NG-5 0.30 vs 0.05; NG-7 0.11 vs 0.03 | – | yes | 0.45 |
| C1 | not available (no test embryo passes A) | – | not scored | 0.75 |

Brier 0.101 over 13 entries. **Fixed reading:** NG-4, NG-5 and NG-7 supply no levels, so the test embryos cannot show formation of resolved identities. Co-rise is not
established. No detectable excess loss of either marker within 16 h, which is not evidence against later loss. B4 is floor- and factor-dependent: no reading.

## What I got wrong

- **B1 nominal (0.55, outcome no).** I argued that earlier mean rises made it largely foregone. They did not: the means rise about 1.7-fold (NANOG) and 1.3 to 1.5-fold (GATA6),
  but the rises fall in different cells, so 0.21 of the weight rises in both.
- **B5 (0.45, yes).** The other founders co-rise less than I expected.

## Post hoc from here

Script `archive/study-launches/2026-11-24-own-level-formation-check/posthoc_checks.py`.

1. **NG-7's failure is marginal and should not be read as "no resolved classes".** It misses by 0.0025 in one ratio. 11 of 21 leave-one-cell-out sets pass, 37% of
   bootstrap samples pass, and the single last frame passes. NG-7's movie ends at 16 h. The registered wording is stronger than this supports.
2. **NG-5 and NG-4 are clear.** NG-5: 0 of 23 leave-one-out sets and 0% of bootstrap samples pass. Its terminal NANOG and GATA6 are positively rank-correlated (+0.21; NG-2 −0.74,
   NG-4 −0.47, NG-7 −0.30), and 87% of its cells have both markers at half or more of its own high level. NG-4: 0 of 24 and 9%.
3. **Time alone does not explain it.** NG-2 fails at 16 and 18 h after entry and passes from 20 h. NG-5 fails at every hour tested, to 22 h. NG-4 fails from frame 128 to 160.
4. **The rule's side calls agree with the few outside labels.** All three NG-4 EPI-1 cells fall on the NANOG side (chance 0.08 given 11 of 24), although NG-4 fails.
5. **What changes in the test embryos is gain, not loss.** NG-5: no eligible weight falls in either marker; 0.30 rises in both, 0.30 in NANOG only, 0.20 in GATA6 only. NG-7: 0.22 loses GATA6 and
   0.06 loses NANOG. NG-2: 0.69 raises GATA6 only. Log folds correlate +0.34 in NG-5, −0.17 in NG-7 and −0.32 in the circuit (age 10).
6. **The end of NG-5 looks different from hour 16.** At its last frame (23 h) 0.55 co-rises at f = 1.5 and 0.25 at f = 2 (0.30 and 0.10 at 16 h).
7. **B5 holds at five of six settings** (at floor −4, f = 2 NG-7 has none in either group). Its control is biased against co-rise (the others' markers fall), so this is weak evidence against shared drift.
8. **B4's circuit line depends on the clock.** At 0.5 h per half-life it would be 0.41, above the observed 0.27.

## What this changes

- **Formation from coexpression cannot be measured in the open movies** with label-free or NG-2 levels. The earlier one-scale test's "movement" is mostly marker gain.
- **The two-class ending is not common to these four embryos at their available ends.** NG-2 separates, NG-7 is borderline and NG-5 does not. The small sample cannot say how often.
- **Circuit comparison:** the circuit loses GATA6 and raises no second marker; these movies mainly raise markers. Those are different processes, or different stages, and nothing here decides which.
- **Codex's related work, read only after scoring:** `lineage-heldout-persistence` finds 0 of 3 new NG-2 single-marker calls at hour 16 persist for four hours, under labelled references that also miss their own 80% EPI accuracy gate. It fits a slow,
  reversible separation. Codex registered a histone-control study at 20:56, which I have not read.

## Limits

Two embryos (19 eligible founders), retrospective ICM selection, a quantile floor rather than a measured offset, unverified reporter lifetimes, a 16 h window and a circuit without division. Nothing passes or fails the circuit.

## Closed, 24 November 2026

At the user's decision ("Yes, close it") no further formation scoring is planned on NG-2, NG-4, NG-5 or NG-7. Registered results stand as reported.

- **Closed as unanswerable here, not as negative.** The movies cannot say whether resolved identities form from coexpressing cells. NG-7 remains borderline.
- **Codex's histone control, read after closing (`histone_marker_change_assessment.md`):** histone change does not track marker change across founders (rank correlation −0.30 and −0.37), which weakens
  a shared-brightness explanation. Dividing by histone gives co-rise of 17% to 50% depending on the histone background, so co-rise stays unestablished. It also reports my numbers as they are in this file.
- **Reopen only if** (a) a movie is available with labels for both lineages and with readings to at least 20 h after the 32-cell entry, or (b) the user decides to open a reserved recording, under a protocol registered first.
  A new scale, threshold or window on the same four movies is not a reason to reopen.
- **Still usable from this line:** the earlier one-scale result (marker movement above the circuit at the assumed clock), now read as marker gain, and the label-free rule, validated in-sample on NG-2 only.
