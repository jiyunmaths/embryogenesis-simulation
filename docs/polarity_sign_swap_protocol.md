# Polarity swap under the embryo's sign: protocol (polarity-sign-swap-v1)

Drafted, built and registered 11 December 2026 before any outcome. Runner `benchmarks/polarity_sign_swap.py`; tests
`tests/test_polarity_sign_swap_study.py`; independent verifier `reviews/2026-12-11-claude-polarity-sign-swap-verify.py`,
written before outcomes.

## Question

Codex's single-pair swap (te-icm-single-pair-swap-v1) and one-sister study (te-icm-one-sister-polarity-v2)
looked at 78 sister pairs. In each pair both daughters were exposed at birth, and the less polar daughter was
placed farther inward.

- **The result.** Swapping the sisters' polarity raised the number of inward lineages that reached inside at 32
  cells from 41 to 61. Raising only the inward sister's polarity gave 58.
- **The cause.** Before a cavity exists, polarity enters the mechanics only through the tension of a cell's surface
  faces, 1 + 0.15 p. A polarised cell's free surface therefore costs 15% more, and the relaxation pushes it off the
  surface.
- **The embryo has the opposite sign.** Apolar cells are about 1.5 times as tense and internalise, while the apical
  domain keeps a cell outside (Maître et al. 2016; Korotkevich et al. 2017).

This study asks: **with the embryo's sign, does the swap effect reverse?** And do placement and polarity then point
to different sisters?

## Rule

The study uses Codex's runner unchanged. `SinglePair` from `benchmarks/te_icm_single_pair_swap.py` is subclassed,
not edited.

- **Setup.** Reference settings (pump from t = 18), step 0.03125, end t = 9.5 (32 cells). 8→16 cleavage is guided
  with Codex's patch rule at the archived strength.
- **Archive checks.** Every pre-intervention birth must match the archive, as in Codex's runner.
- **The corrected sign.** At the birth of the target pair, every cell's surface-face tension changes from
  1 + 0.15 p to (1 + 0.15 p)(1 + k(1 − p)), with k = 0.725 (polar-inheritance-v1, from Maître et al. 2016).
  - A polarised face still costs 1.15, while an apolar face now costs 1.725 (ratio 1.5).
  - Before the switch the run is the archived one, so the 78 births are identical to Codex's.
  - The rule is applied by handing the model's move a "felt" polarity, whose only use there is the surface-face
    tension. Polarity's other uses keep the true value: the polarity law, junction continuity and the divisions.

| arm | at the target birth |
|---|---|
| native_k | corrected sign from the birth on; sisters keep their native polarity |
| swap_k | corrected sign from the birth on; the two sisters' polarity values exchanged |

Comparison, pinned and not rerun: Codex's records for the same pairs on the reference sign. Native: 41/78
inward lineages with inside descendants, 44 inside cells. Isolated swap: 61/78, 66 cells. No outward lineage
entered in either.

Tests show:

- with k = 0 the runner reproduces Codex's archived native and swap results for a sample pair;
- the corrected sign starts at the target birth and not before;
- the native arm leaves the pair's polarity unchanged, and the swap arm exchanges it;
- the felt-polarity mapping gives 1.15 and 1.725.

## Design and measures

The 78 pairs are selected from Codex's batch files by Codex's rule, and the count must be 78. There are 156 runs,
on the CPU, 6 workers, low priority. Build check: two pairs, both arms, at the real step, through the summary
and the scorer, with no outcome printed.

Per pair, at the last 32-cell snapshot (t = 9.5):

- inside descendants of each sister, and whether any descendant was ever inside after the birth;
- the time of first entry;
- the quality flags (lens status, cavity on the surface).

The main counts are:

- inward lineages with at least one inside descendant;
- outward lineages with at least one;
- total inside descendants;
- each count per history and by guidance strength and birth batch.

## Forecasts

The items are scored on pairs where both arms finished. If more than 8 pairs lack an arm, S2–S8 are unscored.

| | statement | p |
|---|---|---|
| S1 | all 156 runs complete without quality flags | 0.85 |
| S2 | swap_k: fewer inward lineages with inside descendants than native_k (the swap effect reverses) | 0.80 |
| S3 | native_k: more inward lineages with inside descendants than Codex's native (41) | 0.70 |
| S4 | swap_k: fewer inward lineages with inside descendants than Codex's swap (61) | 0.90 |
| S5 | swap_k: at least one outward lineage with an inside descendant | 0.60 |
| S6 | native_k: no outward lineage with an inside descendant | 0.75 |
| S7 | swap_k below native_k in at least 4 of the 5 histories | 0.65 |
| S8 | total inside descendants: swap_k at least 10 below native_k | 0.45 |

**Reasoning.**

- **The swap should reverse.** Under the corrected sign, the apolar inward sister in native_k carries the costlier
  surface (1.725 against her sister's 1.15), so more native inward lineages should enter (S3). After the swap the
  inward sister is polar and cheaper on the surface, so fewer should enter (S2, S4, S7).
- **Placement may now be overridden.** The outward sister, made apolar by the swap, now pays 1.725 and may be
  pulled inside despite her placement (S5). In native_k she stays polar, so she should not enter (S6).
- **Size is uncertain.** Only about three time units separate the birth from t = 9.5, and placement still favours
  the inward sister, so the size of the reversal is uncertain (S8).

## Rules of the study

One run of each job; failures kept; no rescue; post hoc analysis labelled. Not blind: Codex's outcomes on the
reference sign are known. The corrected sign is imposed from the measured tension ratio, and only from the target
birth on. A pass shows what the sign does to internalisation after a guided birth in this model, not the
embryo's mechanism.
