# Guided division with the embryo's sign: protocol (guided-sign-v1)

Drafted, built and registered 11 December 2026 before any outcome. Runner `benchmarks/guided_sign.py`; tests
`tests/test_guided_sign_study.py`; independent verifier `reviews/2026-12-11-claude-guided-sign-verify.py`, written
before outcomes. The runs share the GTX 1080 Ti with outer-thinning-v1, so they use 2 workers.

## Question

Two results from 11 December meet here.

- **guided-division-v1** ran Codex's guided cleavage on the reference sign, where a polarised surface face costs
  1.15 times an apolar one.
  - Halfway guidance gave 3–5 inner cells at 32 cells, no more than the model's own axis.
  - Full guidance gave 11–13, as the imposed radial axis does.
  - In both, the 8→16 daughter with the smaller share of the apical patch is born exposed. Under halfway guidance she
    has polarity about 0.21 (median).
  - Under halfway guidance every inner cell at 32 cells descends from that daughter.
- **polarity-sign-swap-v1** reran Codex's 78 sister pairs with the embryo's sign, where an apolar face costs 1.5
  times a polarised one (Maître et al. 2016). An apolar daughter placed inward went inside in 64 of 78 pairs,
  against 41 on the reference sign. At guidance strength 0.5 the count was 31 of 40.
- **What earlier studies showed.** The sign applied from the start changed nothing at 32 cells:
  - under the model's own axis, the counts were identical (polar-inheritance-v1);
  - under the radial axis, with unequal inheritance, it added nothing (oriented-division-v1).

  It has not been tried with partial guidance.

This study asks: **with the embryo's sign, does halfway guidance give an inner group of 8 or more at 32 cells?** If
it does, the inner cell mass no longer needs a fully imposed division axis. It also asks what follows in the coupled
embryo with the cavity.

**A related study.** Codex registered te-icm-compaction-sign-v1 at 23:12, while this one was being built.
- It applies the same corrected law from compaction (t = 4.5), with unguided, halfway and full guidance at 8→16
  only.
- It uses Codex's reference schedule and step 0.03125, and ends at t = 9.5, before any cavity.

This study differs in four ways:
- it uses the live one-clock model with the early cavity, run to the end with fates;
- guidance acts at both rounds in gs_half and gs_full;
- the sign starts at the first guided birth;
- it has a stronger-ratio arm.

The two studies were registered independently.

## Rule

Every arm is a guided-division-v1 arm without the seal, run by subclassing its runner (`GuidedCavity`). No model
file and no file of that study is edited. There is one change.

- **The change.** From the first guided (8→16) birth on, every cell's surface-face tension is
  (1 + 0.15 p)(1 + k(1 − p)) instead of 1 + 0.15 p.
  - At k = 0.725, a polarised face costs 1.15 and an apolar one 1.725 (ratio 1.5).
  - At k = 1.5, the apolar face costs 2.5 (ratio 2.17), the strong arm of polar-inheritance-v1.
- **Why it starts at the first guided birth.** Before that birth all eight cells carry the same polarity (0 until
  about t = 5, then 0.34–0.71). The sign could then only rescale every cell's surface together, which would change
  the pre-compaction calibration rather than test the sign.
  - Until the switch, the run is guided-division-v1's.
  - At the switch, the cells not yet divided (polarity about 0.7) go from 1.11 to 1.34.
- **How it is applied.** The model's move receives a "felt" polarity, whose only use there is the surface-face
  tension, as in polar-inheritance-v1. Polarity's other uses keep the true value: the polarity law, the patch
  inheritance at guided divisions, and the YAP readout.

Tests show:

- the felt mapping gives 1.15 and 1.725 at k = 0.725, and 2.5 at k = 1.5;
- the model's move receives the raw polarity before the first guided birth and the felt one afterwards;
- the run equals `GuidedCavity`'s until the first guided birth, and differs after it;
- with k = 0 the whole run equals `GuidedCavity`'s.

| arm | guidance strength | guided rounds | k | comparison (guided-division-v1, reference sign) |
|---|---|---|---|---|
| gs_half | 0.5 | 8→16 and 16→32 | 0.725 | g_half |
| gs_full | 1 | 8→16 and 16→32 | 0.725 | g_full |
| gs_half8 | 0.5 | 8→16 only | 0.725 | g_half8 |
| gs_half_strong | 0.5 | 8→16 and 16→32 | 1.5 | g_half |

Comparison runs are pinned and not rerun. Inner cells per history (1311–1315):

| comparison | last 16-cell sample | 32 cells | 44 cells | 64 cells | end | NANOG-high at end |
|---|---|---|---|---|---|---|
| g_half | 0 each | 5, 4, 3, 4, 4 | 8, 6, 5, 6, 8 | 4, 2, 4, 2, 3 | 1, 0, 0, 0, 1 | 32, 32, 38, 32, 32 |
| g_full | 0, 0, 1, 1, 1 | 13, 11, 12, 12, 12 | 7, 9, 8, 9, 9 | 7, 4, 3, 5, 4 | 1, 0, 0, 0, 0 | 32, 32, 40, 32, 32 |
| g_half8 | 0 each | 5, 4, 3, 4, 4 | 8, 5, 7, 5, 7 | 4, 1, 5, 5, 4 | 0, 0, 1, 0, 0 | 32, 32, 40, 32, 32 |

## Design and measures

- **Settings.** Frozen reference with one-clock settings, early clock (pump from t = 9.125). Histories 1311–1315,
  step 0.125, end 34.5, 64 cells, 20 runs.
- **Couplings on:** moving cells, cavity as a pocket body, shell envelope, ligand compartment and fates. There is no
  seal.
- **Hardware.** GPU energy gradient on the GTX 1080 Ti, 2 workers, low priority. Guided-division-v1 also ran on the
  GPU.
- **Build check.** History 1316 at step 0.5, every arm in full, through the summary and the scorer, with no outcome
  printed. It also confirms that the sign started at the first guided birth.

Marks: t = 9.125 (32 cells), 12.125 (44), 18.625 (64), 28.125 and the end (34.5). The 8→16 births fall at
t = 6.0–6.75 and the 16→32 births at 7.5–9.0. Inner cells are those with no surface face.

Measures per run:

- inner cells at the last 16-cell sample, at each mark and at the end;
- the origin of each inner cell at 32 cells: the lower- or higher-polarity daughter of its 8→16 division;
- the highest polarity of an inner cell at 32 cells;
- exposed low/high-YAP sister pairs at 16 cells (guided-division-v1's rule);
- cavity depth, the inner cells' side and the inner cells lining the cavity at the end;
- NANOG-high cells at the end;
- the switch time and the number of steps with the sign on.

"In at least 4 of 5 histories" applies unless stated. "More than the comparison" means more in the same history.
An item over an arm is scored only when all five of its runs finish; otherwise it is unscored.

## Forecasts

| | statement | p |
|---|---|---|
| H1 | all 20 runs complete and clean | 0.35 |
| H2 | gs_half: more inner cells at 32 cells than g_half | 0.75 |
| H3 | gs_half: at least 8 inner cells at 32 cells | 0.30 |
| H4 | gs_half: at least 8 inner cells at 44 cells | 0.55 |
| H5 | gs_half8: more inner cells at 32 cells than g_half8 | 0.75 |
| H6 | gs_half_strong: at least 8 inner cells at 32 cells | 0.45 |
| H7 | gs_full: at least as many inner cells at 32 cells as g_full | 0.55 |
| H8 | gs_full: at least 2 inner cells at the last 16-cell sample | 0.15 |
| H9 | gs_half: more inner cells at 64 cells than g_half | 0.50 |
| H10 | gs_half: at most 2 inner cells at the end (the early cavity still removes them) | 0.80 |
| H11 | gs_half: NANOG-high at the end within 3 of g_half | 0.75 |

**Reasoning.**

- **More cells, probably not enough by 32 cells.**
  - Under halfway guidance, about half of the eight low-polarity 8→16 daughters already end with an inside
    descendant (3–5).
  - The swap study suggests about three in four with the sign, which gives about 6–7, short of 8 (H2, H3, H5).
- **More by 44 cells.** The 16→32 daughters with the smaller patch (polarity about 0.1) are born at 7.5–9.0. They
  have little time to enter by t = 9.125, but more by 12.125 (H4).
- **The stronger ratio** should pull in more, and sooner (H6).
- **Full guidance** already places the inner daughters inside, so the sign may add little (H7). The 16-cell stage
  lasts about 0.75–1.5 units, shorter than the median of 1.78 units from birth to entry in the swap study (H8).
- **The early cavity** opens at 32 cells and has removed inner cells under every rule tried (H9, H10).
- **Fates** have not followed division geometry (H11).

## Rules of the study

- One run of each job; failures are kept, with no rescue.
- Post hoc analysis is labelled.
- **Not blind.** The comparison counts and the swap study's results are known.
- The tilt strengths, the patch rule and the area-to-polarity map are model choices, not fitted to spindle angles or
  imaging. k = 0.725 comes from one measured ratio. The switch at the first guided birth is a design choice,
  explained above.
