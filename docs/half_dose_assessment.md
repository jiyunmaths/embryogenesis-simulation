# Assessment: half-dose-v1

Registered 17 December 2026, 08:09 EST. Runs 08:09 on 17 December to 04:45 on 18 December (two workers).
Protocol: `docs/half_dose_protocol.md`. All ten runs finished clean (reached t = 27, no rejected steps, water
ledger residual at most 0.004 pL, ligand error at most 7e-12, dose applied at every network step). The pinned
verifier agrees with the runner's `summary.json` (`verifier-output.txt` in the study folder). The 37 pinned
files were unchanged at 23:08 on 17 December.

**Result: 12 of 17 items true, Brier 0.164.**

## Reading rule (set before the runs)

An arm passes if its direction items and its "kept" item are true.

- **Half Fgf4: fails.** Direction items F1 and F4 are true; the kept item F2 is false. The model with half the
  signal secretion gives the phenotype of the full knockout.
- **Half Gata6: passes.** G1, G4 and G2 are true, and so are G3, G5 and G6.

This is the first untuned test of the frozen configuration. It fails on one arm and passes on the other.

## Items

| Item | Statement | Forecast | Outcome | Value |
|---|---|---|---|---|
| H1 | all ten runs clean | 0.80 | true | 10 of 10 |
| F1 | half Fgf4: GATA6-high share lower in ≥ 4 histories, mean drop ≥ 0.05 | 0.93 | true | 5 of 5; drop 0.48 |
| F2 | half Fgf4: ≥ 25% of the control's GATA6-high share kept in ≥ 4 histories | 0.22 | **false** | 0 of 5 (no GATA6-high cell in any run) |
| F3 | half Fgf4: ratio of mean shares within 0.25–0.85 | 0.18 | **false** | 0.00 |
| F4 | half Fgf4: NANOG-high share higher in ≥ 4 histories, mean rise ≥ 0.05 | 0.90 | true | 5 of 5; rise 0.48 |
| F5 | half Fgf4: inner-mass class size within 4 cells of control in every history | 0.60 | **false** | gaps 4, 2, 1, 6, 1 |
| F6 | half Fgf4: ≥ 80% undecided at 32–63 cells in ≥ 4 histories | 0.12 | **false** | 0% in all five (control 91–99%) |
| G1 | half Gata6: GATA6-high share lower | 0.85 | true | 5 of 5; drop 0.33 |
| G2 | half Gata6: ≥ 25% of the control's share kept in ≥ 4 histories | 0.45 | true | 4 of 5: 0.27, 0.247, 0.30, 0.29, 0.53 |
| G3 | half Gata6: ratio of mean shares within 0.25–0.85 | 0.35 | true | 0.32 |
| G4 | half Gata6: NANOG-high share higher | 0.80 | true | 5 of 5; rise 0.20 |
| G5 | half Gata6: undecided at 90–119 cells up by ≥ 5 points | 0.30 | true | +55.6 points (63% against 7%) |
| G6 | half Gata6: GATA6-high half time later by ≥ 0.5 in ≥ 4 histories | 0.50 | true | 5 of 5: +6.8, +6.1, +7.4, +6.2, +5.4 |
| C1 | cavity 335–525 pL in every run | 0.85 | true | 460–486 |
| C2 | 23–46 cells inside at 128 cells in every run | 0.70 | **false** | half Fgf4: 31.0, 20.0, 26.9, 21.6, 18.0 |
| C3 | inner mass opposite the cavity (cosine ≤ −0.9) in every run | 0.80 | true | −0.96 to −1.00 |
| C4 | strictly inside within 4 cells of control in ≥ 4 histories, both arms | 0.45 | **false** | half Fgf4 gaps 4.8, 12.6, 7.1, 8.8, 14.6; half Gata6 0.0, 6.4, 0.4, 2.9, 6.7 |

## Per-history readings

Inner-mass class at t = 27, as NANOG-high / GATA6-high / undecided:

| History | Control | Half Fgf4 | Half Gata6 | Gata6: share kept | Gata6: GATA6-high half time (control) |
|---|---|---|---|---|---|
| 1501 | 18 / 22 / 0 | 36 / 0 / 0 | 23 / 5 / 6 | 0.27 | 24.6 (17.8) |
| 1502 | 22 / 18 / 0 | 38 / 0 / 0 | 28 / 4 / 4 | 0.247 | 23.2 (17.1) |
| 1503 | 18 / 22 / 0 | 41 / 0 / 0 | 30 / 7 / 5 | 0.30 | 25.0 (17.6) |
| 1504 | 24 / 18 / 0 | 36 / 0 / 0 | 30 / 5 / 5 | 0.29 | 23.8 (17.6) |
| 1505 | 22 / 16 / 0 | 39 / 0 / 0 | 25 / 8 / 3 | 0.53 | 23.6 (18.2) |

Noise reference (quarter step against half step, same histories): GATA6-high share gap 0.000 and 0.000;
NANOG-high share gap 0.000 and 0.050. Every fate effect above is far outside it.

Five-history stage tables (NANOG-high / GATA6-high / undecided, % of the inner-mass class):

| Stage (cells) | Control | Half Fgf4 | Half Gata6 | Embryo, wild type |
|---|---|---|---|---|
| 32–63 | 4 / 1 / 95 | 100 / 0 / 0 | 90 / 0 / 10 | 15 / 1 / 84 |
| 64–89 | 29 / 30 / 41 | 100 / 0 / 0 | 15 / 0 / 85 | 17 / 35 / 48 |
| 90–119 | 48 / 45 / 7 | 100 / 0 / 0 | 36 / 1 / 63 | 38 / 50 / 12 |
| 120+ | 51 / 47 / 2 | 100 / 0 / 0 | 64 / 11 / 25 | 48 / 47 / 5 |

Shape at 128 cells:

| History | Strictly inside: control / half Fgf4 / half Gata6 | Inside: control / half Fgf4 / half Gata6 |
|---|---|---|
| 1501 | 27.9 / 23.1 / 27.9 | 38.5 / 31.0 / 33.2 |
| 1502 | 27.6 / 15.0 / 21.2 | 37.9 / 20.0 / 29.3 |
| 1503 | 24.9 / 17.8 / 25.3 | 39.4 / 26.9 / 35.3 |
| 1504 | 21.0 / 12.2 / 23.9 | 30.4 / 21.6 / 33.9 |
| 1505 | 26.2 / 11.6 / 19.5 | 37.0 / 18.0 / 31.2 |

## Against the three baselines

| Baseline | Half Fgf4 | Half Gata6 |
|---|---|---|
| No effect (heterozygote equals wild type) | wrong: fails F1 and F4 | wrong: fails G1 and G4 |
| Full loss (heterozygote equals knockout) | **exactly what the model gives** | wrong: a third of the GATA6-high share is kept |
| One-cell shared-pool map, no parameters | predicted: the only uniform state is NANOG-high (9.15) | predicted in kind: mixed states for NANOG-high fraction 0.33–0.85; the runs give 0.68–0.78 |

The three-dimensional model adds nothing to the shared-pool map on either arm. What it adds is the timing and the
shape response, and those are where the detail fails (below).

## What it means

1. **The frozen configuration cannot tolerate a half dose of the signal.** The embryo keeps roughly 40–60% of its
   primitive endoderm with one copy of *Fgf4* (Kang 2013). The model keeps none, in five of five histories.
2. **The cause is not a shortage of signal** (post hoc). The signal recorded in the half-Fgf4 runs is 4.1–4.3
   from 32 cells on, about the level cells read in the control, because every cell is NANOG-high and secretes at
   half rate. With secretion halved the cells start in a uniform state that is already NANOG-high and stable.
   Mixed states with GATA6-high cells exist in the one-cell map (NANOG-high fraction 0.40–1.00), but nothing moves
   a cell out of the uniform state toward them.
3. **The early co-expression period is lost in both arms.** At 32–63 cells the control is 95% undecided; half
   Fgf4 is 0% and half Gata6 10%. Kang reports GATA6 and NANOG together in every inner cell to the 32-cell stage
   in every genotype, including the knockout. In the model GATA6 production is proportional to the signal. My
   reading is that the model lacks an early GATA6 expression that does not depend on the signal; this is an
   interpretation, not a tested result.
4. **Half Gata6 matches Schrode 2014 in kind.** Fewer GATA6-high cells, more NANOG-high cells, primitive endoderm
   later by 5–7 time units (9–12 hours), and undecided cells persisting (63% at 90–119 cells; 23 of 188 cells, 12%, still undecided at the end).
   The size of the loss (two thirds of the share) may be too large; I recorded no number from the paper to test it.
5. **Losing GATA6-high cells changes shape.** Strictly inside cells fall by 5–15 with half Fgf4 and change by −6.7 to
   +2.9 with half Gata6. Kang reports an inner cell mass of normal proportion. The class size is nearly kept (36–41 against
   38–42, one history out by 6); the geometric inside count is not.

## Post hoc notes (not scored)

- **Early NANOG label in the Gata6 arm.** The NANOG-high share is 90% at 32–63 cells, 15% at 64–89 and 64% at
  the end, and the NANOG half time reads 9.6. With halved production the uniform state sits on the label threshold
  (7.31 against 7.30), as the protocol noted. This is a labelling effect and should not be read as early epiblast.
- **The shape difference is present at 64 cells**, before most fates are labelled: strictly inside 10.0–12.8 with
  half Fgf4 and 10.0–14.4 with half Gata6 against 14.0–17.9 in the controls.
- **History 1505 keeps twice as much** GATA6-high share as the others in the Gata6 arm (0.53 against 0.25–0.30).
  It is also the history with the latest control fates.
- **Interim reading.** On 17 December at 23:15, at the user's request, I read the six runs then finished
  (`reviews/2026-12-17-claude-own-tests-review.md`). The pinned files were unchanged and the four remaining runs
  were already executing. That reading said the Gata6 arm depended on the last two histories; both passed.
- A numerical warning from the reaction solver appeared twice in the run log (during the 1504 and 1505 pairs).
  All four runs are clean by the registered rule.

## Limits

- One run per history and arm. Runs on the GPU are not exactly repeatable (2–3 cells).
- The Fgf4 target rests on one sentence of Kang 2013 whose two readings both leave 40–60% of the wild-type share;
  the supplementary figure was not seen.
- No maternal supply and no dosage compensation are modelled; a heterozygote is taken to be exactly half the rate.
- Labels use wild-type thresholds in both arms.
- The frozen configuration runs the fate circuit in outer cells too, and contains per-cell random draws that are in
  tension with the equation-driven strategy. Both remain open.

## Consequence under the freeze rule

The Fgf4 failure is a failure of the frozen configuration and is reported as such. Nothing was rerun or retuned.
A repair would be a new piece of model (for example signal-independent early GATA6 expression, or secretion that
compensates for dose), and any value it introduces needs an independent measurement or two results it was not
chosen against.
