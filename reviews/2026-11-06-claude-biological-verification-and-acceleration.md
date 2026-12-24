# Whole-project review: biological verification and how to accelerate

**Reviewer:** Claude (Opus 5.5), Claude Code session.
**Date:** 6 November 2026.
**Question:** Which results align with wet-lab findings, which do not, and how
can the project reach its objectives faster?

**Status of this document.** This is an exploratory, unregistered review. It
adds no simulation to the project, no accepted claim and no numerical gate. Mouse
preimplantation development is the comparator because it is the closest
experimental system, although the model itself is generic and dimensionless.

## Main assessment

**Only one part of the project has been checked against experiments: the
Nanog/Gata6 (N/G) circuit. Most of its matches come from the published Saiz 2020
model it was adapted from.** Those matches show a faithful implementation, not
new evidence. The 3D deformable-cell layer has no verified match yet, and its
contact mechanics contradict embryos.

The biggest delay is not GPU speed. Biology questions are being asked with the
most expensive tool, and only after a full numerical audit.

| Objective | Status | Why |
|---|---|---|
| Signaling symmetry breaking | Reached in the model | Only the N/G version maps to known biology |
| Cell identity | Not reached | Nothing commits: every cell can still be flipped at any stage |
| Shape symmetry breaking | Not reached | Compaction, the outer/inner fate decision and the lumen are all missing |

## How the checks were done

The perturbation results are new to this review and come from a CPU integration
of the project's N/G circuit:

$$
\dot N=\frac{a\,\alpha}{1+(FG/K^2)^2}-N,\qquad
\tau_G\dot G=\frac{g\,F}{1+N^2}-G,\qquad
F=s\,(q_f\,WN+F_{\rm ext}).
$$

- **Parameters:** alpha=10, K=0.9 and tau_G=0.1, as in the regulatory studies.
- **Ligand:** quasi-steady, using the amount-based kernel W built from the saved
  conductance, secretion, uptake and volume at the first complete 32-cell
  observation in control runs of histories 1201–1203.
- **Geometry:** frozen. Every cell is treated as if it were inner cell mass (ICM).
- **Baseline:** the frozen run reproduces the saved t=24 class in 32 of 32 cells
  in all three histories (16/16, 15/17, 16/16 N-high/G-high).
- **Genotypes:** Fgf4−/− is q_f=0, Fgf4+/− is q_f=0.5, Gata6−/− is g=0, Gata6+/−
  is g=0.5 and Nanog−/− is a=0. Each starts from the uniform state of that
  genotype, with the entry deviations in log N and log G kept.
- **Drugs:** signal inhibition is s<1, and FGF4 is F_ext>0.
- **Classes:** N-high is N>0.8x_M and G<G\*; G-high is N<0.2x_M and G>G\*.
- **Clock:** a model generation takes about 3.05 units (2 cells at t≈3, 32 cells
  at t≈15.3). Assuming a 12 h generation gives 1 unit ≈ 4 h. This calibration is
  my assumption, not a measured value.

Flat-interface energetics, peak phi and J checks come from
[the saved post hoc note](../docs/feedback_interaction_posthoc_checks.md).

## Where the model agrees with experiments

| Model result | Wet-lab finding | Verdict |
|---|---|---|
| Fgf4−/− and Gata6−/− give 32/32 N-high; FGF4 does not rescue Gata6−/− | Fgf4 nulls are all NANOG with no primitive endoderm (PrE) (Kang 2013); Gata6 nulls lack PrE and FGF4 does not restore it (Schrode 2014) | Matches, inherited |
| FGF4 raises G-high with dose: 7–8 N-high of 32 at F_ext=1, 0–2 at F_ext=2. Inhibition raises N-high: 17–19 at 0.9x, 32 at ≤0.6x | ICMs of only PrE with FGF4, or only epiblast (Epi) with MEK inhibition, when treated from the 8-cell stage (Saiz 2016) | Matches, inherited |
| N-high stays 0.49–0.50 from 2 to 256 cells (global kernel) | Ratio does not depend on embryo size (Saiz 2016) | Matches, inherited |
| Adding N-fixed cells pushes hosts to G-high; total N-high is 0.48–0.50 at 2x and 0.65–0.67 at 4x control Epi (global kernel) | Composition normal up to 2–4x; about 60% Epi at 4x; hosts shift towards PrE (Saiz 2020) | Matches, inherited |
| Removing half the N-high lineage at entry rebalances it (10–12 vs 12–14); about 24 h later it does so less (7–9 vs 15–16) | Response weakens with stage (Saiz 2020) | Matches |
| Removing 50% of all cells at random leaves 8 vs 7–8 | Saiz 2020's simulation finds no effect | Matches, inherited |
| Cells resolve over 4.65–5.25 units, about 19–21 h | Double-positive cells fall from 50–75% at 32–64 cells to 0–5% above 120 cells, about E3.25 to E4.0 (Saiz 2016) | Roughly; depends on my clock |
| N-high is 47–50% in saved runs; K≈0.8 gives 38–41% | About 40% Epi (Saiz 2016) | Close, tunable |
| 9 inner cells at 32 cells, 0 at 16 (hull interior) | About 11 and 3 (Morris 2010, from my earlier review) | Partly |
| Daughters keep their mother's class: 0 of 64 change | Daughter Nanog reporter levels mostly within 20% of the mother (Xenopoulos 2015) | Partly; the model has zero partition noise |
| Polarity lowers apical tension | Apical domain lowers contractility (Maître 2016, not re-read for this review) | Sign only; polarity magnitude is about 0.07 and is copied to both daughters |
| No sorting by 64 cells | Segregation starts around E3.75 (Yanagida 2022), about 90–120 cells (Saiz 2016) | Consistent, but tests nothing |

## Where the model disagrees

| Model result | Wet-lab finding | Problem |
|---|---|---|
| Fgf4+/− gives 32/32 N-high; Gata6+/− gives 28–29 of 32 (88–91%) | About 60% Epi in both (Saiz 2020). Fgf4+/− shows more NANOG and less GATA6 (Kang 2013), with no significant PrE change at E3.75 (Krawchuk 2013) | Far too sensitive to dose |
| Fgf4−/− plus FGF4 switches all-or-none: 32 N-high at F_ext=4, 0 at F_ext=5 | PrE rises progressively with dose (Krawchuk 2013) | No graded response |
| G is zero from the start in Fgf4−/− and Nanog−/− | Co-expression is established without FGF4 (Kang 2013); Gata6 is maintained in Nanog nulls (Frankenberg 2011) | G depends entirely on the signal |
| Drugs flip all 32 cells at every stage tested, to 24 units after entry; the same cells return after washout | FGF changes only progenitors; by 120–150 cells treated embryos look untreated (Saiz 2016). Responsiveness is progressively lost from E3.75 (Bessonnard 2017) | No commitment |
| Removing 100% of a lineage leaves 7–8 N-high vs 7–9 G-high at every time tested | Recovery falls with stage; tracked 100% PrE removal failed to restore composition (Saiz 2020) | Too plastic |
| G-high appears first (t=18.45: 6 N vs 15 G in history 1203, 1 vs 5 in history 1202) | Epi progenitors come first (Bessonnard 2017; Kim-Yip 2025) | Wrong order, though this depends on thresholds |
| Class is predictable at t=16.2 (AUC 1.000, histories 1202 and 1203), with no switching | A defined window of switching to secondary Epi exists (Kim-Yip 2025) | Too deterministic |
| By cell count, only 5–17% of cells are unresolved when 64 cells is reached | 50–75% double-positive at 32–64 cells, 25–50% at 64–90 cells (Saiz 2016) | Ahead by count, because the supplied wave stretches 32→64 over about 1.7 generations |
| N-dependent tension is 1.16 vs 0.75; flat-interface affinity ratio is about 1.00 and favours G–G | No significant tension difference; affinity ratio 0.79±0.04, favouring Epi; static differences are insufficient (Yanagida 2022) | Feedback law lacks support |
| α≈1 (contact angle about 3°); spacing is 1.02–1.07 diameters at t=24, against 0.905 for space-filling packing; 2.9–3.3 contacts per cell | Contact angle rises from about 80° to about 150° (Firmin 2024); the highest-NANOG cells have about 9 neighbours (Fischer 2020) | Contradicts compaction |
| Older activator–inhibitor model uses conservative exchange with a 27.5-fold transport ratio | The signal is secreted FGF4 (Kang 2013); Cx43-null embryos develop normally (from my earlier review) | Wrong mechanism |

**Not settled.** Same-class share among six neighbours is 0.615 (p=0.008) in
history 1203 and 0.474–0.479 in histories 1201 and 1202, with or without
feedback. Fischer 2020 reports GATA6 clustering by level and only weak NANOG
correlation, so one comparison cannot decide this. BlastoSPIM-style cell tracks
with fate markers would be needed.

**Not modelled.** The outer/inner decision through polarity and Hippo, N/G
restricted to the ICM, surface fluctuations (the sorting mechanism Yanagida 2022
proposes), the lumen and the zona.

## How to accelerate

### Do now, on CPU or at small scale

1. **Screen biology first.** The whole perturbation panel took 22 s, against about
   2.7 h for one fine GPU path (102,400 steps at about 95 ms per step). Keep the
   panel as a scorecard for every model version. Spend GPU time only on candidates
   that pass.
2. **Refit the circuit.** I searched 800 parameter sets across 15 conditions:
   12,000 simulated populations in 119 s. The search varied K, the exponents,
   FGF-independent G production and cell-to-cell signal sensitivity.
   - The error against 8 phenotype targets fell from 3.44 to 0.87. K=0.8 alone
     gives 2.65.
   - The best set gives wild type 0.39, Fgf4+/− 0.59 and Gata6+/− 0.48 N-high, with
     a graded FGF4 response in Fgf4−/−.
   - This shows feasibility only. It relies on large cell-to-cell variation near
     the search limit (0.46 of 0.5), still misses the Gata6+/− target of 0.60, and
     has no held-out data.
   - Next, add a commitment variable and hold out the ablation, chimera and
     stage-response data as tests.
   - Add partition noise near the measured size. At SD 0.1, sisters share a class
     65–85% of the time while N-high stays at 0.47–0.51.
3. **Compare geometry with BlastoSPIM.** This public dataset has nuclei from the
   8-cell stage to over 100 cells. It can provide spacing, inner fraction and
   division timing with no new simulation. For example, the median nearest-neighbour
   nuclear surface distance falls from 6.0 µm at 16 cells to 2.9 µm at 32 and 1.8 µm
   at 64.
4. **Fix contact mechanics on 2–8 cells before any more long runs.** Measure
   contact angles against the embryo range, then register a recalibration. This
   remains my top scientific recommendation.

### Build next

5. **A soft-sphere surrogate.** Saiz 2020 used a soft-sphere agent model to reach
   blastocyst stages. Allocation here does not need phase-field geometry, and the
   key experiments happen at 50–150 cells, which the current grid cannot represent.
   It would also supply the "qualified surrogate" that plan step 7 assumes and plan
   step 4 says does not exist. Keep the phase-field solver for questions about shape.
6. **Per-cell grids with interface width scaled to cell size.** At 64 cells:
   - Each cell's box is about 3.7% of the grid (phi>0.001).
   - A cell is only 10.7 voxels across, with ε/R=0.42 and peak phi about 0.73.
   - Grid-wide kernels made up at least 89% of an older 16-cell profile.

   My estimate is 5–10x overall. Scaling ε with cell size keeps voxels per cell
   constant, which is what makes 128 or more cells possible.
7. **Two numerical tiers.** Screen with one clock and no CPU references, then run
   today's full audit only to confirm. The earlier regulatory-mechanics study passed
   at dt=0.001875/0.0009375, against 0.000234375 now, which suggests about 4–8x. The
   explicit interface-diffusion limit is about 110x above the current dt, but the
   older coarse-clock failure in history 1103 means this must be re-checked.

Together, items 6 and 7 could take one path from about 2.7 h to 2–8 minutes, so 200
paths in about 7–27 h. That is an estimate and needs checking against saved runs.

### Stop doing

- Adding histories for the feedback-by-division interaction J. Its registered
  decomposition already attributes it to contact weights, and the same cell-level
  Moran shift (+0.058 to +0.063) appears in all three zygote comparisons.
- Leading the README and plan with the older activator–inhibitor model.

I would also name mouse 8 to about 120 cells as the explicit comparator. The plan
and README currently link neither literature gap review.

### Order for adding biology

1. Refit the circuit with noise and commitment.
2. Add the outer/inner decision from exposure, and run N/G only in inner cells.
3. Recalibrate compaction mechanics.
4. Add surface fluctuations for sorting.
5. Add the lumen last.

### The cue study running at the time of this review

`docs/moving_identity_cue.md` tests an opposing ligand cue during moving
development. This panel suggests the cells will flip and then revert, because
nothing commits. Check its frozen arm before expanding the moving arms. This is a
prediction from a simpler setup, not a result of that study.

## Limits

- All checks here are exploratory, use frozen geometry and quasi-steady ligand, and
  are not registered. Comparisons are uncorrected and the targets were chosen by me.
- Treating all 32 cells as ICM is a large simplification: real ICMs are much smaller
  and sit beside trophectoderm. Real ablated cells also leave debris and space. With
  retained extracellular space, removing all N-high cells gives 10–15 N-high vs 1–6
  G-high instead of a balanced result.
- The exact return of the same cells after washout partly reflects a deterministic
  model keeping very small differences. I could not confirm whether Bessonnard 2017
  reports a washout, so that detail has no direct experimental comparison here.
- Papers I could not open in full for this review: Frankenberg 2011 and Morris 2010.
  Those claims rest on abstracts or my earlier review. Yamanaka 2010, Stanoev 2021
  and Maître 2015 also could not be opened and are not relied on for numbers. For
  several others I read only part of the full text.
- Interior-cell counts use a convex hull, which is a rough proxy. At 64 cells it
  gives 37–41 interior cells, which I do not treat as a valid comparison.
- The acceleration figures are estimates except the measured CPU timings.

## Corrections to my earlier reviews

- I overstated near-global signaling as a defect. FGF4 mainly couples first and
  second neighbours (Raina 2021), which spans much of a small ICM, and Saiz 2020 found
  global coupling does not change the outcome qualitatively.
- "About 9 neighbours" applies to the highest-NANOG cells, not all cells.
- Gap G8 in `docs/experimental_literature_gaps.md` says Moran's I stays negative in
  every context. That line is out of date and remains unedited at the user's choice.

## Reproducibility

The new scripts and logs were in this session's temporary folder and are not saved in
the repository, so they may be lost:
`/tmp/claude-1000/-home-sji-Documents-Programming-Python-embryogenesis-simulation/d6da5ff6-ed77-4658-8b36-c0887dfa4697/scratchpad/review3/`.
The section "How the checks were done" gives enough detail to rebuild them. The earlier
post hoc checks are saved in
`archive/study-reviews/2026-11-06-feedback-interaction-posthoc/`.

## Sources

- Saiz et al. 2016, Nature Communications: <https://pmc.ncbi.nlm.nih.gov/articles/PMC5120222>
- Saiz et al. 2020, eLife: <https://elifesciences.org/articles/56079>
- Kang et al. 2013, Development: <https://pubmed.ncbi.nlm.nih.gov/23193166/>
- Krawchuk et al. 2013, Developmental Biology, record: <https://www.informatics.jax.org/assay/MGI:6752540>
- Krawchuk et al. 2013, summary: <https://peeref.com/works/8910984>
- Schrode et al. 2014, Developmental Cell: <https://pmc.ncbi.nlm.nih.gov/articles/PMC4103658>
- Frankenberg et al. 2011, Developmental Cell, abstract record: <https://research.pasteur.fr/en/b/DQL>
- Bessonnard et al. 2017, Scientific Reports: <https://pmc.ncbi.nlm.nih.gov/articles/PMC5612930>
- Xenopoulos et al. 2015, Cell Reports: <https://pmc.ncbi.nlm.nih.gov/articles/PMC4560681>
- Kim-Yip et al. 2025, Current Biology: <https://collaborate.princeton.edu/en/publications/live-imaging-endogenous-transcription-factor-dynamics-reveals-mec-2/>
- Yanagida et al. 2022, Cell: <https://pmc.ncbi.nlm.nih.gov/articles/PMC8896887>
- Fischer et al. 2020, PLoS ONE: <https://pmc.ncbi.nlm.nih.gov/articles/PMC7228118>
- Raina et al. 2021, Development: <https://www.ncbi.nlm.nih.gov/pmc/articles/PMC8602943/>
- Firmin et al. 2024, Nature: <https://www.nature.com/articles/s41586-024-07351-x.pdf>
- Firmin et al. 2024, author interview: <https://thenode.biologists.com/when-a-medical-doctor-steps-into-a-developmental-biology-lab-to-study-the-mechanics-of-human-embryo-development/research/>
- Nunley et al. 2024, Development (BlastoSPIM): <https://www.ncbi.nlm.nih.gov/pmc/articles/PMC11574361/>
- Cx43-null embryos: <https://pubmed.ncbi.nlm.nih.gov/11967204/>
