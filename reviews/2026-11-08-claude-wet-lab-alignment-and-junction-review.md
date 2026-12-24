# Whole-project review: methods, results and wet-lab alignment

Claude (Sonnet 5.5), 2026-11-08, about 11:03–11:15 EST. This is an exploratory,
unregistered review. It adds no accepted claim and no gate.

**What I read.** README, plan, the new assessments since my last review
(contact calibration through the local junction challenge), the solver modules
behind the junction work, and the saved histories and fields of the moving-junction,
moving-ternary and local-challenge studies. The N/G wet-lab panel in section 1
is the one from my 2026-11-06 review; I did not rerun it. The local challenge
finished at 11:02; its assessment landed at 11:09 while I was writing, and I read
both it and `review.json`.

**What I measured myself** (inline commands on saved data plus one scratch
continuation, listed at the end): the size of the fourth-phase effect, the time
structure of the "stationarity" failure, and whether the single-voxel seed saturates.

## Main assessment

1. **Wet-lab alignment is still narrow.** Two parts of the project touch
   experiments. The N/G circuit matches mouse ICM genetics, but mostly because it
   is adapted from published models. The compaction mechanics now use the right
   mechanism and a human tension-ratio target, but the angle match is a one-number
   calibration. Everything else in the README's "current claims" is a statement
   about the model's own mathematics.
2. **The best thing in this cycle is the change of mechanism.** Mouse and human
   compaction are driven by a rise in cell–medium surface tension through
   contractility, not by a strengthening of cell–cell adhesion (Maître 2015,
   Firmin 2024). Adhesion is still required, but it does not set the tensions. The
   old attraction law was the wrong driver and could not compact. The
   independent-tension prototype uses the right one.
3. **The last 11 hours went into the wrong question.** Seven registered studies
   since 23:45 last night (the pairwise reference plus six junction studies)
   qualify a four-phase energy against zero-growth gates. The failure they chase
   is real but physically tiny, and the repair made the junction worse by
   several measures (section 3). Biology is not a gate in any of them.
4. **The production solver still contradicts embryos**: contact angle near 3°
   against about 140°, with no inner/outer decision, no commitment and a
   transport law built from a contact estimator that overstates area by 33%.
   None of the mechanics work has reached it.

## 1. What aligns with wet-lab results and what does not

Mouse preimplantation development (E2.5–E4.5, 8 to about 120 cells) is the
comparator. Firmin 2024 is human. The model itself is generic and dimensionless.
"Inherited" means the match comes from a published model the circuit was adapted
from, so it shows a faithful implementation rather than new evidence.

### Aligned

| Model result | Wet-lab finding | Strength |
| --- | --- | --- |
| Fgf4−/− and Gata6−/− give all-N-high; FGF4 does not rescue Gata6−/− | No PrE in either null; FGF4 cannot restore it (Kang 2013, Schrode 2014) | Inherited |
| FGF4 raises G-high with dose; signal inhibition raises N-high | PrE-only with FGF4, Epi-only with MEK inhibition from the 8-cell stage (Saiz 2016) | Inherited |
| N-high share stays 0.49–0.50 from 2 to 256 cells; 4x control Epi gives 0.65–0.67 | Ratio independent of embryo size; about 60% Epi at 4x (Saiz 2016, 2020) | Inherited |
| Compensation after removing half a lineage weakens 24 h later (10–12 vs 7–9) | Response weakens with stage (Saiz 2020) | Matches |
| **Compaction is driven by independent control of free-surface and contact tension** | Cell–medium tension rises while cell–cell contact tension changes little; contractility, not adhesion, sets the surface tensions (Maître 2015, mouse; Firmin 2024, human) | New, right mechanism |
| Doublet angle 141.7° at gain 2.2132; sharp prediction 140.4° | Median measured session angle 139.3° (Firmin primary workbooks) | **By construction.** The gain comes from the same angles through force balance |
| Cells stay distinct at 4x tension (157°) | Blastomeres remain individual cells through compaction | Qualitative |
| Daughters keep the mother's class (0 of 64 change) | Nanog reporter levels mostly within 20% of the mother (Xenopoulos 2015) | Partial: the model has no partition noise |
| Polarity lowers apical tension | Apical domain lowers contractility (Maître 2016) | Sign only |

### Not aligned

| Model result | Wet-lab finding | Problem |
| --- | --- | --- |
| **Production solver: contact angle near 3°, spacing 1.02–1.07 diameters, 2.9–3.3 contacts per cell** | Angle rises to about 140° at compaction; space-filling packing 0.905 (Firmin 2024; Fischer 2020) | Contradicts compaction. The prototype that fixes it is not integrated |
| Fgf4+/− gives 32/32 N-high; Gata6+/− gives 28–29 of 32 | About 60% Epi in both (Saiz 2020) | Far too dose-sensitive |
| FGF4 rescue of Fgf4−/− is all-or-none (32 N-high at 4, 0 at 5) | Progressive dose response (Krawchuk 2013) | No graded response |
| G is zero without signal (Fgf4−/−, Nanog−/−) | Co-expression arises without FGF4; Gata6 persists in Nanog nulls (Kang 2013, Frankenberg 2011) | G wholly signal-dependent |
| Drugs flip all 32 cells at every stage; same cells return after washout | Responsiveness is lost from E3.75; treated embryos look untreated by 120–150 cells (Saiz 2016, Bessonnard 2017) | No commitment |
| Removing 100% of a lineage is repaired at every time tested | Recovery falls with stage; 100% PrE removal not restored (Saiz 2020) | Too plastic |
| G-high cells appear before N-high; class predictable at t=16.2 (AUC 1.0) | Epi progenitors first; a switching window exists (Bessonnard 2017, Kim-Yip 2025) | Wrong order, too deterministic |
| N-dependent tension 1.16 vs 0.75 | No significant tension difference between lineages; surface fluctuations, not tension, drive sorting (Yanagida 2022) | The feedback law lacks support. The registered decomposition says the J interaction is mostly contact weights |
| Contact weights from shell overlap: +33.5% area error, 64.7% retained across a one-width gap | FGF4 is secreted and diffuses (Kang 2013) | Transport has no physical contact definition. All estimators fail a sharp-contact gate |
| Gierer–Meinhardt exchange with a 27.5-fold transport ratio | No direct wet-lab counterpart; closest is FGF4–N/G signalling, already in the regulatory comparator | Mechanism unsupported |
| Relaxation takes t≈21–30 (2x) and 45–77 (1x) in the prototype; one generation is about 3 units in the production model | Compaction finishes within part of a cell cycle | **Units unmapped.** If equal, mechanics would lag division about tenfold |

### Not modelled

Inner/outer allocation (polarity, Hippo, Cdx2), trophectoderm, cavity and zona,
fluid pressure, surface fluctuations, cell-cycle asynchrony, and anything above
64 cells. These are where the experiments that discriminate between hypotheses
live: the model cannot yet be wrong in the ways the wet lab can show.

**Two reading cautions.** I could not open Maître 2015 in full; the mechanism
summary above rests on secondary accounts. For Firmin 2024 the press summaries
say contact tension stays roughly constant while cell–medium tension rises about
fourfold. The project's own primary-workbook analysis finds first-to-last fold
changes of 2.80 (free surface) and 1.49 (contact). I did not reconcile these. It
matters for the 2x and 4x branches, which assume a fixed contact tension.

## 2. Results since my last review

**Doublet calibration: closed.** All four mechanical paths pass at gain 2.2132.
The finest endpoint is 141.695°; my axisymmetric forecast was 141.615° at that
mesh, so the cheap solver predicted a 3D study to 0.1°. Contact transport fails:
no estimator passes both the known-area and positive-gap gates. This is the one
result with a direct consequence for the production model, because its exchange
conductances come from the shell-overlap estimator.

**Pairwise tension reference: passes.** This answers my previous recommendation.
It uses the asymmetric XMPF energy (Tóth, Pusztai, Gránásy) with a separate
tension per pair. The additive law could not represent its test matrix (best fit
residual 0.167). Twelve planar energies, four sharp junctions and 32 supplied-face
contacts pass.

**Moving junction campaign: six studies, one question.**

| Study (finished) | Outcome |
| --- | --- |
| Moving junction (08:12) | Numerics 8/8; physics 0/8. A seeded fourth phase grows 7.7x to a peak of 0.77% |
| Saved-field diagnostics (08:32) | Fourth-phase insertion lowers energy in 24/24 probes. Independent tangent fits cut the angle error from 9° to about 0.5° |
| Quartic barrier (08:50) | No coefficient clears the local screen |
| Ternary overlap (08:58) | alpha=1 clears the screen; high-precision audit confirms signs |
| Moving ternary (09:40) | Fails: timestep pairs 2/4, stationarity 0/8, local suppression 2/4 paths |
| Local challenge (11:02) | Fine-grid seed grows 2.69x in 0.1 time units; coarse control decays |

## 3. Why I think the junction campaign is aimed at the wrong target

All four points below come from the saved fields, not from the assessments.

**The fourth phase is physically tiny.** In the moving-junction paths the seeded
and unseeded endpoints differ in energy by −7.4e-5 to −7.5e-5 on a total of 2.09,
which is 0.0036%. The three real phases differ by at most 0.0029 anywhere, and
the ring angles by at most 0.05° (for example 83.72° vs 83.67°). The seeded and
unseeded paths fail the angle gate by the same 8.9–9.2°, which the tangent fits
later showed is a measurement-centre problem. The "growth" gate (≤1.01x) is a
hygiene gate. A consequence gate, such as the change in measured interface tension
or junction angle, would have passed.

**The repair costs more than the problem.** The old unseeded paths ended with
a phase rate near 6e-5 and a tangent-fit angle error of 0.47–0.52°. The ternary
paths have late-window maximum rates of 0.042–0.106 (the final record of the
path I inspected is 0.0074) and tangent errors of 3.8–4.2°, with the same
tangent estimator. The states are not identical (t=6,
not stationary), so this is a warning rather than a measurement. Even so, the
correction changes active-phase rates by up to 9.5 and breaks timestep agreement
on the fine grid (0.0046 against 0.002). It was chosen on frozen states.

**The "stationarity" failure is a max-norm of rare events, not a drift.** The
gate takes the largest voxel velocity. On the fine path the recorded maximum
jumps between 0.007–0.05 and spikes of 1.12 (t=1.0), 0.80 (t=2.0) and 0.48
(t=4.0). I recomputed the velocity at those saved fields. At t=1.0 322 voxels
exceed 0.1; at t=2.0, 23; at t=4.0, three. The peak voxels sit in the
junction core, where a small fraction of one phase coexists with two others (for
example fractions 0.149/0.003/0.848). These are not arithmetic artefacts: the
recomputed maxima equal the stored ones. The paired clock reproduces the t=1
and t=2 spikes but shows its third at t=3.5 instead of 4.0, so the events are
discrete and timing-sensitive. That may explain the clock-pair failure (0.0046);
I did not establish the mechanism. Under the spikes there is a slow coherent
drift: at t=6, about 22% of interior voxels move faster than 1e-3, the largest on
the phase 0|1 interface (tension 1.0), and the junction centre is still
approaching the target (distance 0.0266 at t=5, 0.0246 at t=6, energy still
falling). No gate separates these two things.

**The local challenge shows a real but transient instability at the fine grid.**
A single-voxel fourth-phase seed at the worst site grows 2.69x in 0.1 time units
at amplitudes 1e-8 and 1e-7, with identical gain at both clocks and an initial
rate of 9.76 per time unit. At the coarse grid it decays. That is clean
linear-response evidence that the corrected energy still has an unstable
direction on the fine grid. The challenge stops at 0.1, so I continued the
1e-7 seed at the same voxel from the same saved state (dt=5e-5, with an
unseeded sham). The growth does not persist:

| t after seeding | 0.1 | 0.2 | 0.3 | 0.4 | 0.5 | 0.6 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Peak fourth phase | 2.7e-7 | 6.4e-7 | 7.1e-9 | 5.3e-11 | 4.1e-13 | 2.9e-15 |

The peak rises 6.4x, then falls by eight orders of magnitude within 0.4 more time
units. The seeded-minus-sham energy never exceeds 5e-9. The assessment notes
that the maximum sits at the final time and that persistence is not established;
this continuation answers that, and the answer is decay. So the "growth"
classification reflects the 0.1-unit window. This is one seed, one site and one
state, and the junction is still moving, so it does not show that seeds are
harmless elsewhere. It is still the opposite of the runaway the gate language
implies. The assessment's proposed next step (refinement of the failing
interface) would be better preceded by this cheaper question: does any seed, at
any site or time, survive beyond a fraction of a time unit?

The coarse control's failure is a gate artefact. It fails the 5% amplitude-
independence criterion on gains of 1e-4, in a seed that has lost more than
99.98% of its amplitude, so a 30% difference there is a difference between
two numbers that are both essentially zero.

**Resolution looks adequate.** With a logistic length of 0.03, the 10–90%
interface width is about 0.13, which is 13 voxels on the fine grid and 6.6 on
the coarse grid. I would not blame lattice pinning without a test.

**The campaign's cost structure.** Each study runs in seconds to about 30 minutes
of CPU. The cost is registration, archives, reproduction scripts and prose. Since
the last commit the documentation has grown by 3,063 lines (the notebook alone by
2,200), and `plan.md` now carries about 55 lines of calibration and junction
narrative in one paragraph run (lines 66–121). Seven studies in eleven hours is faster than anyone can review.

## 4. Recommendations, in order

1. **Replace the zero-growth gate with a consequence gate.** Define the acceptable
   change in binary-interface tension, junction angle and total energy (for
   example 1% and 1°) before the next junction run. By that measure the quartic or
   even unmodified XMPF energy already passes, and the ternary correction does not.
2. **Stop the junction sequence after one decision.** Choose between the
   unmodified XMPF energy with a stated fourth-phase tolerance, or a
   formulation known not to produce absent-phase insertion. The multiphase-field
   literature has several (obstacle-type potentials, higher-order junction terms);
   I did not check which one XMPF's own derivation excludes.
3. **Use a robust stationarity measure**: the energy-dissipation rate, the
   junction-position drift, or an L2 rate, and report the maximum separately. Treat
   isolated spikes as events to count.
4. **Go to 4–8 cells next**, with the pairwise tension matrix, and measure what
   the wet lab measures: tricellular angles, contact areas, neighbour numbers,
   cell shapes at 8 cells. These are the first results that can disagree with
   embryos.
5. **Run the biology scorecard before more GPU work.** The N/G panel took 22 s in
   my review against hours for one fine GPU path. The dose, commitment and
   ordering mismatches in section 1 are cheap to repair at the circuit level.
6. **Map the mechanics time unit onto the cell cycle**, with one calibration
   against a measured compaction timescale.
7. **Label old-model results.** Anything that used shell-overlap contact weights,
   including the feedback-by-division interaction, depends on a contact
   definition that fails its accuracy gates.

## Limits

- All checks are exploratory and unregistered; I chose what to measure.
- Literature claims for the N/G rows come from my 2026-11-06 review (sources
  there). New in this review: Maître 2015 and Firmin 2024 from search summaries
  only; I did not open either paper in full.
- The cause of the discrete junction events is not established.
- The seed continuation covers one site on one saved state, run to t=0.7 and
  stopped (it was planned to t=3.0); the peak was falling by about two orders of
  magnitude per 0.1 time units when I stopped it.
- Other sessions edit this repo while I review: the local challenge finished and
  its assessment, plan, ledger and notebook changed during it. Files changed after
  about 11:12 are not reflected.

## Reproducibility

Scratch scripts and logs are outside the repo in
`/tmp/claude-1000/-home-sji-Documents-Programming-Python-embryogenesis-simulation/d6da5ff6-ed77-4658-8b36-c0887dfa4697/scratchpad/review6/`.
The seeded and sham continuations are `seed_long.py`, logs `log_seed.txt` and
`log_sham.txt`; it loads the saved `p0024` field of
`moving-ternary-stable-20261108/cases/dx0.01_seed0_dt2.5e-05`, inserts the
local-challenge amplitude at its worst voxel (39,35), and advances with the
project's `advance` at dt=5e-5. The other numbers come from `history.json` and
`fields.npz` of the moving-junction, moving-ternary and local-challenge studies,
using the project's own `velocity` and `energy_force`.

## Sources

- Maître et al. 2015, Nature Cell Biology (secondary accounts only): <https://www.sciencedaily.com/releases/2015/06/150615125250.htm>
- Firmin et al. 2024, Nature: <https://www.nature.com/articles/s41586-024-07351-x.pdf>
- Tóth, Pusztai, Gránásy, multiphase-field theory: <https://arxiv.org/abs/1508.04311>
- All N/G and ICM sources: the sources list of
  [2026-11-06-claude-biological-verification-and-acceleration.md](2026-11-06-claude-biological-verification-and-acceleration.md)
