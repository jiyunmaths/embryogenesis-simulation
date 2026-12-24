# Reflection: the three coupled objectives, what is achieved and what is missing

Claude, 18 December 2026, about 14:30. Asked by the user: "we need to spend some time to reflect the three
coupled objectives. how much we have achieved and what are the remaining gaps".

This updates the deep review of 15 December (`reviews/2026-12-15-claude-unified-model-deep-review.md`) with
what came after it:

- the confirmation study (16 Dec);
- the step-convergence study (17 Dec);
- the freeze and the parameter ledger (17 Dec);
- Codex's held-out late-litter contest and its replication (17–18 Dec);
- Codex's cavity-deflation tests (audited 17 Dec);
- the half-dose study (18 Dec);
- the desk work of 18 Dec: the dose cliff, the circuit screen and the Simon 2020 ERK data.

No new runs were made for this note. The running `erk-spread-v1` is not read.

## 1. Bottom line

1. **The frozen configuration looks like a 128-cell blastocyst, on histories it was never tuned on, at a
   converged step.** It has:
   - one cavity of embryo volume;
   - an inner mass of embryo size on the opposite side;
   - two fates in about equal numbers at about the right stages;
   - NANOG cells deep and GATA6 cells lining the cavity.

   That holds in 5 of 5 new histories (confirmation 20 of 24 items; half step converged for shape and timing,
   14 of 17). It did not exist before 13 December.
2. **Most of that appearance is reproduced, not earned.**
   - About 20 values were chosen against the roughly 20 embryo numbers the model is scored on.
   - It was then tested on eight comparisons it was not tuned on. It passes 1 (half Gata6), ties 1 (the held-out
     late litters, no better than forecasting no effect) and fails 6.
3. **The six failures come from two roots, not six separate defects.**
   - **(a) Fate is a near-deterministic switch.** Cells read almost the same signal (0.3–1% spread against 17% in
     the embryo), so the population splits only above a sharp dose threshold, and fates lock early. This one
     cause explains:
     - half Fgf4 giving the knockout phenotype;
     - fates settling too synchronously;
     - the missing late response;
     - the need for a random inheritance draw to break clonality.
   - **(b) Shape and identity are linked only by hand-set rules.** So the embryo's couplings either do not exist
     in the model or take the sign the rule gives them: position on fate, cavity on fate, and signalling on
     inner-mass size.
4. **By objective:**
   - Signalling is the most mechanistic.
   - Shape is the most complete in appearance but the least self-generated: its symmetry breaking is seeded and
     steered by settings.
   - Identity is the most fitted.

## 2. Status by objective

The three columns:

- **Reproduced**: matches a target the model was tuned on.
- **Earned**: follows from mechanism or measurement, or passes a test the model was not tuned on.
- **Missing or wrong**: absent from the model, or contradicted by a test.

### 2.1 Shape symmetry breaking

| Reproduced | Earned | Missing or wrong |
| --- | --- | --- |
| One cavity, 476–486 pL at 128 cells (embryo 335–525); pump capacity fitted to the growth rate | Inflow is pump-limited with the measured membrane permeability (inflow-limit, pump-capacity) | **The axis is not self-generated.** A 1–3% spread in seed radius among tied contacts picks the cavity site (seed-spread-site). The soft seal and the cohesion settings put the mass opposite. |
| Inner mass opposite the cavity, cosine −0.99 to −1.0 | One cavity rather than many arises as a nucleation race between gap and pump ramp (the gap and ramp themselves were chosen) | Inside count at 64 cells: 13.5–17.5 against 22 (coarse step, as registered) |
| Inner mass of 25–40 cells at 128 cells (embryo 23–46); 21–28 strictly inside at the half step | Half step converged for shape (quarter against half: 2.2 and 1.1 cells) | No many-lumina coarsening: one pocket from the first observation |
| Two layers, NANOG deep and GATA6 lining | — | The layers come from a label-keyed tension rule (×3), so sorting is instant; the embryo sorts over about a day |
| — | — | The final volume is a stall plateau set by an unverified envelope law; pressure is about twice the embryo's |
| — | — | Fixed division schedule, no cell death, stops at 128 cells |

### 2.2 Signalling

| Reproduced | Earned | Missing or wrong |
| --- | --- | --- |
| Late blocks (two open litters): +0.20 / +0.29 against +0.16 / +0.23; commitment time fitted to them | Ligand exchange is conserved to 1e-12. It is the only input fates need: block it and every cell turns NANOG-high in two units; restore it and two fates re-form. | **Cells read nearly the same signal:** 0.3–1% spread at 60–64 cells. Embryo ERK spread is 17%, with about 6 h memory (Simon 2020). |
| Four open litters: effect error 9.9 points (noise floor about 7, exposure-hours baseline 13.8) | Early blocks convert every inner cell, as in the embryo | **Held-out late litters:** at 90–120 cells the model has 0–6 cells that can still respond, while the embryo still responds. The contest cannot separate the model (0.062) from a no-effect forecast (0.079). |
| — | — | Every cell secretes and reads FGF4, trophectoderm included; in the embryo the inner mass is the source |
| — | — | The cavity is a shared reservoir. Deflation is fate-neutral, whereas the embryo loses PrE marker (Ryan 2019). Cavity-facing cells read the same signal as the rest (4.245 against 4.256). |
| — | — | Signalling does not change inner-mass size. In the open litters the inner-mass share rises by 10–20 points under the inhibitor; in every model block run the class count stays at 40. |
| — | — | Added FGF4 converts nearly every NANOG cell at every stage, with no stage dependence (reference model; the embryo data are closed) |

### 2.3 Cell identity

| Reproduced | Earned | Missing or wrong |
| --- | --- | --- |
| Stage table: 90–119 and ≥120 cells within 10 points | **Half Gata6 passes untuned.** It keeps 0.25–0.53 of the primitive-endoderm share and delays it by 5–7 units, as Schrode 2014 reports in kind. | **Half Fgf4 gives the knockout phenotype:** 0 GATA6-high cells in 5 of 5 histories, where the embryo keeps 40–60% |
| End NANOG share of the inner mass 0.40–0.58 | Fates inherited through division (320 of 320) | 64–89 cells at the half step: NANOG 11.5 points too high |
| — | Trophectoderm/inner-mass class read from polarity, lag 3–4 units | Fates lock early: few undecided or uncommitted cells after about 100 cells |
| — | — | Fates follow lineage: agreement with the 32-cell ancestor is above the shuffled level in 4 of 5 |
| — | — | **Identity ignores position.** Trophectoderm-class cells take NANOG and GATA6 labels: two thirds of the labelled cells. The position gate is exploratory and frozen out (three fitted values). |
| — | — | Timing rests on two devices with no mechanism: a ×3 slow zone near balance and a ×1.15 gain switch at t = 16 |
| — | — | Cell-to-cell differences come from a 5% random draw at division, which conflicts with the 26 November strategy |

## 3. The seven couplings

| Link | Embryo | Model now | Since 15 Dec |
| --- | --- | --- | --- |
| Signalling → identity | FGF4/ERK sets PrE against EPI; graded | Present and calibrated, but cliff-like: half dose equals knockout | Dose cliff found (desk, then half-dose) |
| Identity → signalling | EPI cells secrete FGF4 | Present; every cell takes part, trophectoderm included | Unchanged |
| Position → identity | Only inner cells choose EPI or PrE | **Missing**; gate exploratory, frozen out | Unchanged |
| Cavity → identity | Expansion promotes PrE (Ryan 2019) | **Missing**: deflation fate-neutral; earlier reading wrong-signed | Confirmed missing (Codex, audited) |
| Identity → shape | PrE sorts to the cavity face over about a day | Fitted rule, instant; it shrinks the interior when fates go all-NANOG, opposite to the embryo | Half Fgf4 lowered the strictly inside count (12–23 against 21–28): fate does act on shape, through the rule |
| Signalling → shape (inner-mass size) | Inhibitor raises the inner-mass share | **Missing**: class count 40 in every block run | Confirmed |
| Shape → signalling | Contacts and cavity route FGF4 | Present by construction; the cavity acts as a reservoir only | Confirmed |

Two links are present as mechanism and one by construction. One is present only through a fitted rule whose
predictions are wrong-signed. Three are missing.

## 4. Against the five conditions for a unified model

| Condition | Status |
| --- | --- |
| A. One model, one parameter set, one clock, no hand-set switches | **Partly.** One frozen configuration and one clock, but two time switches (gain at t = 16, apolar tension from pump onset) and about 20 fitted values |
| B. Outcomes together, on untuned histories | **Met** for histories 1501–1505 (confirmation 20/24, half step converged) |
| C. Couplings with the right sign | **2–3 of 7** |
| D. Untuned perturbations | **1 pass, 1 tie, 6 fail** (section 5) |
| E. Numerics | **Mostly.** The half step is converged; repeat noise is 2–3 inside cells and at most one fate cell. Runs still fail occasionally on the pocket-body division fit: commitment-memory-v1, Codex's ligand-only run on 1502, and today `erk-spread-v1` control 1501 at t = 12.5. |

## 5. Comparisons the model was not tuned on

| Test | Embryo | Model | Verdict |
| --- | --- | --- | --- |
| Half Gata6 | fewer, delayed PrE | kept 0.25–0.53, 5–7 units later | **pass** |
| Held-out late Saiz litters | EPI share +0.07 at 90–120 cells | almost no responsive cells; scores no better than a no-effect forecast | **tie** (the mechanism is wrong) |
| Half Fgf4 | 40–60% of PrE kept | 0% | fail |
| Fates not clonal | regulative | lineage-following in 4 of 5 | fail |
| Inhibitor enlarges the inner mass | +10–20 points | no change | fail |
| Smaller cavity lowers PrE marker (Ryan 2019) | lower | no change | fail |
| Many lumina coarsen into one | yes | one pocket from the start | fail |
| Spread of the read signal, and how well it predicts fate | ERK spread 17%; ERK→fate AUC 0.57–0.76 | spread 0.3–1%; the grid version of the circuit gives AUC 0.88–0.95 | fail (desk comparison) |

## 6. Gaps, ranked by leverage

1. **Too little cell-to-cell variation in what cells read.** This is the root of four failures: the half-Fgf4
   knockout, synchronous fates, early locking with no late response, and the need for the inheritance draw.
   It is being tested now:
   - `erk-spread-v1` adds the measured spread (SD 0.17, memory 6.2 h) with no tuning.
   - If it rescues half Fgf4 and also explains one more result, it is adoptable under the freeze.
   - If it fails, the cliff is in the circuit itself. The circuit screen already showed that a Bessonnard-type
     circuit fails at half dose too, so structure alone is not the answer.
2. **Identity is blind to position.** Outer cells choose fates and secrete FGF4. This also closes off the cavity
   and inner-mass-size routes. The gate exists, but it can be adopted only with values from an independent
   measurement.
3. **Cavity → fate and signalling → inner-mass size have no mechanism.** Until they exist, the three objectives
   are co-simulated rather than coupled.
4. **Shape symmetry breaking is imposed, not emergent:**
   - the cavity site comes from seed noise;
   - the placement of the mass comes from the seal and cohesion settings;
   - layering comes from a label-keyed rule;
   - there is no coarsening;
   - the inside count at 64 cells is short.
5. **Timing devices without mechanism** (the slow zone and the gain switch). A measured spread might make them
   unnecessary; `erk-spread-v1` records settling time, but it does not remove them.
6. **Engineering:**
   - occasional division-fit failures;
   - about 1.5–2.5 h per run;
   - an eight-deep chain of study subclasses;
   - a month of work uncommitted;
   - a README that describes the pre-freeze search.
7. **Data:**
   - about 20 open numbers;
   - the held-out late litters, now spent;
   - one blind set left: FGF4 addition and release (the user's decision).

## 7. Suggested order

1. Score `erk-spread-v1` once when it finishes (expected tonight). Nothing is rerun.
2. Then branch on the outcome:
   - **Rescue plus a second result:** adopt the spread as a measured setting. Then test, under registration,
     whether the 5% draw and the gain switch can be removed. Removing fitted values is the direction that
     counts.
   - **No rescue:** do cheap grid or one-cell work on circuit structure first (the 18 December gating rule).
     Do no 3D run until a cheap prediction says geometry could matter.
3. Ablate the frozen configuration, cheapest checks first, to shorten the fitted list.
4. Adopt the position gate with independently fixed values. Then test a cavity → fate route against Ryan 2019,
   with a registered forecast.
5. Run the regulation test (removing or adding cells, Saiz 2020): untuned, with the cheap prediction first.
6. Spend the last blind set (FGF4 addition and release) when the user decides.
7. Consolidate the code into one module, add a reproduction test, update the README, and commit.

## 8. Decisions that are the user's

- Whether the 5% inheritance draw stays. If `erk-spread-v1` succeeds, the same question applies to its noise
  term, under the 26 November strategy.
- When to open the FGF4 addition and release data.
- Committing the month of uncommitted work.
- The archive move (not approved).

## 9. Not verified here

- Codex's late-litter replication figures are my quick, unaudited reading.
- The embryo layering timescale ("about a day") is from memory of Plusa 2008 and Saiz 2013 and was not re-read.
- I did not re-run any verifier for this note; all figures come from the assessments and audits cited.

## 10. Update, 18 December about 17:00

Asked again by the user: "now, review again how much we have achieved for the three objectives and the
remaining gaps". This section updates sections 1–7 with what arrived after 14:30:
- Codex's late-dose studies, my review of them and Codex's corrections to that review
  (`reviews/2026-12-18-claude-codex-late-dose-review.md`, section 9);
- the cavity factorial;
- an interim read of Codex's size study (3 of 5 histories);
- the resumed `erk-spread-v1` (no outcome read).

### 10.1 What changed

1. **Root (a) has two sides, not one.**
   - **Forming** primitive endoderm needs the dose × gain to exceed the cliff (0.694); half Fgf4 from the zygote
     falls below it.
   - **Keeping** it needs each cell's signal above the fold of the one-cell circuit (2.09). Commitment memory
     supplies that alone for 62 of 71 established cells, and the remaining half-dose ligand covers the rest.
   - Late half dose (100 cells on) therefore removes no established family, 71 of 71. It only moves undecided
     families, always toward NANOG: 2, 2, 0, 0 and 6 cells per history, mostly trophectoderm-class.
   - The same lock explains the late MEK under-response: the embryo's PrE falls 13.7 points at 90–120 cells,
     the model's 2.1.
   - `erk-spread-v1` adds spread to the forming side only. Even a full rescue there leaves the keeping side,
     which is set by the commitment memory, a fitted element (commitment time 0.5).
2. **Cavity → identity: still missing, and the sign question is open, not settled.**
   - Codex's factorial on fixed geometry shows the cavity acts only as a ligand store: volume cap with ligand
     kept ×1.04–1.23 GATA6; ligand removed ×0.68–0.99.
   - My "opposite to Ryan" claim is withdrawn.
   - What stands is the earlier result: live deflation is fate-neutral where the embryo loses PrE marker.
3. **New untuned test, interim: half-size embryos** (`frozen-lead-size-v1`, Codex, 4 of 8 cells kept at the
   8-cell stage; histories 1501, 1503 and 1505 of 5; not yet scored by Codex; my read,
   `reviews/2026-12-18-claude-objectives-reflection/size_interim-output.txt`):

   | History | Control at t = 27: cells, ICM, ICM share, N/G/U | Half size at t = 27 | Water (pL), control → half |
   | --- | --- | --- | --- |
   | 1501 | 128, 40, 0.31, 18/22/0 | 64, 12, 0.19, 7/5/0 | 436 → 227 |
   | 1503 | 128, 40, 0.31, 18/22/0 | 64, 8, 0.13, 4/4/0 | 460 → 246 |
   | 1505 | 128, 38, 0.30, 22/16/0 | 64, 8, 0.13, 4/4/0 | 477 → 252 |

   - Both fates form in every half-size embryo. The NANOG share of the ICM shifts by +13, +5 and −8 points
     (mean +3). With 8–12 ICM cells, one cell moves the share by 8–12 points, so this cannot resolve a 5-point
     band.
   - The ICM share falls from 0.30–0.31 to 0.13–0.19. The cavity takes about the same water per cell.
   - My forecasts from 16:20, made before any outcome:
     - "ICM share below 0.31" (0.7): **true** in 3 of 3;
     - "NANOG share within 5 points" (0.5): true for the mean, false in 2 of 3 histories.
   - Embryo comparison: I recall that reduced embryos keep both lineages, and that their EPI:PrE balance is
     regulated (Saiz 2020). I do not have the ICM share of half-size embryos to hand. Both points must be
     checked against the papers before this is scored.
4. **Numerics.**
   - Codex's size runs are clean so far (ligand residual below 1e-12, water within 0.001 pL).
   - My `erk-spread-v1` lost one run to the known division-fit fault and two to an outside kill. It is resumed
     and runs detached; the first two runs were at t ≈ 20 at 16:44. Expected to finish around midnight to 02:00.

### 10.2 Revised scorecard

**Objectives.** Unchanged in substance from section 2, with two refinements:
- identity's "fates lock early" is now quantified as a two-sided hysteresis;
- shape gains one weak positive: a half-size embryo still forms one cavity and an inner mass on its own clock.

**Couplings (section 3).** Unchanged: 2 mechanistic, 1 by construction, 1 fitted with wrong-signed
predictions, 3 missing. The cavity link is now "missing; sign untested" rather than "wrong-signed".

**Untuned comparisons (section 5), now nine:**

| Test | Verdict |
| --- | --- |
| Half Gata6 | pass |
| Half-size embryo: both fates, mean proportion within 5 points | partial pass (interim, 3 of 5; per-history spread ±13) |
| Held-out late Saiz litters | fail on mechanism (13.7 against 2.1 points); the score alone was a tie |
| Half Fgf4 | fail |
| Fates independent of lineage | fail |
| Inhibitor enlarges the inner mass | fail |
| Deflation weakens PrE marker | fail (no effect; sign untested) |
| Many lumina coarsen into one | fail |
| ERK spread and ERK→fate looseness | fail (desk) |

Not counted: late half-dose maintenance, which is a model prediction with no embryo data.

**Five conditions (section 4).** Unchanged: A partly, B met, C 2–3 of 7, D 1 pass + 1 partial of 9, E mostly.

### 10.3 Revised gap ranking

1. **Fate hysteresis** (merges the old gap 1 and the commitment part of gap 5).
   - It has two sides: too little cell-to-cell spread at formation, and a commitment memory that locks cells by
     about 100 cells.
   - The embryo is still responsive at 90–120 cells.
   - Both sides need fixing. A measured spread addresses only the first. The second needs either a slower or
     reversible memory, with values from an independent measurement, or an argument that the embryo's late
     response comes from undecided cells only. The embryo endpoints cannot yet tell which (Codex's point).
2. **Identity is blind to position.** Unchanged.
3. **Cavity → fate and signalling → inner-mass size have no mechanism.** Unchanged.
4. **Inner-mass size is not regulated.**
   - The half embryo keeps 8–12 ICM cells (share 0.13–0.19, against 0.31 in control).
   - Inner-cell number is set by the cleavage geometry and by cavity stripping, with no feedback.
   - Whether this is a failure depends on the embryo numbers, which I have not checked.
5. **Shape symmetry breaking is imposed, not emergent.** Unchanged.
6. **Engineering and data.**
   - Unchanged, plus one new lesson: background jobs must be fully detached.
   - The occasional division-fit failure remains the main numerical fault: four studies have now lost a run
     to it.

### 10.4 Next steps

Revised from section 7. The order is the same, with one insertion:
- after `erk-spread-v1` is scored, a cheap one-cell or grid test of the keeping side: how fast would
  commitment memory have to fade, or how reversible would it have to be, to give the embryo's 13.7-point late
  response without losing the half-Gata6 pass.
- Only a value from an independent measurement could then be adopted under the freeze.
