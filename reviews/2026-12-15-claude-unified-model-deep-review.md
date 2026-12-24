# Deep review: what is achieved, and the gaps to one model for the three coupled objectives

Claude, 15 December 2026, about 20:00. Asked by the user: "make a deep review about what we have achieved and
the gaps toward a unified model for the coupled three objectives".

Sources: the registered studies and their assessments (6 November to 13 December), the unregistered search
since 13 December (`output/benchmarks/explore-retention/`), Codex's `mouse-blastocyst-*` series, and two new
readings made for this review (section 6). Everything from the search since 13 December is exploratory: it was
tuned on histories 1313 and 1314 and has no registered confirmation yet. "History" means one run from the
zygote with one seed.

## 1. Verdict

1. **We have, for the first time, one run that shows all three objectives at once at roughly embryo scale.**
   The current best configuration (`k2/layer_combo`) gives, in five of five histories, a cavity of embryo size
   on one side, an inner mass of embryo size on the other, both fates in about equal numbers appearing at about
   the embryo's stages, and an inhibitor response that depends on stage.
2. **It is not yet a unified model. It is three modules running in the same simulation.** Signalling and
   identity are genuinely coupled and calibrated. Shape is tied to the other two only by hand-set rules, and
   identity ignores position: two thirds of the cells that take a NANOG or GATA6 label are trophectoderm-class
   cells (section 6.1).
3. **Thirteen elements of the best configuration are hand-set or fitted. Five were fitted to the same open
   embryo data they are scored against, and two more to the model readings they are judged by** (section 5). No result of the search has been tested on unseen histories
   under registration, and none on unseen data.
4. **Two links that the embryo has are missing or wrong-signed in the model.** Cavity → fate (Ryan 2019) is
   absent. Signalling → inner-mass size is absent: in the four open inhibitor litters the inner-mass share of
   the embryo rises by 10 to 20 points under the inhibitor at equal total cell number, and the model shows no
   change (section 6.2, new).

## 2. What "unified" has to mean

I use five tests. The scorecards below refer to them by letter.

- **A. One model, one parameter set, one clock**, run from the zygote, with no time switches set by hand.
- **B. Each outcome arises with the other two switched on**, on histories it was not tuned on.
- **C. Each coupling known in the embryo is present with the right sign.** Seven links among identity,
  signalling and shape (shape → identity counted twice: by position and by the cavity).
- **D. Perturbations the model was not fitted to come out right** (inhibitor at other stages, added FGF4,
  smaller cavity, cells removed).
- **E. Results survive the numerical checks**: finer time step, repeat runs, conservation.

Status in one line each: A no (section 5). B partly, exploratory only (section 4). C partly: of seven links,
three are present (one of them fitted), one is present by construction, three are missing (section 3.3).
D untested on the lead; on the frozen reference the cavity-size test came out wrong-signed and added FGF4
showed no stage dependence (embryo data closed, so unscored). E partly (section 7).

## 3. What is achieved

### 3.1 Established by registered studies

These were registered before outcomes, run once, and checked by an independent recount.

| Area | Result | Study |
| --- | --- | --- |
| Signalling | Ligand exchange between cells is conserved to 1e-12 and is the only thing fates need: block it and every cell goes NANOG in 2 units; restore it and two fates re-form. | scorecard, fate-response (7 Dec) |
| Identity | Frozen reference model matches the four open Saiz inhibitor litters at the noise floor (effect error 7.2 points, floor about 7, exposure-hours baseline 13.8). | one-clock, commitment-graded (9 Dec) |
| Identity | Division to 128 cells with inherited fates (320 of 320). | division-128 (9 Dec) |
| Hydraulics | Cavity inflow is pump-limited; a fixed pump capacity with the measured membrane permeability gives 17.33 pL/h on the embryo's clock. | inflow-limit, pump-capacity (9–10 Dec) |
| Hydraulics | One cavity forms without coarsening when the gap is 50 nm and the pump ramps over an hour or more. | nucleation-race (6 Dec) |
| Shape | A shell-law envelope gives one cavity of about 100 pL and up, to one side, in 9 of 10 histories. | shell-cavity (7 Dec) |
| Shape | Trophectoderm/inner-mass class can be read from polarity with a lag of 3 to 4 units. | trophectoderm-layer v2 (12 Dec) |

Equally useful are the routes that registered studies closed:

- Tension differences alone do not make or keep an inner mass (six studies, 10–12 Dec).
- The cavity strips inner cells in proportion to volume per cell number, and the loss does not reverse on
  draining (inner-retention-volume; Codex's deflation study).
- In the frozen reference the cavity does not change fates, and where it shifts expression the sign is opposite
  to the embryo's (lumen-sign, 11 Dec).
- With added FGF4 the frozen reference converts nearly all NANOG cells at every stage. The embryo data for
  this are closed, so it is unscored (reciprocal-forecast, 9 Dec).

### 3.2 The search since 13 December (exploratory)

About 35 batches. What each step added to the chassis:

| Step | Change | What it bought |
| --- | --- | --- |
| Retention | Hard enclosure rule off, soft seal on cavity faces, polarity lock, apolar tension 1.5, four relaxation sweeps | Inner mass survives the cavity to 128 cells |
| Compaction | Division orientation strength 0.8, inner–inner contact tension halved | Mass sits on one side, opposite the cavity |
| Fate timing | Codex's reaction clock: NANOG and GATA6 run 3× slower near balance | Fates undecided to 64 cells instead of settled at 32–36 |
| Layering | Cavity-face tension ×3 on NANOG inner cells | Two layers: NANOG deep, GATA6 lining the cavity |
| Clones | 5% unequal inheritance at division, from 32 cells | Sister cells can take different fates |
| Fate order | Ligand reading ×1.15 from t = 16 | GATA6 decides first at 64–89 cells |
| Commitment | Commitment time 0.5 instead of 8 | Late inhibitor blocks convert only part of the embryo |

### 3.3 Coupling map of the current best configuration

| Link | In the embryo | In the model | Status |
| --- | --- | --- | --- |
| Signalling → identity | FGF4 through ERK sets PrE against EPI; stage-dependent | Ligand reading sets NANOG against GATA6; commitment memory gives stage dependence | Present, calibrated |
| Identity → signalling | EPI cells secrete FGF4 | NANOG-high cells secrete | Present, but every cell takes part, trophectoderm included |
| Shape → identity | Position sets trophectoderm against inner mass; only inner cells choose EPI or PrE | Class is read from polarity but gates nothing | Missing |
| Cavity → identity | Expansion promotes PrE (Ryan 2019) | Fates identical with and without the layered mass; no cavity effect | Missing |
| Identity → shape | PrE sorts to the cavity face over about a day; inner cells cohere | Two fitted tension rules keyed to label and class; sorting is immediate | Present, fitted |
| Signalling → shape | Inhibitor raises the inner-mass share (section 6.2) | No change in inner-mass class; division schedule fixed | Missing |
| Shape → signalling | Contacts and the cavity set where FGF4 travels | Exchange follows contact areas; cavity is a ligand compartment | Present by construction; measured effect within run-to-run noise |

## 4. Scorecard of the current best configuration against the embryo

Five histories (1311–1315; 1313 and 1314 were used for tuning). Control runs unless stated. One block run
(051514_R3 on history 1315) was still running when this was written.

| Target | Embryo | Model | Verdict |
| --- | --- | --- | --- |
| Strictly inside cells at 32 cells | 11 (Niwayama 2019) | 8.5–10.0 | Close |
| Strictly inside cells at 64 cells | 22 at about 62 cells | 14.8–16.2 | Fail |
| Cavity volume at 64 cells | 149 and 244 pL (two Ryan examples, E3.5) | 198–209 pL | In range |
| Cavity volume at 128 cells | 335 and 525 pL (two Ryan examples, E4.0) | 468–486 pL | In range |
| Inner-mass number at about 128 cells | 23–46, median 39 (Saiz, 4 embryos) | class 36–44; under 10 µm² outside 32–35 | Pass |
| Inner mass on one side | yes | cosine against the cavity −0.98 to −1.00 | Pass |
| Two layers, EPI deep and PrE on the cavity | complete by about E4.5 | deep 8–22 cells, all NANOG; lining 80–100% GATA6 | Pass, but too early |
| Undecided share at 32–63 cells | 84% | 92–99% | Pass |
| NANOG / GATA6 / undecided at 64–89 cells | 17 / 35 / 48 | 29 / 34 / 37 | NANOG excess |
| Same at 90–119 cells | 38 / 50 / 12 | 43 / 49 / 7 | Pass |
| Same at 120 cells and above | 48 / 47 / 5 | 48 / 50 / 1 | Pass on average |
| Late balance in each history | — | NANOG share 0.32 to 0.59 | Wide spread |
| Fates not clonal | regulative | agreement with the 32-cell ancestor at the shuffled level in 4 of 5, three exactly at the limit | Marginal |
| Late block 032514_R4, effect on NANOG share | +0.161 | +0.186 (0.11 to 0.27) | Pass on average |
| Late block 051514_R3 | +0.231 | +0.307 on four histories (0.20 to 0.38) | Loose; +0.38 on both untuned histories |
| Early blocks (cheap base only) | +0.688 and +0.396 | +0.537 for both | Cannot fit both |
| Four-litter effect error (cheap base, five histories) | floor about 7 | 8.9 points | At the floor |

Notes on this table.

- The embryo's sorting into two layers runs from about 64 cells to beyond 128. That is my recollection of
  Plusa 2008 and Saiz 2013, not re-read today. The model sorts at once because the tension is keyed to the
  label, so the layered picture resembles a later embryo than the one it is scored against.
- The cavity ends at 486.1 pL in several runs to four figures. Inflow and outflow have balanced: the final
  volume is a stall plateau set by the envelope law, whose wall tension is not verified against a measurement.
- Late-block effects read on inner-mass-class cells only are similar: +0.19 (five histories) and +0.25 (four).

## 5. Hand-set and fitted elements

Test A fails on this list. "Fitted to scored data" means the value was chosen by looking at the same open
numbers the scorecard uses.

| Element | Value | Stands in for | Fitted to scored data |
| --- | --- | --- | --- |
| Apolar surface tension | ×1.5 from pump onset | Measured ratio (Maître 2016); the onset time is set by hand | No |
| Polarity lock | on | Stable apical domain | No |
| Hard enclosure rule | off | — (the rule froze relaxation) | No |
| Soft seal | ×100 on cavity faces at the outside | Tight junctions of the trophectoderm | No |
| Relaxation sweeps per step | 4 | Cell mobility; results depend on it (1 sweep: no layering) | No |
| Division orientation strength | 0.8 | Partial apical guidance of the spindle | Inside count at 64 cells |
| Inner–inner contact tension | ×0.5 | Inner-cell cohesion | Inside count at 64 cells |
| Reaction clock | ×3 slower within 0.4 of balance | Unknown; delays the decision | Saiz stage table |
| Ligand reading gain | ×1.15 from t = 16 | Unknown; a rise in FGF4 sensitivity at about 64 cells | Saiz stage table |
| Commitment time | 0.5 | Speed of fate locking | Two late inhibitor litters |
| Cavity-face tension on NANOG inner cells | ×3 | PrE sorting to the cavity | Layered picture |
| Unequal inheritance | 5%, from 32 cells, random per division | Unknown source of within-clone differences | Clonality reading |
| Pump onset | 32 cells | Start of fluid transport | Earlier studies |

Two of these carry a decision that is the user's. The unequal inheritance is a random draw at every division,
which is in tension with the equation-driven identity strategy set on 26 November. The gain and the clock are
time- or state-switches with no mechanism behind them.

## 6. Two new readings made for this review

Both are post hoc and unregistered.

### 6.1 Identity does not know about position

In the five control runs at 128 cells, trophectoderm-class cells carry the same labels as inner-mass-class
cells:

| History | Inner-mass class: NANOG / GATA6 / undecided | Trophectoderm class: NANOG / GATA6 / undecided |
| --- | --- | --- |
| 1311 | 17 / 18 / 1 | 42 / 46 / 4 |
| 1312 | 20 / 20 / 0 | 38 / 50 / 0 |
| 1313 | 14 / 30 / 0 | 44 / 40 / 0 |
| 1314 | 26 / 18 / 0 | 33 / 50 / 1 |
| 1315 | 22 / 16 / 0 | 42 / 48 / 0 |

The timing is the same in both classes (undecided share at 64 / 80 / 96 cells about 0.7 / 0.25 / 0.1 in each).
Under the late blocks the trophectoderm-class cells convert like the others (for example 80 NANOG / 12 GATA6
in 1311 under the R3 block).

Consequences:

- The "all cells" inhibitor score is mostly a score on trophectoderm-class cells (84–92 of 128).
- All 128 cells secrete and read the ligand. In the embryo the source is the inner mass. Earlier registered
  work showed that moving the source changes the balance in 3 of 5 histories (fgf4-source-location, 12 Dec).
- No change to the shape of the embryo can reach the fates through class, because class gates nothing.

### 6.2 The inhibitor enlarges the inner mass in the open litters; the model shows nothing

From the open calibration files only (`calibration_embryos.json`, `calibration_cells.json`, calibration
records of `split.json`; hashes checked; held-out litters not opened):

| Litter (block start) | Total cells, control → treated | Inner-mass cells, control → treated | Inner-mass share |
| --- | --- | --- | --- |
| 041114_R5 (earliest) | 108 → 107 | 28.0 → 51.3 | 0.27 → 0.47 |
| 072814_R3P | 98 → 96 | 18.7 → 34.7 | 0.19 → 0.36 |
| 032514_R4 | 97 → 103 | 29.3 → 42.3 | 0.31 → 0.41 |
| 051514_R3 | 127 → 126 | 34.0 → 48.0 | 0.26 → 0.38 |

Means of 3 or 4 embryos per arm. The direction is the same in four of four litters, at equal total cell
number, and the two earliest blocks give the largest change.

In the model the inner-mass class is unchanged by the late blocks in seven of nine runs and falls by 1 or 2
cells in the other two (36→36, 40→39, 44→44, 44→44, 38→38 under R4). The strictly inside count moves the
other way from the embryo: −9 to +1 cells under R4 and −3 to −13 under R3, because the fitted rule pushes
NANOG cells off the cavity face. Most of those changes are inside the run-to-run noise of about 6 cells.

Caveats: small cohorts; the authors' inner-mass call is their own classification, not a geometric coverage;
I have not re-read the paper for their explanation. Whatever the cause (allocation, or lineage-specific
division or death), the model has no route for it: the division schedule is fixed and there is no cell death.

## 7. Gaps, ranked by how much they block a unified model

1. **No confirmation.** Nothing since 13 December is registered. The confirmation study
   (`coupled-lead-confirmation-v1`, histories 1501–1505, 23 runs, about 11 hours) is built and checked but not
   registered. My forecasts say it will fail on the 64–89-cell NANOG excess and the 64-cell inside count, and
   the R3 late-block match now looks doubtful off the tuning histories (+0.38 on both).
2. **No unseen data.** Every target is the same open calibration set: 22 untreated embryos, 26 in the four
   inhibitor litters, two cavity examples per stage, four embryos for the inside counts. Five elements were
   fitted to it. The only blind data in hand are the held-out late Saiz litters and the FGF4-addition data,
   which are the user's to open.
3. **Identity is not gated by position** (section 6.1). This is the largest structural gap. Closing it means
   letting the trophectoderm/inner-mass class switch off the NANOG–GATA6 decision and the FGF4 source in outer
   cells, and re-tuning. It changes the Saiz calibration to an inner-mass reading, which the user reserved.
4. **Cavity → fate is absent.** The embryo's lumen promotes PrE and helps place it (Ryan 2019). The model's
   cavity is a passive ligand compartment that cells do not feel. It needs an inner-mass ligand source read at
   the cavity face, which depends on gap 3.
5. **Signalling → inner-mass size is absent** (section 6.2).
6. **Identity → shape is fitted, instantaneous, and makes a doubtful prediction.** The layering rule sorts at
   once and removes inner cells under the inhibitor, where the embryo gains inner-mass cells.
7. **Timing rests on two devices with no mechanism**: the slow zone of the clock and the gain switch at
   t = 16. A candidate that would replace the switch with geometry is ligand retention rising as the mass is
   enclosed; it has not been tested with the clock on.
8. **Fates are clonal unless a random draw is added**, and with it the result only just reaches the shuffled
   level. The embryo regulates: proportions recover after cells are added or removed (my recollection of Saiz
   2020, not re-read). No such test has been run on the lead.
9. **Inside count at 64 cells is 15–16 against 22.** Cleavage exposes inner cells and the cavity blocks their
   return; Codex's volume-hold study (reviewed today) shows the loss is tied to filling between 64 and 128
   cells, and its exposure-volume study is running now.
10. **Numerics.**
    - Identical runs diverge after 32 cells: up to 6 inside cells at 128 cells, 2 cells in fates.
    - Half the time step moved the NANOG share by up to 0.055 in older lead runs.
    - A surface crossing is flagged once in three of the five histories.
    - Four relaxation sweeps are needed for layering, and a run costs about 110 minutes.
    - Cavity pressure is about twice the embryo's at this volume (desk estimate, 13 Dec).
11. **Missing biology that the targets will need next**: cell death, unequal cell-cycle lengths, growth past
    128 cells, microlumina that coarsen (the model nucleates one pocket), cavity collapse cycles.
12. **The model is not one piece of code.** The lead is an eight-deep chain of study subclasses inside an
    exploratory runner. The last commit is 9 November; 3,233 paths are uncommitted. The README, the state
    document (20 November) and the plan (30 November) describe an older model.

## 8. Evidence quality

- **Model side.** Five histories, two of them tuned on. Run-to-run noise of about 6 inside cells is the same
  size as several of the differences the search was steered by. Pass rules of "4 of 5" have little power.
- **Data side.** The calibration noise floor (about 7 points) equals the model's error, so the inhibitor score
  cannot tell this model from a perfect one, and separates it from the exposure-hours baseline (13.8) by about
  one floor width. The stage table rests on 3 to 8 embryos per stage.
- **Blindness.** Since 13 December no forecast has been made before an outcome. The confirmation study
  restores that for histories, not for data.

## 9. Recommended order

1. **Register and run the confirmation study as agreed.** It will fix the baseline, including the expected
   failures, before anything else changes. Codex is using one slot on the same card, so it may take longer
   than 11 hours.
2. **Ablate the lead**, one element at a time at 128 cells (lock, seal, cohesion, clock, gain, layering rule,
   unequal inheritance). The aim is to shorten the list in section 5 before adding mechanisms.
3. **Build the position gate** (gap 3): class switches off the fate decision and the FGF4 source in outer
   cells. Then re-tune on the inner mass only. This one change is the precondition for gaps 4, 5 and 7.
4. **Add the cavity ligand route** (gap 4) and test its sign against Ryan 2019 with a registered forecast.
5. **Test regulation** without new data: remove or add cells at 32 cells and score the fate proportions.
6. **Freeze, then open the held-out litters once** as the blind test of test D.
7. **Consolidate and commit**: one model module with the surviving options as documented parameters, a
   reproduction test, and a README that describes it.

Decisions that are the user's: inner-mass-only scoring as the standard reading (needed for step 3); whether
the random inheritance draw stays (gap 8); when to open held-out data (step 6); committing (step 7).

## 10. Not covered or not verified

- The last block run of the three-history check (051514_R3 on 1315) had not finished; the R3 figures are for
  four histories.
- Codex's exposure-volume study (registered 18:20 today) is running and unreviewed.
- Early blocks have never been run on the full lead, only on the cheap base.
- The embryo facts marked as recollection (sorting timing, regulation) were not re-read for this review.
- I did not re-derive the registered results in section 3.1; they are quoted from their assessments.
