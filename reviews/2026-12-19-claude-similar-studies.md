# Studies similar to ours — literature review

Claude session, 19 December 2026, evening. Desk work: no runs, no model changes.
Written after the user stopped further testing (`gene-rate-scale-v1` halted at 8 of 15 runs).

## Bottom line

1. **Our three-objective design is not unoccupied.** Two published models already span
   identity + signalling + 3D mechanics + a cavity in one simulation: Krupinski et al.
   (2011) and Cang et al. (2021). Cang runs 1 cell to 128 cells with two gene networks,
   Fgf4/Fgfr2 to Erk, zona confinement and cavity formation. Any claim that this
   combination is new is wrong and should be dropped from our framing.
2. **What is unoccupied is the cavity's physics.** In every model that has both fates and
   a cavity, the cavity is *imposed*: a growing sphere (Krupinski), an enlarging inner
   region (Honda), an external force (Cang), or a static compartment (Sokolowski). The
   hydro-osmotic cavity models (Le Verge-Serandour & Turlier; Dumortier) carry no fate
   circuit at all. **Nobody has coupled a physically grown, off-centre cavity to the
   NANOG/GATA6 circuit.** That is the part of our model with no precedent.
3. **Our nearest neighbour appeared three months ago** and names our model's distinctive
   content as its own future work. Ollertz, Munoz-Descalzo & Fischer (bioRxiv, 1 Sep 2026)
   build a 3D agent-based ICM model with the same gene circuit, a distance-decaying signal,
   division, differential adhesion tied to continuous NANOG/GATA6 levels, and a plasticity
   cut-off — scored with **Moran's index on a Delaunay cell graph**, the same statistic and
   the same graph construction we used today. Their closing paragraph says that adding the
   trophectoderm and the blastocoel would let the model be compared with the data directly.
   We have both.
4. **Their model fails in the same direction ours does.** Their signalling-only model
   reaches the right Moran's index with the cell types in the wrong spatial order, and
   their own text is internally inconsistent about which marker ends up outside. Our
   reversed NANOG/GATA6 clustering asymmetry (scored this evening) is an instance of a
   failure mode that the nearest published model also has. It is a real gap, not our bug.
5. **A methodological warning they share with us:** they compare raw Moran's indices
   between model aggregates of 300 cells and embryos with ICMs of ~22-42 cells. E[I] =
   -1/(n-1) under randomisation, so that comparison carries an uncorrected offset of up to
   ~0.045. Our own correction applies to their table too.

## 1. How "similar to ours" was scored

Our project is three coupled objectives in one 3D simulation: cell identity
(NANOG/GATA6), signalling (FGF4/ERK as a spatial field), and shape symmetry breaking
(an off-centre cavity), with a trophectoderm/ICM layer. So each study is scored on five
axes:

| axis | meaning |
|---|---|
| **I** | an explicit NANOG/GATA6 (or Oct4/Cdx2) identity circuit |
| **S** | FGF4/ERK signalling resolved in space, not a lumped parameter |
| **C** | a cavity/lumen whose size or position follows from physics |
| **3D** | three-dimensional, mechanically simulated cells |
| **TE** | trophectoderm as a distinct compartment |

`y` = present, `imposed` = present but put in by hand, `-` = absent.

## 2. The comparison table

| # | study | I | S | C | 3D | TE | what it is |
|---|---|---|---|---|---|---|---|
| 1 | Bessonnard et al. 2014, *Development* 141:3637 | y | lumped | - | - | - | tristable NANOG/GATA6/ERK ODE circuit; the ancestor of our `regulation.py` |
| 2 | Tosenberger et al. 2017, *npj Syst Biol Appl* 3:16 | y | y | - | y | - | 3D multiscale: GRN inside cells, signalling outside, division and movement; salt-and-pepper Epi/PrE |
| 3 | Saiz et al. 2020, *eLife* 9:e56079 | y | y | - | y (spheres) | - | experiment + model; lineage size feeds back on fate choice; **our calibration benchmark** |
| 4 | Stanoev, Schroeter & Koseska 2021, *Development* (10.1242/dev.197608) | y | y | - | - | - | fates arise from cell-cell communication (inhomogeneous steady state), not single-cell multistability; ratio is intrinsic; subcritical, so cell number triggers it |
| 5 | Fischer et al. 2023, *iScience* 26(11):108106 | y | y (distance-decaying) | - | y (positions) | - | 721 embryos + ODE model; nearest-neighbour signalling refuted; **the Moran benchmark we scored today** |
| 6 | Schardt & Fischer, *Sci Rep* (10.1038/s41598-020-80141-3) | switch | - | - | y | - | 3D agent-based spheroid; clustering from fate heredity + division alone |
| 7 | **Ollertz, Munoz-Descalzo & Fischer 2026, bioRxiv 10.64898/2026.09.01.748504** | y | y (range parameter) | - | y | - | **nearest neighbour** — see section 5 |
| 8 | Ramirez-Sierra & Sokolowski 2024, *PLoS Comput Biol* 20(11):e1012473 | y | y (spatial-stochastic) | - | - (2D lattice) | - | simulation-based inference of the NANOG/GATA6/FGF4 circuit; explicitly excludes tissue forces |
| 9 | Ramirez-Sierra & Sokolowski 2025, arXiv:2505.23650 | y | y | static compartment | - (2D projection) | sink | lumen as an FGF4 source and TE as an embryo-wide sink; 26 fitted parameters |
| 10 | **Krupinski, Chickarmane & Peterson 2011, *PLoS Comput Biol* 7(5):e1001128** | y (Oct4/Cdx2/Nanog/Gata6) | - | imposed | y (elastic spheres) | y | **spans all three**: GRN feeds back on adhesion and division plane; blastocoel is a slowly expanding sphere, 20-30% of the embryo |
| 11 | **Cang et al. 2021, *PLoS Comput Biol* 17(3):e1008571** | y (two networks) | y (Fgf4/Fgfr2 to Erk) | imposed (external force) | y (subcellular elements) | y | **spans all three**: 1 to 128 cells, zona confinement, Eph/Ephrin adhesion from scRNA-seq; blastocoel hydrodynamics not modelled |
| 12 | Nissen et al. 2017, *PLoS Biol* (10.1371/journal.pbio.2000737) | rules | rule | - | - (2D off-lattice) | y | four rules — polarity, FGF4 signalling, differential adhesion, apoptosis — generate a blastocyst |
| 13 | Honda et al. 2008, *Development* 135(8):1407 | - | - | imposed | y (3D vertex) | y | mechanically equivalent cells + an enlarged inner cavity give inner/outer populations; an ellipsoidal zona sets the axis |
| 14 | Yanagida et al. 2022, *Cell* 185(5):777 | - | - | - | y (force-based, CS3D) | - | surface *fluctuations*, not static tension, sort EPI from PrE; 10-50 cells |
| 15 | Dumortier et al. 2019, *Science* 365(6452):465 | - | - | **y** | experiment + coarse model | y | hydraulic fracturing into hundreds of microlumens, then coarsening; **sets the first axis** |
| 16 | **Le Verge-Serandour & Turlier 2021, *PLoS Comput Biol* 17(9):e1009333** | - | - | **y** | 1D chain | y (pumps) | **our cavity's theoretical ancestor**: hydro-osmotic coarsening; pumping prevents collapse and biases position |
| 17 | Chan et al. 2019, *Nature* 571:112 | fate readout | - | **y** | experiment + theory | y | hydraulically gated oscillations set embryo size; lumen pressure changes TE division and cell allocation |
| 18 | Le Guillou et al. 2009 | - | - | ? | y | y | 3D mechanical model of the early mammalian embryo (cited by the review; not read) |
| 19 | Cockerell et al. 2023, *Stem Cell Reports* 18(1):26 | — | — | — | — | — | **review** of biophysical models; explicitly excludes GRN modelling from its scope |

Row 2 (Tosenberger) and rows 3-7 come from search summaries and, for rows 5 and 7, from
full text. Rows 10, 11, 9 were read in part. Rows 13, 14, 18 rest on abstracts and the
review's citations only.

## 3. The three families, and the hole between them

**Family A — the circuit without the shape** (rows 1, 3, 4, 5, 8). This is where our
identity work lives, and it is crowded and well calibrated. These models settle the
NANOG/GATA6 question in isolation and are scored against real embryos. Three results
there are directly load-bearing for us: Saiz's lineage-size coupling (our benchmark),
Fischer's refutation of nearest-neighbour signalling (which our near-global field already
satisfies), and Stanoev's claim that the fates are a property of the communicating
population rather than of the single cell — which is exactly what our kernel-spectrum
result found when the mu=0 mode turned out to break symmetry cell-autonomously.

**Family B — the shape without the circuit** (rows 13, 14, 15, 16, 17). This is where our
cavity work lives. It is also crowded, and it is *more physical than ours*: Le
Verge-Serandour & Turlier solve a hydro-osmotic chain with explicit pumping; Dumortier
measured the microlumen coarsening our pocket-body module imitates. None of them carries a
gene circuit.

**Family C — fate plus mechanics, no cavity** (rows 2, 6, 7, 12). Division, adhesion and
sorting, scored against spatial statistics.

**The hole is between A and B.** Fate models have no cavity physics; cavity models have
no fates. The two studies that bridge them (rows 10, 11) bridge them by *imposing* the
cavity, which means neither can ask whether the cavity does anything to the fates — the
question our `cavity-identity-v1`, `cavity-ligand-compartment-v1`, `lumen-sign-v1` and
`early-cavity-v1` studies were built to ask.

## 4. The two that span all three, and why they do not close the hole

**Krupinski et al. 2011.** 3D elastic spheres, Voronoi neighbours, zona as a static
elastic barrier, division either symmetric-random or polarised-asymmetric. The gene
network (Chickarmane-type Oct4/Cdx2 plus Nanog/Gata6 antagonism) feeds back on *adhesion
strength* and *division plane* — so gene-to-mechanics coupling is present, which is more
than most. But: the blastocoel is a slowly expanding spherical region inside the ICM,
growing to 20-30% of the embryo by a rule the paper puts in by hand; blastocoel pressure
enters the equation of motion as an external term; and **FGF4/ERK is not modelled at all**
(the introduction mentions FGF only as a possible homing cue). The authors also state they
cannot reproduce the observed inner-to-outer cell ratio with this approach — the same
inner-mass retention problem that consumed our 10-13 December studies.

**Cang et al. 2021.** The closest thing to our model in the literature. 3D subcellular
element cells, zona confinement, selective adhesion, cell division, cavity formation; two
ODE networks (Oct4/Cdx2 for TE/ICM, Nanog/Gata6 + Fgf4/Fgfr2/Erk for Epi/PrE);
scRNA-seq-informed parameters; **1 cell to 128 cells**; synchronous divisions to 32 cells
then a uniform random cell-cycle window, which is close to our own `division_schedule`.
Two mechanisms carry their result: an EphA4/EphrinB2 adhesion score binarised from
expression, switched on at the 64-cell stage, and Fgf signalling that must be attenuated
before the late 128-cell stage. They score with a loss score (0 perfect, ~1 for random)
on ICM positions, and report a final ratio near 40% Nanog+ / 60% Gata6+ with **0%
double-positive**.

Two things follow for us. First, their 0% double-positive endpoint means the progenitor
stage is not something their model holds either — our DP measurement (0.87-0.95 of ICM
cells at 32-64 cells, falling to 0.00-0.15 by 90-119) is, if anything, better. Second,
**their cavity is an external force and blastocoel hydrodynamics are absent**, so the one
thing our model does that theirs does not is precisely the water.

## 5. The nearest neighbour: Ollertz, Munoz-Descalzo & Fischer 2026

bioRxiv 10.64898/2026.09.01.748504, posted 1 September 2026, not peer reviewed. Full text
read. This is the study closest to ours and it should be read in full by the project.

**Model.** Agent-based centroid model; cells are spheres with a centroid and a radius;
logistic radius growth; division probability rises with radius; volume halved at division;
motion is Brownian plus a Morse-potential pair force. Aggregates run from 5 cells to 300
cells (or a fixed 300-cell aggregate with positions frozen, their Model A). **ICM only** —
no trophectoderm, no blastocoel.

**Circuit.** Two factors U (NANOG) and V (GATA6) with mutual inhibition and
auto-activation; a signal S produced in proportion to U that activates V and inhibits U in
*other* cells. **Autocrine signalling is explicitly excluded.** Four single-cell steady
states, including an equal-levels one.

**Signal range.** A dispersion parameter q in (0,1): q near 0 reaches only graph
neighbours, q near 1 distributes the signal equally to every cell but the sender. The
neighbourhood is a **Delaunay triangulation of cell centres with every edge longer than
the sum of the two radii deleted** — the same construction as our Moran scoring. All
emitted signal is absorbed by other cells; they note this fixes an emission/absorption
imbalance in their earlier model.

**Sorting.** Differential adhesion through a Morse potential whose depth depends on the
*continuous* U and V levels, giving the affinity order UU > UV > VV. This is their stated
advance over earlier models, which assign discrete adhesion values after fixing the cell
type.

**Plasticity.** A cut-off c: when U or V falls below c it is set to zero and the cell is
locked. Raising c locks fates sooner. They say translating c into biology is difficult and
scan it widely.

**Results, in Moran's index.**

| model | content | Moran's I |
|---|---|---|
| A | signalling only, fixed 300-cell aggregate | -0.2 at q=0.1 rising to 0.4 at q=0.9; most of the rise by q=0.7; **very low variance** |
| B | + cell division | **~0 at every q** |
| C | + sorting | same as B up to q=0.7; jumps at q>=0.8; max 0.6 at q=0.9; large variance |
| C2 | sorting only, no circuit | same as C at q=0.9 but much smaller variance |
| D | + plasticity cut-off | highest; at q=0.9 almost independent of c |

**Their experimental targets** (their own earlier measurements):

| stage | Moran's I (NANOG) |
|---|---|
| early blastocyst | median -0.02, Q1 -0.07, Q3 0.03 |
| mid blastocyst | median -0.02, Q1 -0.07, Q3 0.05 |
| late blastocyst | median 0.22, Q1 0.06, Q3 0.37, range -0.17 to 0.62 |
| late ICM organoids | median 0.24, Q1 0.18, Q3 0.31, range 0.009 to 0.41 |

**Their two regimes.** (i) long-range signalling and sorting acting at the same time;
(ii) short-range signalling followed by sorting, the timing set by declining plasticity.
They judge (ii) more consistent with the late blastocyst, and note (i) may still hold
early. Their stated problem with (i) is that FGF/MAPK is known to act over a short range,
so long-range signalling would need another pathway or a transport mechanism
(cytonemes, vesicles, ECM-mediated diffusion, mRNA decay) that is not established.

**What they say is missing.** Adding the trophectoderm and the blastocoel, for direct
comparison with the available data. Replacing the centroid model with a vertex model for
cell shape. Time-series data on ICM organoids with tracked cells, which does not exist.

## 6. What this does to today's Moran result

Four things, and they matter more than the review's catalogue.

1. **The statistic and the graph are the same.** They build the cell graph by Delaunay
   triangulation and cut edges longer than the sum of the radii. Our `induced_30um`
   primary variant cuts at a fixed 30 um instead. These are close but not identical, and
   a future comparison should use their rule, since their experimental quartiles were
   computed with it.
2. **Their raw-index comparison has the same n-confound we found.** They compare 300-cell
   model aggregates against ICMs of ~22-42 cells using raw I. With E[I] = -1/(n-1), the
   null alone differs by about 0.045 between those sizes. Their conclusions are mostly
   about *trends* in q and c, which the offset does not threaten, but the overlap claims
   against experimental interquartile ranges do inherit it.
3. **Their Model A reproduces our failure mode.** Signalling alone reaches an
   experimentally plausible Moran's index *with the cell types in the wrong spatial
   order*, and they say plainly that Moran's index does not see the order. Our result —
   the model clusters GATA6 and leaves NANOG near random, the embryo does the reverse —
   is the marker-resolved version of the same complaint. Their own text swaps the U/V
   labels between Methods and Discussion, so the direction of their inversion should be
   checked against their figures before we cite it.
4. **Their Model B is a warning about our division schedule.** Adding cell division drove
   Moran's index to ~0 at *every* signalling range. We have division, and we measured
   late-stage positives of +0.000 to +0.219. That our late values are not zero is worth
   something; that our mid values sit near the null may be division doing to us what it
   did to them.

## 7. What is genuinely unoccupied

1. **A cavity whose size and position follow from water, coupled to the fate circuit.**
   No published model has this. Ours does: `shell-cavity-v1` grew one ~100 pL cavity to
   one side in 9 of 10 histories, and `cavity-identity-v1` / `cavity-ligand-compartment-v1`
   asked what it does to fates (answer so far: almost nothing unless ligand decays at the
   tissue rate).
2. **A closed ligand budget across cells, cavity and trophectoderm.** Sokolowski's 2025
   model has the compartments but as static reservoirs with fitted escape times; ours has
   secretion, uptake, decay and exchange with a measured conductance argument.
3. **Circuit time fixed by a measurement rather than fitted.** The 0.4822 factor from
   NANOG's 2.3 h half-life is, as far as these searches go, not something anyone else has
   imposed. Sokolowski fits 26 parameters; Cang takes parameters from transcriptomics;
   Ollertz says the plasticity cut-off is hard to translate into biology.
4. **Pre-registered forecasts with a fixed reading rule.** None of these studies registers
   predictions before running. This is a methodological difference, not a scientific one,
   but it is the reason our failures are usable.

## 8. What this changes for us, ranked

1. **Stop claiming the three-objective coupling is novel.** Cang et al. 2021 did it in
   2021, to 128 cells. Our claim must be narrower and is still real: the cavity as
   hydro-osmotic physics rather than an imposed region, and the ligand budget that goes
   with it.
2. ~~**Read Ollertz et al. in full and adopt their graph rule.**~~ **AMENDED the same
   evening, after re-scoring** (`reviews/2026-12-19-claude-moran-ollertz-posthoc/`). This
   was wrong on a fact: their radius-sum rule builds their *model's* graph, but the
   **experimental** quartiles they compare against come from their group's embryo papers,
   which use the Fischer cell-graph pipeline with a fixed distance cutoff — the rule our
   registered `induced_30um` variant already uses. Their rule also assumes cells are
   spheres with gaps; ours are space-filling power-diagram compartments, so it deletes real
   contacts (mean ICM degree falls from 8.6-9.6 to 2.1-3.3). Keep `induced_30um` as
   primary; the real improvement is to save the model's own power-diagram face adjacency
   and score on that. Reading the paper in full still stands.
3. **Score with the null subtracted, and say so.** Section 6.2 above is a correction that
   applies to the nearest published model too. It is worth stating in anything we write.
4. **The reversed marker asymmetry is a field-level gap, not only ours.** Their
   signalling-only model inverts the arrangement as well. Whatever fixes it in our model
   is publishable in its own right.
5. **Test what their model cannot.** Their stated obstacle to regime (i) is that FGF/MAPK
   is short-range. Our kernel spectrum says our field is well-mixed to 0.3% (mu_min
   0.0032) — i.e. we are *already* running their long-range regime, and we have the
   trophectoderm and cavity they lack. The question they cannot ask and we can is whether
   a cavity that dilutes and redistributes ligand supplies the long range their regime (i)
   needs without inventing cytonemes.

## 9. What I did not check

- Tosenberger et al. 2017, Le Guillou et al. 2009, Honda et al. 2008, Giammona & Campas
  2021 and Yanagida et al. 2022 were not read in full; their rows rest on abstracts and on
  the Cockerell review's citations.
- The Cockerell review's middle section (model families and the existing-model survey)
  could not be retrieved verbatim; only its introduction, the model-family figure legend,
  the blastocoel overview and the reference list were verified.
- Krupinski's and Cang's Methods and supplements were not read, so their cavity rules and
  force laws are known only from the main text.
- De Mot et al. 2016 is in the project's own notes but was not re-verified today and is
  left out of the table.
- No search was run for human embryo, blastoid or non-mouse models, or for the
  post-implantation literature.
- I did not check whether Ollertz et al. has since been peer reviewed or published.

## Sources

- [Ollertz, Munoz-Descalzo & Fischer 2026, bioRxiv](https://www.biorxiv.org/content/10.64898/2026.09.01.748504v1.full)
- [Fischer et al. 2023, iScience 26(11):108106](https://doaj.org/article/4e6d628a679d46d4b62e3ace3718c178)
- [Cang et al. 2021, PLoS Comput Biol 17(3):e1008571](https://pmc.ncbi.nlm.nih.gov/articles/PMC7971879/)
- [Krupinski, Chickarmane & Peterson 2011, PLoS Comput Biol 7(5):e1001128](https://journals.plos.org/ploscompbiol/article?id=10.1371/journal.pcbi.1001128)
- [Cockerell et al. 2023, Stem Cell Reports 18(1):26-46](https://pmc.ncbi.nlm.nih.gov/articles/PMC9860129/)
- [Ramirez-Sierra & Sokolowski 2025, arXiv:2505.23650](https://arxiv.org/abs/2505.23650)
- [Ramirez-Sierra & Sokolowski 2024, PLoS Comput Biol 20(11):e1012473](https://pmc.ncbi.nlm.nih.gov/articles/PMC11614244/)
- [Tosenberger et al. 2017, npj Syst Biol Appl 3:16](https://www.nature.com/articles/s41540-017-0017-0)
- [Saiz et al. 2020, eLife 9:e56079](https://elifesciences.org/articles/56079v1)
- [Stanoev, Schroeter & Koseska 2021, Development](https://dx.doi.org/10.1242/dev.197608)
- [Nissen et al. 2017, PLoS Biol](https://journals.plos.org/plosbiology/article?id=10.1371%2Fjournal.pbio.2000737)
- [Honda et al. 2008, Development 135(8):1407](https://cob.silverchair.com/dev/article-pdf/135/8/1407/1539380/1407.pdf)
- [Yanagida et al. 2022, Cell 185(5):777](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC8970287/)
- [Dumortier et al. 2019, Science 365(6452):465](https://www.science.org/doi/10.1126/science.aaw7709)
- [Le Verge-Serandour & Turlier 2021, PLoS Comput Biol 17(9):e1009333](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC8445475/)
- [Chan et al. 2019, Nature 571:112](https://www.nature.com/articles/s41586-019-1309-x)
- [Bessonnard et al. 2014, Development 141(19):3637](https://journals.biologists.com/dev/article/141/19/3637/46441/Gata6-Nanog-and-Erk-signaling-control-cell-fate-in)
- [Schardt & Fischer, Sci Rep 10.1038/s41598-020-80141-3](https://www.nature.com/articles/s41598-020-80141-3)
- [Mathew et al. 2019, Biophys J (ICM organoids, 3D clustering)](https://pmc.ncbi.nlm.nih.gov/articles/PMC6341222/)
