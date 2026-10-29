# Experimental embryogenesis versus the simulation: literature review and gaps

Review date: 28 October 2026. This is a targeted narrative review of experimental
work on early embryogenesis, written to identify what the current simulation does
not represent. It complements [manuscript/literature_review.md](../manuscript/literature_review.md),
which collected literature *supporting* individual findings. This document asks the
opposite question: what do real embryos do during the stages we simulate, and
which of those mechanisms are missing, different or untested in the model?

Bibliographic details were checked against publisher, PubMed/PMC or institutional
records during the review. Findings are summarized from abstracts and
indexed summaries; supplementary methods and raw data were not reanalyzed. The
search was not systematic and cannot exclude relevant work that was missed.

## 1. Which embryo does the model resemble?

The simulation follows one spherical zygote through progressive cleavage to
sixteen cells without growth, then studies chemical patterning on that
aggregate. The closest experimental systems are **regulative mammalian
preimplantation embryos** (mouse, human), in which the first fates are not
fixed by maternal determinants and depend on cell position, polarity, mechanics
and signaling. Invariant embryos (C. elegans, ascidians) are useful for
quantitative morphology and contact-dependent induction, but their fate
specification relies heavily on inherited determinants and stereotyped
lineages. Zebrafish and stem-cell models inform tissue mechanics and
reaction–diffusion signaling at much larger cell numbers.

The mouse comparison is therefore the main reference below. The model is
dimensionless and generic, so the gaps describe missing *mechanisms and
observables*, not a failure to match a species.

## 2. What happens experimentally in the mouse embryo during the simulated stages

| Stage (mouse) | Key experimental events | Mechanism | Model counterpart |
| --- | --- | --- | --- |
| 1–4 cells | Zygotic genome activation; reported early blastomere heterogeneity (CARM1/H3R26me, Sox21) biases later fate | Epigenetic/transcriptional bias, debated in size | Uniform zygote chemistry; tiny antisymmetric partition noise at each division |
| 8 cells | **Compaction**; de novo **apical polarization** timed by Tfap2c/Tead4 with RhoA | Cell–medium tension rises (≈2× mouse, ≈4× human) while contact tension stays flat; pulsatile cortical contractility | One activity- and polarity-modulated surface tension per cell; continuous polarity from exposed cortex, no clock |
| 8→16, 16→32 | Asymmetric/symmetric divisions; apical domain recruits a spindle pole; first inner cells, number varies; internalization by apical constriction | Shape–polarity tug-of-war sets division axis; contractility differences drive internalization | Longest-axis division only; polarity vector copied to both daughters; division stops at 16 |
| 16–32 | **First fate decision**: outer polar cells keep nuclear YAP → Tead4 → Cdx2 (trophectoderm); inner apolar cells activate Hippo (ICM) | Polarity sequesters Angiomotin from junctions; position/polarity is the decisive input | No polarity→chemistry pathway; chemistry does not read position |
| 32-cell | Blastocoel forms; potency of inner/outer cells becomes restricted around the fifth cleavage | Hydraulic fracturing of contacts into microlumens that coarsen into one lumen | No fluid, no lumen; gaps are geometric only |
| 32–100+ cells (ICM) | **Second fate decision**: Nanog/Gata6 co-expression resolves into a salt-and-pepper epiblast/primitive-endoderm mosaic; then sorting into layers | FGF4 (short range) → ERK; cell-intrinsic tristable GRN; asynchronous commitment; size-independent proportions; sorting by surface fluctuations and apoptosis | Salt-and-pepper GM pattern on 16 cells; no proportion control, no sorting, no commitment layer |

Primary sources: polarization clock ([Zhu et al., 2020](https://doi.org/10.1126/science.abd2703));
apical domain sufficiency and inheritance ([Korotkevich et al., 2017](https://doi.org/10.1016/j.devcel.2017.01.006));
division orientation ([Niwayama et al., 2019](https://doi.org/10.1016/j.devcel.2019.10.012));
compaction mechanics ([Maître et al., 2015](https://doi.org/10.1038/ncb3185); human, [Firmin et al., 2024](https://doi.org/10.1038/s41586-024-07351-x));
internalization ([Samarage et al., 2015](https://core.ac.uk/download/161279029.pdf); [Maître et al., 2016](https://doi.org/10.1038/nature18958));
Hippo ([Nishioka et al., 2009](https://pubmed.ncbi.nlm.nih.gov/19289085/); [Hirate et al., 2013](https://www.pubmed.gov/23791731/); [Anani et al., 2014](https://www.peeref.com/works/8903421));
potency restriction ([Suwińska et al., 2008](https://doi.org/10.1016/j.ydbio.2008.07.019));
lumen ([Dumortier et al., 2019](https://ui.adsabs.harvard.edu/abs/2019Sci...365..465D); [Chan et al., 2019](https://www.aminer.org/pub/5d041b0e3a55acfcafefaf11/hydraulic-control-of-mammalian-embryo-size-and-cell-fate));
early heterogeneity ([Torres-Padilla et al., 2007](https://doi.org/10.1038/nature05458); [Goolam et al., 2016](https://pmc.ncbi.nlm.nih.gov/articles/PMC4819611));
ICM patterning (Chazaud et al., 2006, Dev Cell; Plusa et al., 2008, Development; [Kang et al., 2013](https://pubmed.ncbi.nlm.nih.gov/23193166/); [Bessonnard et al., 2014](https://pubmed.ncbi.nlm.nih.gov/25209243/); [Saiz et al., 2016](https://www.nature.com/articles/ncomms13463); [Saiz et al., 2020](https://elifesciences.org/articles/56079); [Pokrass et al., 2020](https://doi.org/10.1016/j.devcel.2020.09.013); [Raina et al., 2021](https://doi.org/10.1242/dev.199926));
sorting ([Yanagida et al., 2022](https://doi.org/10.1016/j.cell.2022.01.022)).

## 3. Gaps, ranked by consequence for the project's objectives

### G1. The first fate decision is driven by polarity and position, not by a reaction–diffusion pattern (critical)

**Experiments.** In the mouse, acquiring the apical domain is necessary and
sufficient for trophectoderm fate (Korotkevich 2017). Polarity controls Hippo
activity: apical sequestration of Angiomotin keeps YAP nuclear in outer cells,
while apolar inner cells activate Hippo (Hirate 2013; Anani 2014; Nishioka 2009).
Contractility differences created by unequal apical-domain inheritance couple
positioning to fate (Maître 2016; Samarage 2015).

**Model.** Polarity is modulated by activator, but chemistry never reads
polarity, exposure or position. The predictor analysis
([cell_role_predictors_assessment.md](cell_role_predictors_assessment.md)) found
that geometry, exposure and polarity have near-zero predictive value for later
chemical roles. In the mouse, these are *the* predictors of the first fate.

**Consequence.** The model's chemical differentiation is a different mechanism
from the best-characterized mammalian first fate decision. The README's
"identity differentiation" objective cannot be compared with that decision
until a polarity→chemistry pathway exists.

### G2. Biological fate memory lives in a cell-intrinsic regulatory network, which the model omits (critical)

**Experiments.** Epiblast/primitive-endoderm choice uses intercellular FGF4/ERK
signaling feeding a cell-intrinsic Nanog/Gata6 network with three stable states
(naive ICM, epiblast, primitive endoderm) (Bessonnard 2014). FGF4 is needed for
lineage *restriction*, not for initial co-expression (Kang 2013). Commitment is
asynchronous and progressive (Saiz 2016), and ERK dynamics at mitotic exit bias
fate (Pokrass 2020).

**Model.** The model deliberately has a single signaling layer with no
intracellular commitment variable. The kinetics study showed that apparent
memory under weak coupling came from the singular zero-basal GM kinetics and
disappears with small basal production
([kinetics_robustness_assessment.md](kinetics_robustness_assessment.md)).

**Consequence.** Autonomous memory and inheritance, which the identity
definition requires, are not expected from this architecture. Experiments
suggest a two-layer design: signaling generates spatial information, and an
intracellular bistable or tristable module records it. Testing that hypothesis
explicitly, with ablation, is different from prescribing labels.

### G3. Communication is modeled as conservative cytoplasmic exchange; embryos mainly use ligands and contact area (high)

**Experiments.**
- Mouse ICM patterning uses secreted FGF4, acting at short range (Raina 2021; Kang 2013).
- Gap junctions assemble from compaction, but Cx43-null embryos develop normally
  through preimplantation despite strongly reduced coupling
  ([PMID 11967204](https://pubmed.ncbi.nlm.nih.gov/11967204/)). Cx43/Cx45 double
  nulls also reach normal outgrowth in culture
  ([Zygote record](https://core-prod.cambridgecore.org/core/journals/zygote/article/absence-of-connexin43-and-connexin45-does-not-disturb-pre-and-periimplantation-development/BF16082A9AFA19D72E1C22462BAB83C5)).
- In ascidians, induction strength scales with the **contact area** between
  signaling and responding cells, which explains reproducible fates
  ([Guignard et al., 2020](https://doi.org/10.1126/science.aar5663)).
- Differential effective transport of Nodal/Lefty arises from extracellular
  binding and clearance, not cytoplasmic diffusion (Müller 2012, in the
  existing review).

**Model.** Activator and inhibitor move between cells conservatively, with
conductance ∝ area/centre distance and an inhibitor/activator ratio of 27.5.
No molecular mechanism is identified that would give two cytoplasmic species a
27.5-fold difference in contact permeability.

**Consequence.**
- The membrane law g = P·A tested in
  [contact_law_comparison_assessment.md](contact_law_comparison_assessment.md) is
  closer to the ascidian evidence than the area/distance law.
- The more realistic alternative is non-conservative ligand–receptor coupling.
  Production, secretion, receptor binding and an intracellular response would
  then be separate quantities.
- Conclusions that depend on amount-conserving exchange (exchange and transfer
  assays, conservation-based reasoning) should be labeled as specific to
  gap-junction-like transport.

### G4. Mechanics: the model lacks the measured tension asymmetry and the mechanics→fate arrow (high)

**Experiments.**
- Compaction is driven mainly by a rise in cell–medium tension (≈2× in mouse;
  ≈4× in human, with cell–cell tension roughly constant) generated by
  pulsatile actomyosin contractility. Adhesion acts mainly as an anchor
  (Maître 2015; Firmin 2024).
- Contractility differences position cells and regulate YAP (Maître 2016;
  Samarage 2015).
- Tissue mechanical state changes sharply with contact connectivity (zebrafish
  rigidity percolation; [Petridou et al., 2021](https://research-explorer.ista.ac.at/record/9316)),
  and mechanochemical feedback is a recurring developmental motif
  ([Hannezo & Heisenberg, 2019](https://doi.org/10.1016/j.cell.2019.05.052)).

**Model.**
- One surface-cost coefficient per cell is modulated by activity and by
  polarity direction. There is no separate cell–medium versus cell–cell
  tension, no active pulsatility and no mechanosensitive chemical readout.
- In the fresh cohort, mechanics barely changes chemistry: formation occurs
  without feedback, onset delays are 0.15–0.6 units and axis-ratio
  differences are below 0.01.

**Possible sign inconsistency.** Positive χ *lowers* tension on the modeled
apical (exposed) side and raises it basally ([README](../README.md#apicalbasal-polarity-and-mechanics)).
Embryos compact by making the free surface *more* tense than contacts. In the
fresh cohort, the polarity-tension branches lose about 7–8.4 percentage points
more conductance than feedback-off (47.95–50.85% versus 41.03–42.88%). The
tension/adhesion branches (41.90–43.80%) do not. That is consistent with the
model's polarity tension opposing compaction. This is a
hypothesis to check, not an established error, because the model's apical
vector is not a molecular apical domain.

### G5. Division: asymmetric inheritance, orientation control, asynchrony and patterning during division (high)

**Experiments.**
- The apical domain recruits a spindle pole and is inherited unequally
  (Korotkevich 2017). Division orientation results from competition between
  shape and apical polarity (Niwayama 2019).
- Cdx2 levels bias symmetric versus asymmetric divisions (Jedrusik et al.,
  2008, Genes Dev).
- Natural asynchrony of divisions improves robust allocation; forced synchrony
  increases misallocation and reduces ICM cells
  ([Fabrèges et al., 2024](https://doi.org/10.1126/science.adh1145)).
- The epiblast/primitive-endoderm decision proceeds while cells keep dividing
  (32 to more than 100 cells).

**Model.**
- Spindles follow the longest cell axis only.
- Both daughters receive an identical copy of the mother's polarity vector
  ([development_gpu.py:205](../embryo/development_gpu.py:205)).
- Cycle time is 2.0 units with uniform ±12% jitter
  ([model.py:22](../embryo/model.py:22)).
- Daughters receive exactly opposite chemical partition noise
  ([development_gpu.py:85](../embryo/development_gpu.py:85)).
- Division stops at 16 cells, and patterns form about 12–14 units later
  (roughly six cycle lengths with no division).

**Consequence.** Inheritance, the asymmetric-division route to inner cells, and
patterning concurrent with division are untested. The sister-opposite role
result is confounded by the partition rule, and real embryos have no
documented analogous antisymmetric chemical partition.

### G6. Timing and competence windows (medium)

**Experiments.**
- Zygotic genome activation sets a clock for polarization; precocious
  Tfap2c/Tead4 expression with active RhoA advances polarization and later
  fate specification (Zhu 2020).
- Inner and outer cells lose totipotency around the fifth cleavage
  (Suwińska 2008).
- Fate signaling is cell-cycle dependent (Pokrass 2020).

**Model.**
- There is no developmental clock, and polarity can arise whenever contacts
  exist.
- The model's own results imply a closing window for starting patterns:
  growing modes fall from 8–9 at t=18 to 0–2 at t=258 as contacts remodel.
- Chemical and cell-cycle timescales are not calibrated against each other.

**Consequence.** The emergent closing window is a qualitative parallel to
stage-dependent competence. Comparing it with biology requires calibrating at
least the ratio of patterning time to cell-cycle time, for example from ERK
or Nanog/Gata6 resolution times relative to cleavage intervals.

### G7. The first tissue axis comes from a lumen, which the model cannot form (medium–high for the shape objective)

**Experiments.** Pressurized fluid fractures cell–cell contacts into many
microlumens, which coarsen into one lumen whose position sets the first
(embryonic–abembryonic) axis (Dumortier 2019). Luminal pressure controls embryo
size, trophectoderm tension and cell allocation (Chan 2019).

**Model.** No fluid, osmotic or pressure field exists, as already listed in the
README. Shape anisotropy in our runs comes from cleavage packing (axis ratio
≈1.40–1.42 regardless of feedback).

**Consequence.** The shape-symmetry-breaking objective lacks the main
mechanism that breaks shape symmetry in mammalian preimplantation embryos.
Either add hydraulics, or reframe the shape objective around stages and
systems without a lumen.

### G8. Sorting after salt-and-pepper patterning is absent (medium)

**Experiments.**
- Epiblast and primitive endoderm first form a mosaic, then sort into layers
  (Chazaud 2006; Plusa 2008).
- Sorting depends on differences in surface fluctuations and cell fluidity,
  not static tension or adhesion alone (Yanagida 2022). Apoptosis contributes
  to the final arrangement.
- Synthetic contact-triggered cadherin programs are sufficient for sorting and
  multilayer self-organization in cultured cells
  ([Toda et al., 2018](https://doi.org/10.1126/science.aat0271)).

**Model.** Moran's I stays negative in every context, so high and low cells
remain intermixed. Mechanics is deterministic overdamped relaxation, with no
active membrane fluctuations, motility or cell death.

**Consequence.** Plan step 4 (sweeping adhesion and tension) tests only the
static differential-adhesion/tension route, which Yanagida 2022 found
insufficient in vivo. An active-fluctuation term that depends on chemical
state would test the mechanism observed experimentally.

### G9. Regulation of proportions and size has not been tested (medium; cheap)

**Experiments.**
- The epiblast/primitive-endoderm ratio is conserved regardless of ICM size
  (Saiz 2016).
- FGF4 couples lineage size to fate choice (Saiz 2020).
- Isolated blastomeres recapitulate the first lineage segregation
  (Korotkevich 2017).
- Regulation after cell removal or addition is a defining feature of
  mammalian development.

**Model.** No high/low proportion statistic is reported. No experiment removes
or adds cells or changes embryo size.

**Consequence.** Proportion regulation is a standard experimental test of
self-organization and is cheap to run on frozen graphs: delete cells, merge
graphs, or rescale volumes, then measure the fraction of high cells.

### G10. Quantitative experimental data are not yet used for validation (high value; cheap)

**Available data.**
- **8-cell morphology:** "morphomaps" of 8-cell contact topology in mouse,
  rabbit and monkey (Fabrèges 2024).
- **Nuclear positions from 8 to more than 100 cells:** BlastoSPIM light-sheet
  segmentations
  ([dataset](https://blastospim.flatironinstitute.org/); [paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC11574361/)).
- **Contact areas:** the ascidian 4D atlas with per-contact areas (Guignard 2020).
- **Phase-field precedent:** a C. elegans phase-field model driven by imaged
  division timing reproduces 1–8-cell morphology
  ([Kuang et al., 2022](https://doi.org/10.1371/journal.pcbi.1009755)). Its
  successor MorphoSim reports roughly 100× speed-up for more than 100 cells
  ([arXiv:2206.04903](https://arxiv.org/abs/2206.04903)).

**Model.** Numerical qualification is thorough, but no simulated morphology
has been compared with measured embryos: contact topology at 8 cells, the
number of inner cells at 16/32, compaction contact angles, or contact-area
distributions.

**Consequence.** External validity of the mechanics is unknown. These datasets
offer inexpensive comparisons using existing runs, and the Kuang/MorphoSim
work shows a feasible route to the faster mechanics surrogate in plan step 6.

### G11. Turing evidence comes mostly from larger tissues (framing)

Reaction–diffusion mechanisms are supported experimentally for hair-follicle
spacing via WNT/DKK, modeled as a modified Gierer–Meinhardt system
([Sick et al., 2006](https://doi.org/10.1126/science.1130088)). They are also
supported for palatal rugae ([Economou et al., 2012](https://doi.org/10.1038/ng.1090)),
digits (Raspopovic 2014), synthetic Nodal–Lefty circuits (Sekine 2018) and
micropatterned stem-cell colonies, where reaction–diffusion is followed by
positional-information readout ([Tewary et al., 2017](https://doi.org/10.1242/dev.149658)).
These systems contain hundreds to thousands of cells with pattern wavelengths
many cells long. Gastruloids break axial symmetry from about 300 cells
([Beccari et al., 2018](https://doi.org/10.1038/s41586-018-0578-0)).

In a 16-cell aggregate, the model's patterns are cell-scale and
anticorrelated between neighbors (negative Moran's I). That is the
lateral-inhibition limit of a Turing instability. Experimentally, similar
mosaics in early embryos are attributed to lateral inhibition or community
effects through short-range ligands (Kang 2013; Raina 2021). The manuscript
should compare the model with that literature rather than with tissue-scale
Turing patterning.

## 4. Where the model agrees with experiments

- Differences arise de novo from small fluctuations, without prescribed labels,
  as in regulative embryos, where early heterogeneity is at most a bias
  (Torres-Padilla 2007; Goolam 2016).
- Salt-and-pepper chemistry with contrasting neighbors resembles the ICM mosaic.
- Communication depends on contacts, and contact remodeling matters (Guignard
  2020; Petridou 2021).
- An initiation window that closes as contacts remodel parallels experimentally
  observed stage-dependent competence and loss of potency.
- Separating identity, signaling and shape outcomes matches how experimental
  studies distinguish marker expression, function and potency.

## 5. Recommended agenda

Ordered by information gained per unit of effort. Items marked *cheap* reuse
saved runs or frozen graphs.

1. **External morphology validation (cheap).** Compare existing 8- and 16-cell
   geometries with published morphomaps and BlastoSPIM statistics: contact
   topology, inner-cell count, compaction contact angle, and the distribution
   of contact areas. Report agreement and disagreement before calibrating.
2. **Check the polarity-tension sign (cheap).** Compute the free-surface
   versus contact tension implied by χ, and compare the polarity branches'
   extra conductance loss with experimental compaction. If the sign is
   inconsistent, register a corrected constitutive variant rather than editing
   the historical one.
3. **Add a polarity→chemistry pathway.** Implement a Hippo-like readout in which
   exposure or apical polarity suppresses a nuclear-YAP-like variable, with
   asymmetric inheritance of an apical-domain variable at division. Test
   whether a position-based first fate emerges and how it interacts with the
   activator–inhibitor layer. This is the mechanism best supported
   experimentally for the stages simulated.
4. **Add a two-layer identity hypothesis.** Couple the signaling layer to a minimal
   intracellular bistable or tristable module, analogous to Nanog/Gata6.
   Test autonomy, inheritance and proportion control with ablation controls.
   This is the route by which the project's identity criteria could be met.
5. **Model the transport mechanism explicitly.** Adopt contact-area-proportional
   exchange as the default candidate. Add a non-conservative ligand–receptor
   variant, and state which molecular process could justify a large
   inhibitor/activator range ratio.
6. **Pattern during continued division to 32–64 cells**, with a symmetric
   partition-noise control. This links plan step 5 to the observation that ICM
   patterning proceeds while cells divide.
7. **Size and proportion perturbations (cheap).** On frozen graphs, remove,
   duplicate or merge cells and measure high-state fractions, compared with
   the experimentally observed conservation of proportions.
8. **Add sorting through active fluctuations.** Add chemically modulated
   membrane fluctuations or motility alongside the planned adhesion and tension
   sweep.
9. **Add hydraulics only if the shape objective stays at preimplantation
   stages.** Otherwise, move the shape objective to a system without a lumen.

## Sources not linked above

Chazaud C. et al. (2006) *Dev Cell* — early Nanog/Gata6 salt-and-pepper
segregation. Plusa B. et al. (2008) *Development* — co-expression followed by
restriction and sorting. Jedrusik A. et al. (2008) *Genes Dev* — Cdx2 levels and
division symmetry. Warmflash A. et al. (2014) *Nat Methods* — micropatterned
human stem-cell colonies, as described in Tewary 2017. Mongera A. et al. (2018)
*Nature* — fluid-to-solid jamming in axis elongation. Müller P. et al. (2012),
Raspopovic J. et al. (2014) and Sekine R. et al. (2018) are linked in
[manuscript/literature_review.md](../manuscript/literature_review.md).
