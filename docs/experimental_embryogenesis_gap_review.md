# Experimental embryogenesis and the gaps in our simulations

**Reviewed 28 October 2026.** This is a critical narrative review of primary
experimental literature, compared with the current qualified model and results.
Mouse preimplantation development is the principal biological comparison.
Human embryos, stem-cell models, zebrafish, chicken and *C. elegans* provide
specific tests of generality; evidence from these systems is identified rather
than pooled as if it came from the same developmental process.

## Main assessment

Our simulations establish a useful mathematical result: a small population of
deforming, communicating cells can develop persistent chemical differences,
and changes in communication can affect formation differently from maintenance.
They do not yet explain the emergence of biological cell identities or the
architecture of an embryo.

The experimental literature supports the ingredients—feedback, local
communication, polarity, force generation and history-dependent responses—but
does not validate their particular combination in our equations. The largest
gaps are **a molecular interpretation of cell state, a biological transport
route, and the physical mechanisms that turn heterogeneous cells into tissues**.
These gaps are more consequential than insufficient simulation duration alone.

In particular, dependence on neighboring cells is not a reason to dismiss an
identity as unreal. The relevant question is whether the collective supports
recognizable, reproducible programs and functions. Conversely, two persistent
concentration levels are insufficient evidence for two cell types.

## 1. The project evidence being assessed

This review uses the current [README](../README.md),
[model](model.md), [research plan](plan.md) and accepted assessments below.
Historical no-carry findings are not silently promoted to current evidence.

| Project result | What it establishes | What it does not establish |
| --- | --- | --- |
| Chemical differences develop in three fresh-origin histories, including feedback-off controls | Formation without assigned A/B labels under the supplied kinetics, cleavage rules and perturbations | Polarity is necessary for chemical differentiation; a particular biological lineage has emerged |
| Inherited patterns can survive where small near-uniform perturbations do not grow | Formation and maintenance are different dynamical questions | Irreversible commitment, a universal mechanism, or development from arbitrary initial conditions |
| Exchange, withdrawal and response assays depend on surrounding cells | Network-supported chemical memory and context sensitivity | An autonomous gene-regulatory program or tissue-specific function |
| [Basal production and saturation](kinetics_robustness_assessment.md) change bistability and withdrawal outcomes | The kinetic law matters; positive basal production removes arbitrarily weak-support retention in the tested settings | Generic robustness of every historical memory claim |
| [Full-network continuation](network_continuation_assessment.md) finds finite branch limits and alternative patterns | A mechanistic attractor explanation for bounded frozen-network behavior | An exhaustive atlas of attractors or developmental fates |
| [Transport-law comparisons](contact_law_comparison_assessment.md) change mature frozen initiation; a [moving comparison](moving_contact_law_assessment.md) retains the formation/maintenance distinction in one history | Some conclusions survive a constitutive change, while others are law-dependent | Identification of the molecular carrier or validation of contact area estimates |
| [Latest moving mechanics study](moving_mechanics_assessment.md): no sorting or qualifying extra elongation | A bounded negative outcome in three histories over 60 model-time units | Mechanics cannot organize embryos, or stronger coefficients must solve the problem |

The mechanics study contains 24 trajectories but only **three independent
histories**. Adhesion makes conductance-weighted Moran's I less negative,
without making it positive. The largest final axis-ratio excess over passive
mechanics is 0.0071, below the registered 0.05 screen. Persistent chemical
contrast and altered communication therefore do not imply tissue sorting.

The [early-predictor study](cell_role_predictors_assessment.md) also matters:
initial chemistry propagated through the contact network predicts later
relative roles better than the tested individual geometric attributes.
Sister differences are already favored by the compensating division-noise
rule. They cannot be interpreted as biological lineage inheritance.

## 2. Choose the developmental event before choosing the mechanism

There are at least three distinct biological targets hidden in “two cell
identities and a broken symmetry.”

| Target | Relevant organization | Consequence for this project |
| --- | --- | --- |
| First mammalian lineage segregation | Outer trophectoderm (TE) versus inner cell mass (ICM), involving apical domains and position-dependent signaling | The natural test of polarity and 8-to-16-to-32-cell development |
| Second lineage segregation inside the ICM | Epiblast (EPI) versus primitive endoderm (PrE; hypoblast in human), followed by spatial segregation | The closer comparison for intermixed molecular states that later sort; it requires a later-stage setting |
| Body-axis and germ-layer organization | Coordinated signaling domains and directional tissue movements | A separate, substantially more complex target than an elongated 16-cell aggregate |

Experiments on apical-domain inheritance address the first event; experiments
on FGF-dependent NANOG/GATA6 segregation address the second. They should not be
combined into an unsupported assertion that one two-variable Turing circuit
explains both. [Korotkevich et al., 2017](https://pmc.ncbi.nlm.nih.gov/articles/PMC5300053/);
[Kang et al., 2013](https://pmc.ncbi.nlm.nih.gov/articles/PMC3597205/).

Likewise, a blastocyst's embryonic–abembryonic organization and a later
anterior–posterior body axis are different outcomes. Bulk elongation alone
identifies neither. Our cell count is presently sixteen for the whole modeled
aggregate; it is not sixteen ICM cells embedded in a complete blastocyst.

## 3. Identity: experiments resolve regulatory programs, not just concentration classes

### Polarity can instruct fate through a specific molecular pathway

**Mouse experiments.** Korotkevich and colleagues manipulated isolated
blastomeres and transplanted apical domains. Inheritance or acquisition of a
domain affected the first lineage decision; an apolar daughter's outcome also
depended on whether its position allowed it to polarize again. This supplies a
causal connection between a cellular structure, division and fate.
[Korotkevich et al., 2017](https://pmc.ncbi.nlm.nih.gov/articles/PMC5300053/).

Perturbing polarity and angiomotin demonstrated a route from contact/polarity
to Hippo activity, YAP localization and lineage regulators. This is more
specific than “geometry influences chemistry.”
[Hirate et al., 2013](https://pubmed.ncbi.nlm.nih.gov/23791731/).
Comparative experiments using aPKC inhibition or protein depletion found a
related requirement for initiating the TE program in mouse, cow and human
morulae. [Gerri et al., 2020](https://www.nature.com/articles/s41586-020-2759-x).

**Our gap.** The polarity vector is an orientational summary driven by exposed
surface and neighboring orientations. It has no resolved apical membrane
domain, domain inheritance, AMOT/LATS/YAP module or transcriptional readout.
Changing chi changes directional surface cost; it is not equivalent to an
aPKC knockout. A result under chi=0 cannot directly predict that experimental
perturbation. Our present mechanism is principally geometry changing chemical
exchange, whereas these experiments also establish direct intracellular
interpretation of polarity and position.

### Two molecular programs can emerge through signaling-coupled regulation

**Mouse experiments.** Fgf4 loss does not prevent the earliest co-expression of
EPI/PrE-associated markers, but disrupts their later restriction and the PrE
lineage. This separates initial expression from acquisition of a restricted
program. [Kang et al., 2013](https://pmc.ncbi.nlm.nih.gov/articles/PMC3597205/).
Changing FGF/MAPK signaling can redirect initially NANOG- or GATA6-expressing
progenitors during a competence window. An early marker difference is therefore
not identical to final commitment.
[Yamanaka et al., 2010](https://pubmed.ncbi.nlm.nih.gov/20147376/).

**Human update.** It would be outdated to state categorically that human
hypoblast specification is FGF-independent. Dattani and colleagues combined
stem-cell differentiation with human embryo experiments and identified an
early FGF-sensitive window. Simon and colleagues subsequently perturbed ERK in
human blastocysts and assessed lineage markers, transcriptomes and competence
for naive stem-cell derivation. Conservation of hypoblast regulation does not
imply identical downstream epiblast responses across species.
[Dattani et al., 2024](https://pubmed.ncbi.nlm.nih.gov/38823388/);
[Simon et al., 2025](https://www.nature.com/articles/s41467-025-61830-x).

**Our gap.** Variables a and b are chemical activities with no assigned
molecular identity. They are not NANOG and GATA6, and their mutual relationship
is not the same regulatory architecture. Neither high nor low a carries a
distinct secretory, epithelial or differentiation program. The model has
kinetic memory but no separately represented developmental competence.

A useful operational identity definition would combine a regulatory-state
profile, characteristic responses, persistence over relevant times and
divisions, and a reproducible role in tissue organization. Independence from
all environmental support should not be a universal requirement. The precise
criteria should match the biological question rather than a single threshold
on log a.

### Collective regulation can be part of identity

**Intact mouse embryos.** Adding lineage-restricted cells or ablating selected
cells changes the fate choices of remaining uncommitted progenitors. Recovery
depends on developmental stage, perturbation size and the remaining progenitor
pool; it is not unlimited conversion of mature cells. FGF4 connects lineage
composition to this regulation.
[Saiz et al., 2020](https://elifesciences.org/articles/56079).

**Mouse stem-cell culture.** Short-range FGF4 communication generates robust
EPI-like/PrE-like proportions and can re-establish a mixture after purification
of one population. Communication-deficient cells supplied with a fixed signal
do not show the same buffering of initial conditions. This is strong evidence
for collective regulation in that culture system, rather than proof that
every committed embryonic cell remains reversible.
[Raina et al., 2021](https://pmc.ncbi.nlm.nih.gov/articles/PMC8602943/).

**Our gap.** We have extensively tested retention and response but not an
experimentally grounded capacity to restore appropriate population composition.
A system that preserves every individual state yet cannot replace a depleted
population is different from a regulative embryo. This is a useful new
discriminating target, not another synonym for persistence.

## 4. Activator–inhibitor feedback is supported, but its physical realization matters

**Differential transport in a native embryo.** Measurements in zebrafish found
different effective diffusivities and ranges for Nodal and Lefty, supporting
activator–inhibitor reaction–diffusion as a physical mechanism in that setting.
They do not establish that our dimensionless Gierer–Meinhardt kinetics govern
mouse cleavage-stage fate decisions.
[Müller et al., 2012](https://pmc.ncbi.nlm.nih.gov/articles/PMC3525670/).

**A sufficiency experiment.** A reconstituted Nodal–Lefty circuit produced
patterns in engineered mammalian cells. Altering Lefty's distribution using a
Nodal domain prevented pattern formation. This is particularly useful evidence
because transport was manipulated, but it remains a synthetic culture rather
than an embryo developing from a zygote.
[Sekine et al., 2018](https://pmc.ncbi.nlm.nih.gov/articles/PMC6303393/).

**A different propagation mechanism.** In human stem-cell-derived 2D
gastruloids, endogenous Nodal acts over short distances and activity spreads
through a transcriptional relay. Lefty deletion changes propagation timing and
the differentiated territory. A short-range ligand and a long-range activity
front need not imply long-range diffusion of the same molecules.
[Liu et al., 2022](https://pmc.ncbi.nlm.nih.gov/articles/PMC8789905/).

**Contact-mediated communication.** Connexin perturbations and gap-junction
inhibition alter feather patterning in chicken skin. This supports a role for
direct cell communication in developmental patterning. It does not identify
our a/b pair or demonstrate that Nodal/Lefty proteins move through gap
junctions. [Tseng et al., 2024](https://journals.plos.org/plosbiology/article?id=10.1371/journal.pbio.3002636).

**Geometry can also alter signal access.** In micropatterned human stem-cell
colonies, receptor localization and secreted inhibition contribute to the
response to BMP and the resulting fate domains. That geometry-to-signaling
route is absent from a model where geometry acts only through conductances and
volume dilution. [Etoc et al., 2016](https://pmc.ncbi.nlm.nih.gov/articles/PMC5113147/).

### The transport decision cannot be settled by conservation alone

Our conservative operator exchanges equal and opposite amounts between
well-mixed cell compartments. This is numerically valuable. However, conservation
does not identify what is moving, where it moves, or what cells sense.

| Interpretation | Minimal variables and transport | Main mismatch with the current implementation |
| --- | --- | --- |
| Direct membrane/gap-junction exchange | Intracellular amount; conductance proportional to permeable contact area, with channel regulation if needed | Baseline area/distance law has no measured permeability or channel dynamics |
| Secreted ligand | Extracellular concentration, secretion, uptake/degradation and receptor response | There is no extracellular chemical compartment or free-surface exchange |
| Cell-to-cell relay | Local ligand action plus induced production in receiving cells | Symmetric diffusion of a cell activity is not, by itself, a relay mechanism |

For a secreted ligand, increasing contact area can reduce the interstitial
space available for transport. For direct exchange, increasing permeable
contact area can increase transport. The sign and timescale of a geometry
effect therefore require a physical interpretation; they cannot be borrowed
unchanged between routes.

The membrane-law comparison already shows that mature initiation depends on
this choice. Matching one initial operator trace is a controlled numerical
comparison, not an experimental calibration of permeability. Full development
under the alternate law and general geometric accuracy remain open.

## 5. Mechanics can regulate signaling, but our specific spectral explanation remains a prediction

An especially close experimental parallel comes from zebrafish. Autorino and
colleagues combined imaging and optogenetic interventions with theory to link
Nodal-dependent adhesion, a tissue rigidity transition, loss of interstitial
porosity, restricted Nodal dispersal and altered Lefty timing. The measured
feedback concerns extracellular architecture, not our cell-to-cell conductance
matrix. It supports the principle that changing tissue structure changes
chemical communication; it does not validate spectral exclusion of unstable
modes on our sixteen-node graph.
[Autorino et al., 2026](https://www.nature.com/articles/s41556-026-01954-4).

Our interpretation should therefore remain conditional: continued mechanics
can remodel a network enough to prevent small fluctuations from establishing
a pattern while an existing pattern persists. For frozen linear chemistry,
the available graph modes determine instability. In a moving system, their
growth rates, changing eigenvectors and the time available for amplification
also matter. A snapshot of the spectrum is a diagnostic, not a complete
proof about a time-dependent coupled system.

The reviewed experiments do not directly demonstrate the full conjunction of
our proposed claims: the measured contact graph loses initiation capacity,
the same tissue retains an established pattern, and an appropriate control
shows coexistence rather than a transient. This is an opportunity for a
specific prediction, not grounds to say the mechanism is already validated.

Mature chemical-reset assays need an additional limitation: the original
geometry developed under earlier chemical states. Resetting chemistry can
change material coefficients and induce relaxation. Native development,
continued mechanics with feedback disabled, and controlled transport/dilution
interventions answer different questions. Neither old polarity-specific
suppression nor a mature restart should be generalized to all fresh embryos.

## 6. Why the current mechanics may change contacts without producing sorting

**Compaction is actively generated.** Micropipette tension measurements and
perturbations in mouse embryos identify actomyosin contractility and cortical
pulses as central to compaction, with adhesion coordinating how forces act.
Human embryo measurements similarly connect compaction to increased
contractility. These experiments motivate calibration against contact angles
and surface tensions, rather than treating an adhesion coefficient as a direct
experimental observable.
[Maître et al., 2015](https://www.nature.com/articles/ncb3185);
[Firmin et al., 2024](https://www.nature.com/articles/s41586-024-07351-x).

**First-lineage positioning.** Measurements and manipulations of contractile
domains connect asymmetric inheritance, cell internalization and fate-related
YAP localization. This is relevant to polarity-dependent mechanics, but it
does not demonstrate that two chemically defined populations should segregate
under any static tension/adhesion law.
[Maître et al., 2016](https://pmc.ncbi.nlm.nih.gov/articles/PMC4998956/).

**Second-lineage sorting has an additional mechanism.** Yanagida and colleagues
observed greater surface fluctuations in PrE-associated cells. Manipulating
ERM proteins or ACTN4 altered fluctuations and sorting in stem-cell aggregates;
chimeric embryo experiments tested positioning in vivo. The interventions
separated physical positioning from a simple change of lineage marker.
This makes fluctuation amplitude and membrane–cortex coupling serious candidate
mechanisms, beyond differences in mean adhesion or tension.
[Yanagida et al., 2022](https://pmc.ncbi.nlm.nih.gov/articles/PMC8896887/).

**Our gap and inference.** Overdamped phase-field relaxation with state-dependent
coefficients has no calibrated cortical pulse process, membrane–cortex
attachment dynamics or lineage-associated surface fluctuations. The latest
negative sorting result is compatible with missing active rearrangement, but
does not identify its cause. Other possibilities include the starting packing,
the time window, the constitutive law, and a chemical pattern that favors
contrasting neighbors. A matched fluctuation experiment would distinguish one
of these possibilities; an indiscriminate stronger-coupling sweep would not.

The biological geometry also differs. Live imaging of mouse PrE segregation
shows progression from dispersed precursors to a layer facing the blastocoel,
with relocation, maintenance at the surface and loss or changing expression of
some misplaced cells. That later blastocyst setting is not a solid sixteen-cell
aggregate. [Plusa et al., 2008](https://pmc.ncbi.nlm.nih.gov/articles/PMC2768606/).

For this target, relevant readouts include lineage position relative to the
cavity, layer continuity and neighbor rearrangement. Positive global Moran's I
can be useful, but is neither a universal definition of successful morphogenesis
nor a substitute for the correct anatomical arrangement.

## 7. Cavities and axes require additional physics

**Blastocoel formation.** Imaging and chimeric mechanical interventions show
pressurized fluid opening cell contacts into microlumens, followed by their
coarsening into a dominant cavity whose position can be manipulated.
[Dumortier et al., 2019](https://pubmed.ncbi.nlm.nih.gov/31371608/).
Perturbing pressure, stiffness and junctional integrity links lumen expansion
to embryo size, rupture dynamics, cell allocation and fate.
[Chan et al., 2019](https://pubmed.ncbi.nlm.nih.gov/31189957/).
Na/K-ATPase beta1 knockdown disrupts blastocyst formation and junction-associated
protein organization, although earlier cleavage can proceed. This intervention
affects both pumping machinery and epithelial organization, so it is not a
pure measurement of pumping alone.
[Madan et al., 2007](https://pubmed.ncbi.nlm.nih.gov/17317668/).

**Our gap.** The qualified live studies do not contain an evolving sealed fluid
compartment with osmotic driving, fluid transfer, pressure and leakage. A void
generated by repulsion would not establish blastocoel cavitation. A minimal
hydraulic extension would need fluid volume/pressure, a net influx law, barrier
integrity and mechanically coupled contact opening; it need not initially
resolve every pump or water channel.

**A different cavity at implantation.** Mouse epiblast rosettes and the
proamniotic cavity depend on ECM/integrin cues, polarization and epithelial
organization; embryo experiments showed that apoptosis is not required for
that particular cavity-forming transformation.
[Bedzhov and Zernicka-Goetz, 2014](https://pmc.ncbi.nlm.nih.gov/articles/PMC3991392/).
Thus even “cavity formation” needs a stage-specific definition. Blastocoel
hydraulics should not simply be reused as the explanation for every lumen.

**Later elongation.** Perturbing Dishevelled in Xenopus disrupts polarized cell
behaviors and convergent extension. Planar polarity and directional
intercalation concern orientation within tissue, unlike our apical–basal
vector. [Wallingford et al., 2000](https://pubmed.ncbi.nlm.nih.gov/10811222/).
Adding more cells or running longer does not automatically supply this
morphogenetic machinery. Shape should be assessed through a selected event:
inner–outer organization, an eccentric cavity, a continuous epithelial layer,
or a directional extension—not solely the longest aggregate axis.

## 8. The zygote contains inherited organization and changing competence

**Initial symmetry breaking is species-dependent.** In *C. elegans*, centrosome
ablation showed a requirement for initiating polarity that differs from its
maintenance. That supports separating initiation and maintenance, but through
a different molecular mechanism from ours.
[Cowan and Hyman, 2004](https://pubmed.ncbi.nlm.nih.gov/15343338/).
For mouse, sperm-entry associations and pronuclear-manipulation studies led to
different interpretations of the first cleavage and early axes. A localized
sperm-like perturbation is a testable modeling input, not a universally
established organizer for mammalian identity.
[Piotrowska and Zernicka-Goetz, 2001](https://pubmed.ncbi.nlm.nih.gov/11206548/);
[Hiiragi and Solter, 2004](https://pubmed.ncbi.nlm.nih.gov/15254539/).

**Molecular heterogeneity can precede visible pattern.** Live TF-binding
measurements and perturbation of histone methylation link early differences in
SOX2 binding to later lineage contribution in mouse embryos. This supports
early biases, not a deterministic assignment of every blastomere.
[White et al., 2016](https://pubmed.ncbi.nlm.nih.gov/27015308/).
Maternal BRG1 depletion affects zygotic genome activation and can arrest
development at the two-cell stage.
[Bultman et al., 2006](https://pmc.ncbi.nlm.nih.gov/articles/PMC1522071/).

**Our gap.** Fixed reaction rules and supplied division timing bypass maternal
products, genome activation and evolving competence. The zygote is assumed to
be a functioning cell with a regulatory law, material properties and a division
program. Our result concerns spatial organization from small differences, not
life or information arising from undifferentiated matter. Noise amplitude,
correlation, partitioning and any imposed cue should be treated as hypotheses
about the initial information available to the system.

**Signal history has a biological readout.** WNT pretreatment changes subsequent
ACTIVIN-driven differentiation in human stem-cell gastruloids. Separately,
live signaling histories and controlled BMP exposure connect integrated
signaling to later fate in a human stem-cell model.
[Yoney et al., 2018](https://elifesciences.org/articles/38279);
[Teague et al., 2024](https://www.nature.com/articles/s41467-024-45719-9).
These studies motivate testing changed competence and downstream programs.
They do not identify persistent a/b concentrations as an epigenetic mechanism.

**Nutrition is not only fuel.** Mouse embryo experiments connect particular
glucose-metabolic pathways to YAP1/TFAP2C and TE specification, independently
of glucose serving simply as a glycolytic energy source.
[Chi et al., 2020](https://pubmed.ncbi.nlm.nih.gov/32197068/).
Our permissive-nutrition assumption remains useful for isolating other effects,
but it omits potentially instructive metabolism as well as resource limitation.
No nutrient field needs to be added before the next bounded inheritance test;
the biological claim should nevertheless remain conditional on that omission.

## 9. Inheritance, scale and validation remain separate open tests

**Inheritance.** Chemical partition at birth is built into our division rule.
Demonstrating inheritance requires more: follow daughters after reaction,
exchange and neighbor changes have had time to act. Compare mother-state
retention with matched unrelated cells, no-partition-noise controls and altered
neighbor contexts. Stable ratios of high and low cells can persist even when
individual lineages switch. Conversely, faithful daughter retention need not
produce the correct population composition. Report these outcomes separately.

An initial 16-to-32 experiment would test **chemical-state inheritance within
this model**. Biological lineage inheritance would additionally require an
interpretable regulatory program and relevant developmental behavior. The
accepted mature mechanics backend rejects division; extending it is a scoped
implementation task, not an already-qualified capability.

**Scale.** Refining a spatial grid to 120 cubed resolves sixteen cell surfaces
more finely; it does not create more chemical compartments. A later-stage
model must grow the population, rebuild its communication network, and handle
the associated change in spatial organization. At present, general geometric
transport accuracy is unresolved. Faster execution or exact conservation
does not remove this uncertainty.

**Experimental calibration.** Time units, molecule concentrations, transport
rates and surface-cost parameters lack a common empirical calibration.
Consequently, sixty model units cannot be interpreted as a specific number of
developmental hours. Useful calibration targets are cell volumes, contact
angles, relaxation and fluctuation times, ligand spread/turnover, cell-cycle
timing and molecular reporter distributions. Fit a small subset and reserve
independent perturbations for prediction; fitting every phenotype would not
test the mechanism.

**Cohort uncertainty.** Three independent histories support demonstrations and
paired comparisons, not population incidence or robust frequency estimates.
Branches, cells, source clocks and repeated assays are nested observations.
A faster surrogate could enable a prospective cohort, but should be checked
on unseen histories and failure cases, not only on trajectories it reproduces
well. Experimental uncertainty and model discrepancy should remain visible
alongside numerical error.

## 10. Recommended decisions and discriminating experiments

These are recommendations from the literature review, not newly launched
studies or an automatic replacement of the accepted research plan.

### First, retain the generic model but define a biological comparison

Keep the present activator–inhibitor system as a minimal reference. For a first
biological extension choose one of two targets:

- **First lineage decision:** add an apical-domain/Hippo-response module and
  test inner–outer allocation across cleavage. This is the closest use of our
  current population size and polarity machinery.
- **ICM differentiation and sorting:** use signaling-coupled regulatory states,
  with FGF/ERK and NANOG/GATA6 as a specific comparator, and include the relevant
  later-stage boundary/geometry. This is the closer test of two intermixed
  states acquiring distinct tissue roles.

Cells can share the same equations and start without assigned types. Introducing
known regulatory interactions does not require prescribing which cell becomes
which lineage. It does constrain the set of possible programs; that assumption
must be explicit rather than advertised as unconstrained emergence.

### Priorities by information gained

| Priority | Test | Discriminating outcome and scope |
| --- | --- | --- |
| 1 | Complete the planned post-pattern 16-to-32 inheritance pilot, separating birth partition, noise and subsequent context | Do daughters retain or recover a maternal chemical role after a declared interval, beyond what conservation at birth guarantees? Call this chemical inheritance unless a biological program is added. |
| 2 | Establish an inexpensive identity/communication comparator on frozen or cheap graphs | Compare the current GM mechanism with a minimal signaling-coupled regulatory mechanism using the same perturbation protocol. Test signal blockade, restoration and population depletion; do not select a winner solely by persistence. |
| 3 | Specify the transport route and validate it against a measurable exchange/spread experiment | For direct exchange, test contact-area/permeability dependence; for a secreted ligand or relay, include the necessary extracellular or production variables. Use developmental runs only after the small transport test discriminates the alternatives. |
| 4 | Test a targeted active-mechanics mechanism if sorting is the goal | Hold mean tension/adhesion matched while changing surface-fluctuation amplitude or correlation time. Compare identical fluctuations, state-associated fluctuations and passive mechanics. Measure rearrangement and anatomically appropriate segregation. |
| 5 | Add a minimal sealed-lumen model if blastocyst architecture is the goal | Compare pumping-on/off and sealed/leaky conditions; measure cavity formation, coarsening, eccentricity and cell allocation. A cavity must respond to hydraulic controls, not merely look hollow. |
| 6 | Expand to independent developmental histories and then 32-to-64 or larger populations | Use a qualified inexpensive model for a prospective cohort and audit selected cases with the detailed solver. Report history-level effects and intervals, inheritance, composition and geometry separately. |

The mechanism comparator in priority 2 should use a bounded collection of
experiments rather than another large memory grid. A useful design combines
communication disruption with the removal or addition of one emergent state,
and asks whether the response is retention, switching, recovery of composition
or loss of organization. Frozen node removal is only a graph-level ablation
analogue; physical wound closure and repacking require moving geometry.

For priority 4, fluctuation amplitude should ultimately be tied to measured
cortical dynamics or an emergent regulatory output, not assigned because a
cell was pre-labeled high or low. Otherwise sorting would partly be inserted
through the labeling rule. Priority 5 is an alternative first morphogenesis
target, not a requirement to implement every missing mechanism at once.

## 11. Claim language supported by this review

| Defensible statement | Stronger statement not currently supported |
| --- | --- |
| The model produces persistent, context-sensitive chemical differences without assigning initial cell types | The model has reproduced biological cell identities |
| Tissue remodeling can change chemical pattern initiation and maintenance differently in the tested model | Polarity generally prevents differentiation in embryos |
| Experiments support feedback between tissue structure and signaling through several physical routes | Experiments validate our particular conservative contact operator and spectral mechanism |
| Neighbor dependence is compatible with collective regulation | Every persistent network state is therefore a lineage |
| The tested mature mechanics changes communication without achieving sorting or qualifying extra elongation | Mechanics is irrelevant, or a longer run alone will produce an embryonic axis |
| The model identifies sufficient mathematical mechanisms under explicit assumptions | Activator–inhibitor feedback alone explains development from a zygote to a complex organism |

The strongest next advance would connect an emergent chemical state to a
regulatory program, an inherited response and a tissue-level consequence under
an experimentally interpretable perturbation. That would extend the scientific
claim substantially more than another precise description of the same
sixteen-cell attractor.

## Review method and limits

Primary papers were selected around causal tests of polarity, lineage
regulation, signaling transport, active mechanics, lumen formation, maternal
inputs and developmental memory. Searches combined those mechanisms with
mouse/preimplantation/embryo terms, followed relevant references, and checked
selected human and mechanochemical updates published in 2024–2026. Publisher,
PubMed and PMC records were used to verify source identity and findings.
Mechanistic conclusions preferentially use interventions rather than marker
correlations. Full text was consulted where accessible; some sources were
assessed from primary abstracts and associated figure descriptions.

This is not a systematic review with exhaustive screening or a meta-analysis.
The Entrez skill helper was unavailable because its Python requests dependency
was missing; primary-source web access provided the fallback. No experimental
raw data were reanalyzed. No simulation was launched, and no current model
equation or accepted claim was changed by this review. Recommendations and
inferences are distinguished from experimental observations throughout.

The linked 2022 Yanagida research article is the original study
(10.1016/j.cell.2022.01.022), not its separately indexed reference-correction
notice. The human FGF discussion includes the 2024 and 2025 intervention
studies, rather than relying only on older conclusions. These distinctions
matter when transferring this review into the manuscript.
