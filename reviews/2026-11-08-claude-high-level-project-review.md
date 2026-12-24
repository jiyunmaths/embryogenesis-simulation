# High-level review of the whole project

Claude (Sonnet 5.5), 2026-11-08, about 11:20–11:45 EST. Exploratory and
unregistered. It adds no claim and no gate.

**Scope.** The whole project, 23 September to 8 November 2026 (46 days), not
only the recent mechanics work. This is deliberately a high-level document. The
detailed checks are in my earlier reviews in this folder, most recently
[the wet-lab alignment and junction review](2026-11-08-claude-wet-lab-alignment-and-junction-review.md).

**What I used.** The README, plan, results ledger, the manuscript's Discussion,
the project's own two literature-gap reviews, an inventory of the 135
assessments, the git history, and my five earlier reviews. The counts below come
from file inventory. The theme grouping is by filename keyword, so treat it as
approximate.

## Verdict

The project has built an unusually careful way of checking simulations, and it
has used it to establish a narrow, honest result: on deforming-cell contact
graphs, an activator–inhibitor system forms chemical differences, and
**starting a pattern and keeping it are different problems**. That result is
mostly what network reaction–diffusion theory already predicts, and the
manuscript says so.

The harder question in the README, how much of embryo organization a few rules
can explain, is mostly unanswered. Two of its three outcomes are not reached.
The one place the model meets experiments, the Nanog/Gata6 circuit, matches
mouse genetics mainly because it was adapted from published models. The most
valuable new piece, compaction by independent surface tension, is verified but
sits outside the main simulation. The project is strong at checking whether the
code is right and weak at checking whether the model is right.

## The project in numbers

| Measure | Value |
| --- | --- |
| Age | 46 days; 11 commits; last commit 29 October |
| Uncommitted | 565 untracked files and 5 modified files, including 34 solver modules (272 modules on disk, 238 tracked) |
| Code and tests | About 51,500 lines in `embryo/`; 263 test files |
| Registered assessments | 135, plus 404 documents in `docs/`; the lab notebook is about 2,900 lines |
| Output data | About 831 GB on data4 |
| Independent developmental histories | 3 fresh Gierer–Meinhardt (1101–1103), 3 fresh regulatory (1201–1203), 3 older mature-reset (7–9); many studies reuse one |
| Assessments that cite embryo experiments | 4 of 135 (regulatory comparator, population regulation, surface/contact tension, doublet calibration) |

Where the 135 assessments went, by filename keyword:

| Theme | Assessments |
| --- | ---: |
| Response and memory assays (Gierer–Meinhardt) | about 36 |
| Regulatory N/G and extracellular ligand | about 24 |
| Mechanics, contact, junction, shape | about 24 |
| Numerics, speed, backends | about 22 |
| Chemical kinetics, networks, formation, maintenance | about 16 |
| Division and inheritance | about 10 |

## 1. Did it answer its own question?

The README names three outcomes and says to judge them separately.

| Outcome | Status | Basis | Link to embryos |
| --- | --- | --- | --- |
| Signalling symmetry breaking (chemical organization) | **Reached**, conditionally | Three fresh histories form sustained contrast in all four mechanical branches, including with feedback off. Patterns outlast the linear onset window. Weak-supply memory has finite folds | Theory-expected (Othmer, Nakao, Wolfrum). No direct wet-lab counterpart for a Gierer–Meinhardt pattern |
| Cell identity | **Not reached** | Roles persist and responses differ, but every cell can still be switched. No commitment, no ligand-independent state | Embryos lose responsiveness with stage; the model does not |
| Shape symmetry breaking | **Not reached** | Moving-mechanics study: no sorting, largest axis excess 0.0071 against a 0.05 gate. Compaction now verified in a separate prototype | Inner/outer allocation, lumen and polarity-driven fate are not modelled |

The original hypothesis was a loop: chemistry changes mechanics, mechanics
reshapes contacts, contacts change chemistry. In the tested regime the loop is
close to inert. Polarity is not needed for formation, feedback changes contact
weighting without producing sorting, and the largest "mechanical" result (the
feedback-by-division interaction) is explained by normalized contact weights.
That is a useful negative result. It should be stated as the answer to the
hypothesis, not as a gap to be closed by more runs.

## 2. What is strong

- **A checking culture most simulation projects lack.** Registered protocols,
  pinned sources and hashes, CPU references for GPU kernels, independent
  reproduction of saved reports, and failures kept beside successes.
- **Honest scoping.** Claims are conditional on stated equations, and the README
  repeatedly separates chemical organization from identity from shape.
- **Good sub-questions.** Formation versus maintenance, and the finite basal-production
  limits on weak-supply memory, are real insights and cheap to state.
- **The compaction work chose the right mechanism** (cell–medium tension through
  contractility, not adhesion) and calibrated it from primary data. A cheap
  axisymmetric solver forecast the 3D result to 0.1°.
- **Negative results are reported plainly** (sorting, polarity necessity,
  population regulation, the amplitude gates that failed).

## 3. Agreement with the wet lab, across the whole project

Mouse preimplantation development is the comparator; Firmin 2024 is human.
Details and sources are in my earlier reviews.

**Aligned**

- N/G knockouts, FGF4 and MEK-inhibitor dose directions, size-independent N-high
  share (about 0.5), chimera composition, weaker recovery at later stages. All
  inherited from the published circuit, so they show a faithful port.
- Compaction driven by cell–medium tension. The independent-tension prototype
  reproduces a 140° doublet, but the angle is a calibration, not a prediction.
- Cells stay distinct at high tension ratio; no sorting by 64 cells (consistent,
  but tests nothing).

**Not aligned**

- **Production geometry.** Contact angle near 3° against about 140°, spacing
  above one diameter, 2.9–3.3 contacts per cell. The developmental chemistry
  results in the README were computed on this geometry.
- **Dose.** Heterozygotes are far too sensitive, FGF4 rescue is all-or-none, and
  G is zero without signal.
- **Commitment.** Drugs flip every cell at every stage and cells return after
  washout; removed lineages are repaired at every time tested.
- **Order and determinism.** G-high cells appear first and class is almost fully
  predictable early.
- **Transport.** Exchange comes from a contact estimator that overstates area by
  33% and leaks across gaps; FGF4 is a secreted diffusing ligand.
- **Feedback law.** N-dependent tension has no experimental support.
- **Time.** No mapping from model time to a cell cycle or to compaction timing.

**Not modelled.** The inner/outer decision (polarity, Hippo, Cdx2),
trophectoderm, cavity and fluid pressure, surface fluctuations, growth and
metabolism, asynchronous cell cycles, and anything above 64 cells.

The pattern across the lists: **the model matches what the inherited circuit
guarantees and misses what depends on position, mechanics and time**, which are
the parts that make embryogenesis embryogenesis.

## 4. Structural issues

1. **Three models, no integrated one.** The Gierer–Meinhardt line, the N/G
   regulatory line and the tension prototype are separate. The two best-grounded
   parts (N/G genetics, compaction mechanics) have never run in one simulation,
   and the simulation that carries the chemistry has mechanics that contradict
   compaction.
2. **Verification outweighs validation.** About a third of the assessments
   (numerics plus mechanical qualification, roughly 46) check solver properties;
   4 of 135 touch embryo data. The success criteria are internal. Recent junction
   work is the clearest case: seven registered studies on a fourth-phase effect
   that changed energy by 0.004% in the earlier paths, with no biological
   quantity as a gate.
3. **Very few independent samples.** Three histories per cohort, and the
   regulatory interventions reuse one. Cells, branches and clocks are nested, as
   the README says, but the consequence is that no result is a population
   estimate.
4. **Generic and dimensionless means unfalsifiable by experiment.** Without a
   length scale, time scale and a named target, the wet lab cannot contradict
   the model. Setting these is the cheapest way to make the project testable.
5. **Process load.** 135 assessments in 46 days is about three per day, each
   with archives, reproduction scripts and prose. The cost is mostly review
   attention: the reference and junction studies run in seconds to half an hour,
   although one fine GPU developmental path takes hours. The gates are sometimes
   aimed at mathematical properties, not consequences.
6. **Provenance risk.** Ten days of work, 565 files and 34 solver modules are
   not in git. The pinned hashes and archive snapshots help, but version control
   is the weakest link for a project whose value is reproducibility.
7. **The headline term is borrowed.** Gierer–Meinhardt with a 27.5-fold transport
   ratio is a pattern-formation motif, not a model of any measured embryo
   signalling pathway.

## 5. Where I would take it

1. **Name a target.** Mouse 8 to about 64 cells, with a scorecard of measurable
   outputs: compaction angle and timing, inner-cell count at 32 cells, N-high
   share against FGF4 and MEK dose, commitment window, order of emergence,
   sorting time. Run it on every model version. The N/G part took 22 seconds
   in my earlier review.
2. **Build one integrated model**, small enough to iterate: multicell tension
   mechanics (4–8 cells first), position-dependent signalling, the N/G circuit.
   Use a cheaper agent surrogate for 16–64 cells and keep the phase-field solver
   for questions about shape.
3. **Finish the Gierer–Meinhardt line as a theory paper.** It is mature enough.
   Its message is formation versus maintenance on deforming contact graphs.
   Stop adding histories and response assays to it.
4. **Replace gate-driven sub-studies with consequence gates and a stop rule**,
   for example at most three registered studies per question before a decision.
5. **Commit and tag now**, and decide what lives in git versus the archive.
6. **Calibrate time and length** against one measured timescale.

What would change my verdict: an integrated model that reproduces dose
response, a commitment window and the inner-cell count, with the circuit
refitted and held-out data. That would make the generic framework genuinely
informative.

## 6. What is publishable now

- **Ready:** the formation-versus-maintenance result and the kinetic limits on
  weak-supply memory, framed as network theory with deforming-cell transport.
- **Nearly ready:** the independent-tension multiphase-field method with
  primary-data calibration, once it works for more than two cells.
- **Not yet:** any claim about cell identity, sorting, axes or inheritance.

## Limits

- Inventory counts are by filename and keyword, so the theme split is
  approximate. The 4-of-135 figure comes from a name search for the main
  embryo-experiment papers and could miss indirect citations.
- Wet-lab comparisons rely on my earlier panel and the project's own gap
  reviews. I did not rerun the panel today, and I read Maître 2015 and Firmin
  2024 only through summaries.
- Other sessions edit this repository while I review; files changed after about
  11:45 are not reflected.
