# How to simulate cell identity symmetry breaking

Claude (Opus 5.5), 2026-11-09, evening. Exploratory and unregistered. It adds no
claim and no gate. This is a design recommendation; nothing here has been built
or run.

**Basis.** The project's regulatory modules (`embryo/tristable.py`,
`embryo/spatial_ligand.py`, `embryo/frozen_assays.py`), the published-circuit
documents, the Saiz stage-response benchmark, and my class-composition
calculation on the prepared calibration export (see
[the updates review](2026-11-09-claude-updates-review.md)). Companion documents:
[feasibility of the three objectives](2026-11-09-claude-feasibility-of-the-three-objectives.md).

## Recommendation

The most feasible way is a **stochastic multicellular gene circuit on a growing
contact graph**, with little geometry, calibrated against several embryo
phenomena at once rather than one precise fit. Identity symmetry breaking is a
bifurcation in coupled noisy cells. It does not need the shape-fidelity
mechanics that geometry symmetry breaking does.

## Which symmetry breaks

There are two decisions, and they need different inputs.

1. **TE versus ICM:** position and polarity dependent (Hippo/YAP, Cdx2). This
   needs one input from geometry: each cell's contact-free surface fraction,
   which a mechanics engine can supply.
2. **EPI versus PrE within the ICM:** salt-and-pepper, regulated by FGF4/ERK,
   with proportions robust to ICM size. This is the better-measured case and
   the one the Saiz work already targets. Start here.

## What the current tools lack

`tristable.py` (De Mot et al. 2016) and `spatial_ligand.py` are deterministic,
with no noise, division or growing graph. That matters because a symmetric
deterministic start never breaks symmetry. The project's own control kept a
uniform trajectory to 1e-14 when medium exchange was blocked.

## Model components

| Component | Minimal choice |
| --- | --- |
| Intracellular circuit | A published one (De Mot or similar) with parameters fixed, plus the project's N/G circuit as a comparator |
| Noise | Intrinsic expression noise, binomial partitioning at division, cell-cycle asynchrony |
| Communication | FGF4 secreted by N-high cells, received through ERK on the contact graph; compare local and global coupling |
| Growth | Measured cell count against time, ICM 8→~60 cells; graph from a simple growing cluster or the mechanics engine |
| Commitment | One slow consolidation variable (for example, self-activation strength rising with time), no imposed fate lock |
| Observation | The existing bridge thresholds plus a calibrated noise term, so model classes are directly comparable |

It is cheap: about 100 cells of ODE/SDE, with thousands of replicates in minutes
on CPU.

## Calibrate against patterns, not one statistic

With four litters, a precise fit cannot identify much, but several qualitative
patterns together constrain structure well (pattern-oriented modelling, Grimm
et al. 2005). Use approximate Bayesian computation on this scorecard:

1. **Double-positive resolution:** about 62% double-positive ICM cells in
   starting littermates, falling to 8.5% after control culture and 4.5% under
   MEK inhibition (my calculation on the calibration export; the authors
   classified starting and cultured cells on different scales).
2. **Proportions:** about 43:47 EPI:PrE in controls, invariant to ICM size.
3. **Doses:** MEK inhibition gives all EPI and high FGF4 gives all PrE, with
   response declining with stage.
4. **Spatial pattern:** near-zero neighbour correlation at specification
   (salt-and-pepper).
5. **Plasticity:** recovery after lineage removal or washout lost over time.
6. **Litter variability:** embryo-to-embryo spread reproduced, not just means.

Keep the late Saiz outcomes as the final held-out check. Untreated stage-series
embryos outside the closed split could add calibration data; check which ones
qualify first.

## Two discriminating tests this sets up

- **De Mot against the N/G circuit on double-positive decay.** De Mot holds
  coexpression stably, but culture resolves it within hours. This is one
  registered comparison, and either outcome is informative.
- **The thesis reframed.** The ICM system is local self-activation (Nanog) plus
  a faster-spreading inhibitor (FGF4/ERK), which is structurally an
  activator–inhibitor motif at cell level. The Gierer–Meinhardt line could be
  tested as an abstraction of exactly this system, on the same scorecard. That
  would reconnect the project's core idea to measurable biology. It is a
  framing hypothesis, not an established mapping.

## What to avoid

- Coupling identity to the phase-field or vertex mechanics before the scorecard
  passes.
- Deterministic fits to single statistics, such as all-ICM rank.
- Adding regulatory mechanisms beyond the one consolidation variable until
  double-positive resolution and the stage-dependent response are matched.

## Limits

- Nothing here has been built. The literature points are from memory, apart
  from the class-composition numbers, which I computed on calibration data only.
- Whether any published circuit passes double-positive resolution at the right
  speed is the open question this design is meant to answer.
- Other sessions edit this repository; this reflects its state on the evening
  of 9 November.
