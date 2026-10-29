# Regulatory comparator: stage-dependent compensation, not automatic commitment

**The first comparator is complete, with one numerical exclusion.** A
continuously active intracellular circuit generates contrasting expression
profiles from a near-uniform, coexpressing preparation. Some perturbations
redirect early allocation, but recovery depends strongly on how cells perceive
signals. Neither adding the circuit nor retaining progenitor-like cells
guarantees proportion regulation. The chosen opposing-signal challenge also
shows that the resulting profiles are not generally irreversible.

[Registered protocol and equations](regulatory_comparator.md) ·
[Machine-readable assessment](regulatory_comparator_assessment.json) ·
[Saved-data audit](../archive/study-reviews/2026-10-28-regulatory-comparator/review.json)

![Regulatory differentiation and composition responses](images/regulatory-comparator.png)

The left panel follows sixteen cells from history 1102 under global reception;
colors identify their final expression profiles. The right panel reports
selective two-cell perturbations with improved composition relative to the
matched-sham allocation counterfactual. Fractions describe nested cases within
each history, not embryo success probabilities. A star marks one excluded
numerical comparison; a dagger marks one unsettled case retained in the
denominator. [SVG](images/regulatory-comparator.svg),
[plot data](images/regulatory-comparator.json),
[figure source](figures/regulatory_comparator.py).

## What changed

This separate CPU model has NANOG-like N, GATA6-like G and FGF-like signal
availability F. It adapts the molecular circuit described by
[Saiz et al. (2020)](https://elifesciences.org/articles/56079), keeping the
equations continuously active. No fate label freezes a cell. An intermediate,
coexpressing profile is explicitly measured as progenitor-like; no stable
progenitor attractor or irreversible commitment is assumed.

The three existing histories supply mature, frozen contact graphs, not new
embryos developed with this circuit. All cells start with nearly equal new
regulatory variables. Contact-weighted and global reception are alternative
algebraic signal-sensing assumptions. These kernels are not diffusive fluxes;
the live simulator's conservative chemical transport and GPU mechanics remain
unchanged. The fast-variable timescale 0.1 is an uncalibrated modeling choice.

## Formation and stage selection

Both communicating modes form mixed, stable expression profiles in all three
histories; their uniform-state Jacobians have growing modes. Autocrine-only
controls remain intermediate in all sixteen cells. This establishes a role
for intercellular reception in the tested model, not a validated embryonic
signaling mechanism. Global reception ignores the inherited geometry: differences
between its history-indexed runs arise from the prescribed regulatory noise
seeds, not the original contact networks.

| History | Contact endpoint N-high:G-high | Global endpoint N-high:G-high | Contact early time / progenitors | Global early time / progenitors |
| --- | --- | --- | --- | --- |
| 1101 | 8:8 | 9:7 | 3.75 / 9 | 5.00 / 5 |
| 1102 | 7:9 | 8:8 | 3.75 / 4 | 5.00 / 8 |
| 1103 | 8:8 | 8:8 | 3.50 / 9 | 4.50 / 7 |

Early times follow the prospective eligibility rule; they were not selected
for recovery. Mature interventions start at time 120, with no intermediate
cells. The target proportion is each matched sham's eventual composition,
including 9:7 or 7:9 outcomes. A one-half target was never imposed.

## Population regulation

Improvement means a smaller composition error than would occur if remaining
cells simply followed their sham fates and added cells copied their donors'
sham fates. At early stages this removes normal differentiation as a false
explanation for recovery. Both full restoration to the closest attainable
integer composition and partial improvement count below.

| History | Contact early | Contact mature | Global early | Global mature |
| --- | --- | --- | --- | --- |
| 1101 | 0/4 | 3/15 qualified; 1 excluded | 5/10 | 0/16 |
| 1102 | 9/14 | 6/16; 1 unsettled | 8/8 | 0/16 |
| 1103 | 1/8 | 0/16 | 5/10 | 0/16 |

Different early denominators reflect the number of available same-profile
pairs, under the fixed maximum of four pairs per class. They are not missing
or discarded unfavorable cases. Unsettled cases count as unconfirmed rather
than successful. Only the numerical failure is excluded from the qualified
denominator.

The clearest stage contrast occurs under **global reception**. All three
histories have some early compensation, with changed allocation among cells
that were progenitor-like at intervention. None of the selected mature
selective perturbations improves composition. This supports a stage-dependent
capacity under that sensing assumption; it does not establish a universal
developmental window or prove progenitors are necessary by a separate causal
intervention.

**Contact reception is heterogeneous across histories.** History 1102 has
several early and mature compensatory responses. History 1103 has one early
restoration and no mature recovery. History 1101 has no early improvement in
the selected selective interventions despite nine progenitor-like cells.
Balanced removals also cause composition drift in some contact cases, whereas
all balanced global controls preserve their closest attainable composition.
This prevents a general claim of robust proportion regulation.

The machine-readable class `unchanged` refers to **unchanged absolute
composition error**, not necessarily unchanged cell states. Some interventions
overshoot to the other side of the target by the same distance, despite
substantial cell-by-cell switching. Original-progenitor, other-original and
added-cell changes are recorded separately.

## Retention under opposing input

The mature challenge doubles the mean perceived signal for initially N-high
cells and halves it for initially G-high cells, keeping all regulators dynamic.
At both source clocks and in both reception modes, every initially N-high
cell switches to G-high; initially G-high cells retain that profile. All six
family endpoints settle with sixteen G-high cells.

Thus stable expression differences in the coupled network are not generally
irreversible under the tested inputs. G-high retention is conditional on this
particular input magnitude; the unequal challenges do not provide a calibrated
ranking of biological commitment. There is no fate-locking rule to explain
the observed retention or switching.

## Numerical scope and retained failures

Six CPU workers completed the run in 62.7 seconds. There are 516 population
trajectories plus twelve formation, twelve autocrine-control and twelve
challenge trajectories, each solved by Radau and BDF: 1,104 integrations.
Repeated controls and source clocks are numerical/experimental comparisons,
not additional independent histories. The saved-data audit checks 576 arrays,
including 24 extra saved copies of sham paths. Outputs occupy about 57.6 MB
on data4.

- Thirty-six targeted tests pass, including analytic Jacobians, permutation
  symmetry, exact algebraic reduction, three-variable intervention accounting
  and an early-counterfactual regression test.
- All solver comparisons pass: maximum log discrepancy 1.654e-6, below 1e-5.
- **257/258 matched population comparisons pass** the source-clock gate.
  History 1101, contact reception, mature high addition of donors [26,29]
  fails at 0.013788 versus the 0.01 limit. Its primary outcome and final labels
  agree, but the trajectory remains unqualified. No threshold was relaxed,
  source refined, or horizon extended. Five of six families pass every gate.
- All formation, matched-sham, autocrine and retention-challenge comparisons
  pass. The largest clock discrepancies in histories 1102 and 1103 contact
  families are 0.000408 and 0.000900; global paths match exactly across source
  clocks because their sensing ignores graph differences.
- A separate **scientifically unresolved** case remains: history 1102,
  mature contact high addition [23,28], endpoint residual 0.006871 and maximum
  instantaneous Jacobian real part +0.05066. Both solvers and clocks agree;
  it is not a qualified steady state or confirmed restoration.
- Two additional history-1101 mature contact cases become observationally
  unresolved under the stricter 0.15/0.85 expression thresholds. Their primary
  classifications were unchanged-error and preserved, not successful recovery.
- The saved-data audit reconstructs all modified graphs, reception weights,
  initial states, three-variable amount changes, endpoint equations and
  stability, profile classifications, sham counterfactuals and individual
  switches without importing the simulation implementation. Maximum absolute
  intervention accounting error is 4.44e-15. It verifies source/array hashes.

This is **partial scoped acceptance**, not an all-pass study. The raw execution
status remains `completed_pending_review`; this separate assessment identifies
the exclusion and the scientifically unsettled result. No moving 3D method
or production backend is qualified by this experiment.

## What follows

The comparator advances beyond persistent chemical contrast by measuring
regulatory profiles and altered allocation. It also demonstrates that adding
an intracellular circuit does not automatically solve regulation or commitment.
Comparison with the old activator–inhibitor assay is mechanistic and exploratory:
kinetics, sensing, preparation and profile definition all changed, so this is
not a controlled estimate of the isolated benefit of adding a gene network.

Before moving integration, the next bounded scientific test should replace
algebraic exposure averaging with an explicit extracellular signal balance
using conservative exchange, and check the assumed fast G/F timescales. Keep
the early/mature interventions and matched-sham measurements fixed. Resolve
or continue to exclude the single failed source-clock comparison separately;
do not let a positive global-reference result stand in for local biological
signal transport. A larger independent cohort and experimental calibration
remain necessary.
