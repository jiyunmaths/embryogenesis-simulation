# Sparse-division formation repeats in a second developmental background

History **1202, material feedback**, completes with aggregate numerical
acceptance and the registered **primary formation-during-division result at
both timesteps**. Primary N-high/G-high coexistence starts at t=18.30 and
satisfies persistence at t=19.35, while progressive cytokinesis is active.
An actual birth changes the network between these observations. The matched
no-division control forms at the same observed times.

[Fixed protocol](formation_division_history1202.md) ·
[Production assessment](/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/formation-during-division-h1202/assessment.json) ·
[Read-only saved-data review](../archive/study-reviews/2026-11-04-formation-division-1202/review.json).

## Formation timing and threshold dependence

The t=16.2 entry retains 32 intermediate cells at all three thresholds,
with inherited, nonuniform chemistry and no active furrow. Mothers `00000`
and `00010` are selected by lineage order without their later profiles.
The fixed due times use the same offsets from the known baseline primary
onset as the preceding history-1203 pilot: -0.75 and +0.30. This is a
timing-aligned challenge using existing baseline information, not a
prospective prediction of onset.

Refined-clock chronology:

| Event | Model time | Meaning |
| --- | ---: | --- |
| First cytokinesis starts | 17.550000 | 32 cells, first furrow active |
| Primary coexistence starts | 18.300000 | First furrow still active |
| First abscission | 18.450117 | 33 cells |
| Second cytokinesis starts | 18.600117 | Second furrow active |
| Primary coexistence confirmed | 19.350000 | Both profiles have coexisted for at least one unit |
| Second abscission | 19.500234 | 34 cells |
| Endpoint | 24.000000 | 16 N-high, 18 G-high |

Fine-clock births are 18.450234 and 19.500469. Formation times agree across
both clocks and with no division at the 0.15 observation resolution, at
every threshold. No division-induced onset shift is resolved; this does
not prove an exactly zero effect below that sampling resolution.

| Threshold | Onset | Confirmation | Full registered overlap? |
| --- | ---: | ---: | --- |
| 0.25/0.75, looser | 17.85 | 18.90 | Yes, with a birth between observations |
| **0.2/0.8, primary** | **18.30** | **19.35** | **Yes, with a birth between observations** |
| 0.15/0.85, stricter | 18.60 | 19.65 | No: onset is between furrows and confirmation follows the last birth |

At the stricter onset observation, the first furrow has finished and the
second has not yet started; its recorded start is one mechanics update
after 18.60. Preserve this sampled negative overlap outcome. The strongest
overlap claim is not threshold-independent.

## Daughter resolution, not primary-threshold inheritance

Both selected mothers remain **intermediate at the primary and stricter
thresholds immediately before abscission**. Their inherited concentrations
are already biased, so intermediate classification does not mean an
uncommitted or chemically uniform state.

| Maternal lineage | N/G before birth, refined clock | Daughter profiles at both delayed readouts | Readout times |
| --- | --- | --- | --- |
| `00000` | 7.2549 / 0.08044 | Both N-high | 19.50 and 21.60 |
| `00010` | 2.4356 / 0.55523 | Both G-high | 20.55 and 22.65 |

All four daughters resolve their respective profiles at both observations,
at all three thresholds and both clocks, with no censoring. The matched
no-division mothers resolve to the same respective profiles. The thirty
unselected cells retain exactly the same endpoint classifications as their
no-division counterparts at every threshold.

Endpoint composition is 16:18 with division versus 15:17 without division.
The added N-high and G-high cells follow the selected families' resolution;
this is not a population-proportion compensation assay. The sisters within
each family share a profile; opposite sister identities are not demonstrated.

There are **zero eligible resolved-mother retention observations at the
primary threshold**, not four successful inheritance observations. At the
looser threshold only mother `00000` is already N-high before birth, giving
two eligible daughters, both retained. Mother `00010` is still intermediate.
These threshold-specific classifications do not establish autonomous memory
or irreversible commitment.

## Numerical acceptance and retained individual-cell failures

The service exits successfully on **4 November 2026 at 01:18:26 EST**, after
**7 h 45 min 6 s**. Both source preparations, all four scientific GPU paths,
sixteen CPU references, twenty-four solver/tolerance comparisons and both
branch audits complete. No production failure file is present.

| Check | Observed maximum / minimum | Registered limit |
| --- | ---: | ---: |
| Native Radau/BDF and tolerance log disagreement | 1.8464e-6 | <1e-5 |
| Online/reference log disagreement | 3.7333e-6 | <0.001 |
| Selected-daughter homologous log disagreement | 0.0011654 | <0.01, with matching labels |
| Per-cell volume-error bound | 2.3591% | <5% |
| Minimum daughter equivalent radius | 5.3152 voxels | >=4 voxels |

Selected daughters pass their continuous and categorical trajectory gates
at every common post-birth observation and every threshold. Physical,
conservation, positivity, zero-clipping, boundary, connectivity, event,
chemistry-substep, original-force and checkpoint/restart gates pass. Active
furrows and the visited counts 32/33/34 are explicitly probed. Both
no-division controls exactly reproduce the accepted original observations,
full physical/regulatory/native endpoint state and occupied field, normalizing
only the declared due-time intervention.

**Whole-tissue individual-cell qualification remains failed.** The no-division
branch retains its source homologous log error 0.013571, above 0.01, despite
matching profile labels. The division branch has log error **0.012580**, also
above 0.01, and two transient categorical disagreements:

- t=19.20, lineage `01100`, looser threshold: intermediate in fine, N-high
  in refined.
- t=22.65, lineage `10111`, stricter threshold: G-high in fine, intermediate
  in refined.

Both involve unselected cells. Neither numerical acceptance of aggregate
formation nor the selected-daughter pass repairs the failed whole-tissue
gate. Do not infer reproducible transition times for every individual cell.

The additional read-only review verifies 254 pinned files (13.02 GB), reruns
the four saved-path audits, reconstructs formation from concentrations and
independently checks maternal/daughter classifications and clock disagreements.
It changes no production arrays, protocol, thresholds or numerical limits,
and launches no new simulation.

## Geometry and cross-history interpretation

The refined endpoint axis ratio is **1.230548 versus 1.244280** without
division, a decrease of **1.104%**. Moran I excluding sister contacts changes
from **-0.192326 to -0.132926**: it becomes less negative but remains negative.
The experiment does not establish broad sorting or an additional chemically
selected tissue axis.

| Existing developmental history | Primary onset | Primary confirmation | Selected daughters' delayed profiles |
| --- | ---: | ---: | --- |
| 1203 | 17.55 | 18.60 | Four G-high |
| 1202 | 18.30 | 19.35 | Two N-high, two G-high |

Primary overlap is now demonstrated in **two existing independent
developmental backgrounds**, with two timing-aligned mitoses per assay.
The clocks, mothers, daughters and numerical references are nested
measurements. No newly generated history or population success rate is
added, and the separate post-pattern retention pilot still reuses 1203.
Both formation assays leave zero eligible primary-threshold resolved-mother
inheritance observations and fail the strongest overlap statement at the
stricter threshold.

The next substantive gap is formation under **sustained proliferation**,
rather than another pair of selected divisions or a longer mature-state
persistence window. Larger cell counts require appropriate resolution,
memory capacity and numerical qualification; no new simulation is launched
by this review. Multigeneration inheritance, changing-context
behavior and substantial tissue organization remain separate objectives.
