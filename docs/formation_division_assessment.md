# Profile coexistence develops during sparse cleavage

The pilot completes with aggregate numerical acceptance and a **positive
registered primary overlap result** at both mechanics timesteps. N-high/G-high
coexistence begins and satisfies the sustained-profile criterion while
cytokinesis is active, with one actual birth between those observations.
The no-division control forms profiles at the same observed times. This
demonstrates compatibility with two staggered divisions in one existing
history; it does not establish that division causes differentiation.

[Fixed protocol](formation_division.md) ·
[Production assessment](/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/formation-during-division/assessment.json) ·
[Read-only reconstruction](../archive/study-reviews/2026-11-03-formation-division/review.json).

## Primary result and threshold dependence

At t=16.2 all 32 cells are intermediate at all three classification thresholds.
Chemistry is not reset or necessarily uniform. Two nonsister mothers are
selected by lineage address, without using later profiles. Material feedback
remains active and polarity-tension contrast chi=0. The two fixed due times
produce the following refined-clock chronology:

| Event | Model time | Tissue state |
| --- | ---: | --- |
| First cytokinesis begins | 16.80 | 32 cells |
| Primary coexistence starts | 17.55 | First furrow active |
| First abscission | 17.700117 | 33 cells |
| Second cytokinesis begins | 17.850117 | Second furrow active |
| Primary coexistence confirmed | 18.60 | Both classes have persisted for at least one unit; second furrow active |
| Second abscission | 18.750234 | 34 cells |
| Endpoint | 24.00 | 16 N-high, 18 G-high |

The fine-clock births occur at 17.700234 and 18.750469. Every threshold's
onset and confirmation times agree between clocks and with the no-division
control at the 0.15 observation resolution. No onset acceleration or delay is
resolved at that resolution.

| Profile threshold | Onset | Confirmation | Onset and confirmation during active cytokinesis, before last birth? |
| --- | ---: | ---: | --- |
| 0.25/0.75, looser | 17.25 | 18.30 | Yes |
| **0.2/0.8, primary** | **17.55** | **18.60** | **Yes** |
| 0.15/0.85, stricter | 18.00 | 19.05 | No: onset overlaps cytokinesis, confirmation follows the last birth |

The strongest temporal-overlap statement therefore depends on the profile
definition. The stricter threshold still detects coexistence starting during
division, but its persistence confirmation occurs afterward. Do not describe
the full overlap result as threshold-independent or equate a threshold crossing
with molecular commitment.

## Daughter resolution is distinct from retained identity

At the primary and stricter thresholds **both selected mothers remain
intermediate immediately before abscission**. Their copied birth states are
also intermediate. All four daughters are G-high at the registered observations
at least one and three units after birth, at every threshold and both clocks.
There are no censored selected daughter observations.

| Maternal lineage | N/G just before birth, refined clock | Primary maternal profile | Daughter profiles at both delayed readouts |
| --- | --- | --- | --- |
| `00000` | 1.8482 / 0.8327 | Intermediate | Both G-high |
| `00010` | 2.0007 / 0.7204 | Intermediate | Both G-high |

For `00000`, readouts are t=18.75 and 20.85; for `00010`, they are t=19.80
and 21.90. The no-division mothers also resolve to G-high. The 30 unselected
cells keep the same endpoint profile assignments as their no-division
counterparts at all three thresholds. Endpoint composition is 16:18 versus
16:16 without further division: both selected lineages contribute extra
G-high daughters. This is not evidence of population-proportion correction.

At the looser threshold the mothers already count as G-high before birth,
and all four daughters retain that class. At the primary threshold there are
**zero eligible resolved-mother retention observations**, not four successful
inheritance observations. The daughter readout at the primary threshold is post-birth profile
resolution in cells with a pre-existing chemical bias. No opposite sister
identities, autonomous memory or lineage commitment are established.

## Numerical qualification and its boundary

Both source reconstructions, four scientific GPU paths, sixteen independent
CPU references and two branch audits pass. All 24 solver/tolerance comparisons
pass, with maximum native log disagreement **9.12e-7** (limit 1e-5); maximum
online/reference disagreement is **1.49e-6** (limit 0.001). Volume-error bounds
remain at most **2.0863%** against 5%, and the smallest daughter radius is
**5.3503 voxels** against four. Both active furrows, counts 33/34 and final
checkpoint/original-force probes pass, alongside positivity, boundary,
connectivity, zero-clipping, event and cumulative-budget gates.

The two no-division controls reproduce the accepted original trajectories,
complete checkpoint state, native geometry and final occupied fields exactly,
normalizing only the declared due-time intervention. The independent review
verifies **250 pinned files (12.20 GB)** and reconstructs four path summaries,
formation timing and delayed labels without changing production data.

**Individual-cell qualification has two different outcomes:**

- The four selected daughters pass their separate continuous and categorical
  trajectory gate: maximum homologous log error **0.005153 <0.01**, with
  matching labels at all thresholds.
- The whole division branch fails the stricter categorical trajectory gate.
  At t=18.00, lineage `11100` is intermediate in the fine run and N-high in
  the refined run at the primary threshold. This is the sole saved label
  mismatch; continuous whole-history error remains 0.009544 <0.01. Preserve
  the failed categorical flag. Aggregate formation acceptance and selected-
  daughter qualification do not qualify every individual transition time.

The service exits successfully on 3 November 2026 at **14:35:19 EST**, after
**7 h 42 min 4 s** including source preparation, references and audits. No
production failure file is present.

## Scientific scope and next gap

Together with the post-pattern pilot, this supplies separate examples of
**formation during sparse cleavage** and **retention of already resolved
profiles through a later division**. Both reuse history 1203; they are not two
independent developmental histories. The present assay contains two prescribed
mitoses rather than unrestricted ongoing proliferation.

The tissue is slightly less elongated than no division: refined endpoint axis
ratio **1.144032 versus 1.146009**, a change of **-0.173%**. Chemical spatial
correlation excluding sisters is **0.041205 versus 0.037619**, a change of
0.003587. These small effects establish neither substantial sorting nor a new
tissue axis. The experiment also does not isolate the activator–inhibitor
mechanism, prove a polarity requirement or validate biological cell identity.

The next developmental gaps are replication across histories and formation
under sustained proliferation with more than two added divisions. Context-
independent behavior, multigeneration inheritance and large-scale shape
organization remain separate objectives. No new simulation is launched by
this review.
