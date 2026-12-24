# Finite instructive cue: completed assessment

**A sustained ligand cue switches every targeted N/G profile. After withdrawal,
the tissue passes through intermediate expression and reorganizes.** The model
supports conditional chemical profiles that an opposing instruction can override;
it does not demonstrate irreversible commitment.

The [protocol](sustained_cue.md), [configuration](sustained_cue_config.json) and
[launch record](sustained_cue_launch.json) precede the nonlinear integrations.
The [separate read-only reconstruction](../archive/study-reviews/2026-11-05-sustained-cue/review.json)
and its [code](../archive/study-reviews/2026-11-05-sustained-cue/review.py) verify
all 96 target readouts, the continuous scores and 191 input/output hashes.
Data remain on data4 under `output/studies/whole-generation-sustained-cue-h1203`.

## Intervention and delivered cue

Use the complete t=24 chemical exports of all 64 daughters and their 32
undivided counterparts, both source clocks, **one reused developmental history,
1203**. Geometry, division and material parameters remain fixed during the
assay; all intracellular states and tissue ligand continue evolving. No N/G
state replacement is made.

A finite reservoir exchanges ligand with every extracellular compartment for
12 elapsed units, then disconnects for 12 recovery units. It is never clamped
or replenished. The high cue challenges all initially N-high cells toward
G-high; the low cue challenges all initially G-high cells toward N-high.
Native and literal-sham controls keep identical disconnected stocks. The two
large global instructions are controlled assay conditions, not measured
biological doses or a model of a physiological local ligand source.

The local held-input coexistence interval is 2.08812–5.17455. Actual target
ligand concentrations over samples and every accepted internal step from
elapsed 1 to 12 are **6.8444–7.7944 for the high cue** and **0.4721–1.5662 for
the low cue**. Every target meets the preregistered margin of 0.1 beyond the
appropriate fold at both clocks and every solver/formulation. Therefore no
nonresponse can be attributed to an undelivered cue in this study.

The reservoir evolves substantially. At the refined clock its concentration
falls from 8 to about 7.189 during the high cue and rises from 0.1 to about
1.134–1.137 during the low cue. Signed transfer into tissue is approximately
+175 amount units for high exposure and -224 for low exposure. Initial loading,
endogenous production, degradation, uptake and all transfer are budgeted.
Withdrawal disconnects the reservoir without resetting any tissue state.

## Registered outcomes

All targets switch to the instructed opposite profile at elapsed 12, at all
three thresholds and both source clocks. Every cue-endpoint directional response
also passes the 0.01/fivefold numerical-uncertainty rule.

| Tissue | Cue / targeted starting profile | Targets switched at 12 | Opposite profile throughout 23–24, all thresholds | Opposite / intermediate / original profile at 24, primary threshold |
| --- | --- | ---: | ---: | --- |
| Undivided 32 cells | High / N-high | 16/16 | 14/16 | 16 / 0 / 0 |
| Undivided 32 cells | Low / G-high | 16/16 | 0/16 | 15 / 1 / 0 |
| Post-division 64 cells | High / N-high | 32/32 | 20/32 | 27 / 4 / 1 |
| Post-division 64 cells | Low / G-high | 32/32 | 2/32 | 21 / 11 / 0 |

The late-window counts also require resolved positive endpoint and final-unit
mean directional response relative to native controls. The saved machine label
`persistent_switch` names this **23–24 readout**, not continuous persistence
from withdrawal onward. The remaining targets have mixed/intermediate late
readouts; none qualifies as a return to its original profile throughout that
entire final unit at every threshold. Single endpoints are less stringent:
for example, 15/16 low-cue undivided targets are N-high at the primary endpoint,
although none is unambiguously N-high throughout the full final unit at all
thresholds. Do not describe the 0/16 count as complete reversal of the cue.

The asymmetry is an observed finite-window response, not proof that one
profile has stronger long-term memory. Both cues drive the whole tissue and
change its endogenous secretion. Generation, cell count, geometry, prior
chemistry and inherited capacities differ between the two source tissues.
No causal claim that division strengthens or weakens memory follows.

## What the trajectories add

![N trajectories and ligand ranges during cue and recovery](../archive/study-reviews/2026-11-05-sustained-cue/cue-withdrawal.png)

Green curves show N in the targeted cells; orange dotted curves bound tissue
ligand concentration. The shaded interval is exposure, and the dashed line is
withdrawal. These are refined-clock trajectories from frozen tissues, not a
moving developmental simulation.

A separately labeled **post hoc diagnostic** finds that every target passes
through an intermediate profile after withdrawal at all thresholds, clocks and
solver variants. Zero targets retain the instructed category continuously
through the entire 12–24 interval. The final-unit maximum change in log(N,G),
across the whole tissue, is still 1.01–1.10 (a roughly 2.7–3.0-fold change in at
least one component). These endpoints are not demonstrated steady states.
The curves support a common excursion toward intermediate expression followed
by renewed heterogeneity. They do not establish the stability, attractor or
final assignment of that emerging pattern. No post hoc horizon extension was
used to obtain a more favorable retention count.

## Numerical acceptance

All **80 integrations and eight paired contexts pass**, with no exclusions.
Amount-form Radau/BDF at original and tighter tolerances agree with independent
concentration-form Radau. Native/sham sampled and accepted-step arrays are
bitwise identical, and native labels remain stable. Tissue and finite-reservoir
states are finite and strictly positive without clipping. Every withdrawal
boundary carries the exact previous state into the next phase.

| Check | Maximum error | Registered limit |
| --- | ---: | ---: |
| Solver/formulation sampled log concentration | 5.93e-8 | 1e-5 |
| Source-clock sampled log concentration | 0.007971 | 0.01 |
| Tissue / reservoir / combined ligand budget | 2.37e-14 | 1e-8 |

Execution and automatic audit finish at **10:03:59 EST on 5 November 2026**,
about 70 seconds after launch, using eight CPU workers. Five focused tests
include a complete spawned 80-integration synthetic workflow and mutation
rejection. One SciPy BDF workspace warning is preserved; accepted/sample
states, accounting and independent reference comparisons all pass. No numerical
method, dose, horizon or acceptance gate was changed after observing outcomes.

## Decision and limits

Close this bounded test: **profiles that persisted under permissive state
exchange are reprogrammable under sustained opposing ligand cues** in these
frozen endpoints. After withdrawal the finite network reorganizes; irreversible
or autonomous cell identity has not been established. Report the late-window
asymmetry with its active-transient limitation, not as a long-term memory rate.

All cells, cue arms, clocks and solver variants remain nested in history 1203.
No new history, moving neighborhood, mechanical sorting or shape result is
added. The earlier moving whole-trajectory classification failure remains
failed. Further developmental replication and instructive challenges during
moving/dividing development remain open. The next decision should distinguish
ongoing post-withdrawal pattern formation from settled attractor selection
before treating late-window categories as durable identity; use a bounded
stability/theory check rather than automatically expanding another memory grid.
No new simulation is queued.
