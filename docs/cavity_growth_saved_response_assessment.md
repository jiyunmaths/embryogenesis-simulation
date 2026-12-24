# Cavity-growth effects in saved developmental trajectories

The paired fine-step runs halve water supply from $t=9.125$ to $20$. Across all five histories, the cavity at $t=20$ is approximately 146 pL with slowed growth and 293 pL with full growth. The ten saved runs pass their numerical gates. The marker response differs sharply among histories despite the similar hydraulic intervention. [Protocol](cavity_growth_saved_response_protocol.md)

## Which histories received a signal before their profiles settled?

Each row follows cells through the same saved times and lineage addresses. Exposure uses the end-of-interval extracellular reading, excluding the cell's commitment-memory contribution. An interval contributes to the unresolved window when the cell or its parent starts the interval unresolved in the control. The unresolved fraction is weighted by cell-time during the treatment. Endpoint differences compare profiles at the same addresses at $t=34.5$.

| History | Treatment cell-time unresolved in control | Mean absolute extracellular change during unresolved intervals | Endpoint differences of 128 |
| --- | ---: | ---: | ---: |
| 1311 | 7.40% | 0.0745 | 0 |
| 1312 | 5.31% | 0.0820 | 0 |
| 1313 | 28.59% | 0.2756 | 10 |
| 1314 | 0.70% | 0.0428 | 0 |
| 1315 | 8.33% | 0.0680 | 0 |

All five histories had transient label differences. In 1313 the ten endpoint changes were NANOG-high to GATA6-high and occurred in five sister pairs. All four of their ancestors present when the pump intervention started were unresolved then. Six of the ten endpoint lineages had no strictly inside ancestor at any sampled frame during the pumping intervention in either arm. All ten endpoint targets were outside in the full-growth control. The switches therefore describe a whole-tissue response. [Exposure and lineages](../output/cavity-growth-saved-v1/exposure.json)

## Why the late ligand difference has a different sign in 1313

Slower growth raised the early sampled extracellular signal in all five histories. In 1313, the ancestors of the ten affected daughters saw about 0.10 extra ligand units near $t=9.75$. The tissue mean passed below the control by $t=10.9375$. At $t=20$ the slow arm's mean extracellular reading was 0.409 units lower than the full arm's. Its instantaneous FGF4 production was 12.5% lower. The other four histories had a mean extracellular increase of 0.151–0.155 at this time, with a much smaller source reduction of 1.4–1.6%. The source in 1313 began to differ before label calls did. A late difference in sensed signal reflects the evolving ligand source as well as water and transport. [Source chronology](../output/cavity-growth-saved-v1/source.json)

## Testing sensitivity with equal inputs

Matched 1.5-unit ligand pulses began at $t=9.125$ and $16.5$. Both histories had 32 unresolved cells at the early start. At the late start, 1311 had none and 1313's control had 11 of 60. The table counts endpoint NANOG-high to GATA6-high conversions against the matched no-pulse replay. The fixed duration keeps integrated added input equal for each early–late pair.

| Added ligand | 1311 control, early / late | 1313 control, early / late |
| --- | ---: | ---: |
| +0.1 | 0 / 0 | 28 / 2 |
| +0.5 | 0 / 0 | 44 / 12 |
| +3.0 | 64 / 28 | 76 / 76 |

In 1313, all conversions in the late +0.1 and +0.5 arms descended from cells still unresolved at pulse start. The large late +3 pulse could also change resolved profiles. In 1311, the slow-growth replay confirmed zero conversions at either smaller dose, and the large pulse converted 64 early and 62 late. The smaller early pulses distinguish the histories despite both being unresolved by the marker rule at pulse onset. Limited overlap with the unresolved window and different sensitivity within that window both help explain the rare response. [Replay scores](../output/cavity-growth-saved-v1/replay/response_summary.json) · [Late-response ancestry](../output/cavity-growth-saved-v1/replay/response_ancestry_audit.json)

## The early change can carry forward after signal restoration

In 1313, replaying the measured early slow-minus-control extracellular difference through $t=10.75$ switched 16 endpoint addresses toward GATA6-high, including all 10 native targets. Starting instead from the archived slow-growth marker and memory state at $t=10.75$, then giving both groups the same subsequent control ligand, changed exactly the same 16 addresses. The corresponding state handoff changed zero addresses in 1311. The early state can therefore carry the bias through later divisions. Six extra switches occurred under this imposed continuation, so the effect of the subsequent native trajectory on allocation remains open.

The later measured input difference through $t=20$ produced zero target conversions and 16 changes toward NANOG-high. Using the measured difference over the full intervention recovered six of the ten native targets and also switched ten addresses toward NANOG-high. The interval-end slow 1313 self-replay missed six native endpoint calls. All segmented arms returned to the archived control signal at $t=20$. These comparisons show what the prescribed signals can do on the control trajectory. Attribution of the full native growth effect to specific exposure windows requires a dense slow-growth trace and a matched post-treatment continuation. [Waveform replay](../output/cavity-growth-saved-v1/replay/response_summary.json) · [State handoff](../output/cavity-growth-saved-v1/replay/handoff_summary.json)

## Qualification and transport scope

The 1311 control and slow self-replays and 1313 dense control self-replay recover all 128 archived endpoint labels. DOP853 and RK45 agree on every scored endpoint, with maximum marker discrepancy below $1.8\times10^{-5}$ in the qualified pulse runs. The handoff shams also recover all 128 control labels with solver discrepancy below $4.8\times10^{-6}$. Interpolation shifts some transient label calls even in qualified shams. The coarser slow-growth run for 1313 failed, so the live growth finding remains specific to the qualified 0.0625-step pair.

The cavity stores and exchanges ligand while cells secrete to and read their local sites. The archive supports sensitivity tests on delivered ligand. A transport replay with the same secretion and a different route requires the cell-contact and lumen-interface geometry, conductances, capacities, and amount remaps. The observed conversions characterize whole-tissue marker dynamics. The set of strictly inside cells is too small in these runs to establish the same behavior within the ICM. [Reference model](../embryo/reference_model.py) · [Lumen signal routing](../embryo/pocket_body.py)
