# Enclosure-associated loss of N dominance depends on ongoing system noise

Reviewed 13 November 2026. The registered study completes in **1,076.48 seconds
(17.9 minutes)** with two single-thread CPU workers. All **16 numerical gates**
and **233 independent saved-array checks** pass. The noise-on reference paths
reproduce the qualified parent exactly; self-replays also agree exactly.
[Fixed method](noise_enclosure_mechanism.md),
[protocol](noise_enclosure_mechanism_protocol.json).

## The completed comparison

Reuse the same 24 prepared populations, original IDs, time-100 physical states
and fixed sites as the conditional enclosure numerical check. Noise scales are
300 and 100; steps are 0.00125 and 0.000625; the endpoint is 300. No fresh
development, preparation, parameter fit, noise family or mechanical run is added.

All eight branches run with continued G/N/R noise and with noise withdrawn
globally after 100. Natural branches retain actual ligand as the receptor input.
Replay branches replace only the central host's receptor ligand input using a
simultaneous natural reference in the same noise condition. Actual ligand
secretion, loss and conservative exchange remain dynamic in every branch.
Untouched, coactive-neighbor and self-replay controls remain included.

## Outcome at time 300

Both timesteps give the same individual host activity-band classifications.
The table counts hosts outside the N-dominant band using the original ten-unit
window-average rule, not permanent lineage changes.

| Noise scale | Future noise | Natural enclosed | Natural one side | Enclosed reads one-sided input | One side reads enclosed input |
|---|---|---:|---:|---:|---:|
| 300 | On | 17/24 | 0/24 | 0/24 | 17/24 |
| 300 | Off | 0/24 | 0/24 | 0/24 | 0/24 |
| 100 | On | 23/24 | 0/24 | 0/24 | 23/24 |
| 100 | Off | 0/24 | 0/24 | 0/24 | 0/24 |

Untouched and coactive-neighbor natural controls have zero host losses under
both noise conditions. Self-replays match their corresponding natural controls.
With noise on, enclosed hosts end in N/G/coactive/other counts **7/1/15/1** at
scale 300 and **1/4/18/1** at 100. With noise off all 24 enclosed hosts remain
N-dominant at both scales. Most observed losses therefore lead to coactivity,
rather than the opposing G-dominant band.

At the finest step, the paired noise-assistance, input-rescue and input-sufficiency
contrasts under ongoing noise are each **0.7083 ± 0.0948 SE** at scale 300 and
**0.9583 ± 0.0417 SE** at 100. They meet the fixed >=0.25 and >2-SE criteria.
The deterministic-response and noise-off replay contrasts are zero and do
not meet their mechanism criteria. These nulls are scientific outcomes, not
numerical failures; neither timestep changes the mechanism decisions.

![Noise withdrawal and host-input replay](images/noise-enclosure-mechanism.png)

## Interpretation: what is new and what is expected by construction

**Enclosure does not cause deterministic switching in these prepared populations
over the registered follow-up.** With ongoing system noise the enclosed context
permits loss of N dominance; without future noise no such loss is observed.
This supports noise-dependent context sensitivity in this model and window.
It does not establish indefinite deterministic stability, a particular escape
barrier, or a general absence of deterministic switching at other inputs.

**Host receptor-input replacement transfers the response.** The one-sided input
prevents the enclosed response, while the enclosed input reproduces it in the
one-sided preparation. Actual extracellular-compartment ligand was not reset.
Recorded actual host ligand can differ by about 0.0197 between replay recipient
and its signal donor despite identical intracellular host trajectories.

The exactness of this transfer has an important limitation: all cell equations
read context only through that receptor input. Hosts have identical initial
intracellular state and identical future random increments in the paired
branches. Once input is also identical, matching G/N/R/E trajectories follow
from the implemented update rule. The saved host paths indeed match their input
donors exactly at both steps. Thus perfect rescue/sufficiency is a useful
implementation and model-internal mediation control, **not an independent
prediction or discovery of an additional contact-sensing pathway**.

**Noise location remains unresolved.** Global withdrawal removes both host
expression noise and noise in surrounding cells that alters the ligand path.
It therefore cannot establish that noise inside the host alone is necessary.
Moreover, the noise-on and noise-off replay inputs come from different natural
reference paths. This experiment has not crossed host noise on/off under one
fixed common signal history. That distinction should precede claims about
intracellular stochastic escape versus fluctuations transmitted by neighbors.

These are 24 reused paired stochastic preparations, with scales, timesteps,
noise conditions, branches and cells nested, not independent embryos or new
developmental histories. The noise scale, physical time, input treatment and
activity-to-marker map remain uncalibrated. No proportion homeostasis,
autonomous identity, inheritance, 3D shape or experimental validation follows.

## Numerical and provenance evidence

- All 31 focused tests passed before execution, including a complete manufactured
  two-worker driver/audit fixture that preserved an intentional replay failure.
- Parent natural-noise replay and all-step self-replay discrepancies are zero.
- Maximum readout fraction difference between timesteps is **0.002315**
  (0.23 percentage points; limit 0.125). Maximum mean normalized host G/N
  difference is **0.000321** (limit 0.05). There are no paired host loss-status
  disagreements at either assessment time in any branch or noise condition.
- Maximum recorded relative ligand-budget residual is **1.30e-12**
  (limit 1e-10); active-cell transport-sum residual is **1.83e-17**
  (limit 1e-12). Common starts/maps, physical states and input mapping pass.
- The independent reader imports no producer/model analysis and runs no
  integration. It reconstructs all registered decisions, contrasts, input maps,
  saved shams and sampled ligand budgets. Recorded internal extrema are checked;
  snapshots do not independently reconstruct every unsaved substep.
- During review, all **22 manifested files** and pinned parent/live/snapshot
  source hashes match. A read-only rerun again passes all 233 audit checks.
  There is no failure record. No scientific integration was repeated.

The figure was visually inspected and copied unchanged into this assessment.
The immutable automatic verification file predates that inspection and retains
its false visual-review flag. Scientific outputs and receipts were not rewritten.

## Next decision

Close this registered matrix. The next informative comparison is a **host-noise
by signal-history crossover**: expose a host with noise on/off to the same
enclosed reference input, and repeat with the noisy versus noise-free reference
history. Keep initial host state and kinetics fixed. Any signal sampling/replay
approximation must be qualified against the natural reference before interpreting
it. This would separate host fluctuations from input fluctuations without
another topology or dose sweep. No new job is launched by this assessment.

**Subsequent action, 13 November:** the user authorized the
[live host-noise/input-history crossover](noise_host_input_cross.md), now
registered and launched separately. Inputs are evaluated live at every substep,
avoiding a signal interpolation approximation. It is now complete and
[qualified](noise_host_input_cross_assessment.md): either host noise under a
noise-free reference input or a noisy reference history supplied to a noise-free
host can produce substantial loss. Conditional probes do not feed back into
their input, and this does not isolate a neighbors-only noise mechanism.

## Saved evidence

Output: `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/noise-enclosure-mechanism-v1`.

- Result SHA-256: `9234546e89b698200bc01c25e0204ff4ae955cad226a5c30feb178089d53a906`.
- Independent audit SHA-256: `5139e756c4fcec77bbfbe7aa3bcbdfd6f7e522e1d2d9d3dcfd5db5d77c896cfc`.
- Sources: `benchmarks/stage_response/noise_enclosure_mechanism*.py`.
- Tests: `tests/test_noise_enclosure_mechanism.py` and the preceding numerical,
  noise-formation and enclosure suites used in the 31-test preflight.
