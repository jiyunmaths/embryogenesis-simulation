# Daughter-response review: completed screen, interrupted controls

Reviewed 29 October 2026. The overall experiment is **incomplete**. It stopped
at 16:58:44 America/New_York after about eighteen minutes, during dispatch of
the independent reference integrations for the first no-division control pair.
The completed daughter screen passes its saved-data review, but none of its
eight primary response effects meets the registered size criterion.

## What finished

| Component | Status |
| --- | --- |
| Frozen daughter screen | 72/72 cases, 288 adaptive integrations complete |
| No-feedback, no-division GPU controls | Both clocks reach t270; recorded physical, chemistry, restart and paired-clock checks pass |
| Independent reference audit of those controls | Did not execute: worker function could not be serialized |
| Combined-feedback, no-division GPU controls | Neither clock started |
| Frozen mother screen and mother–daughter comparison | Not started |

All preparations reuse **one history, 1101**. Families 30 and 23, daughter side
zero, were selected before examining responses. Different recipients, mechanics
branches, source timesteps and solver repeats are nested observations.

## What the daughter screen shows

The intervention changes only the recipient's initial intracellular N/G state.
Within each recipient context, geometry, other cells, extracellular ligand and
secretion/uptake capacities initially match. Chemistry then evolves throughout
the finite network while geometry remains frozen. Each state receives the same
positive or negative pulse, equal to 20% of that recipient's native ligand amount.

The primary response is the first-unit mean change in log(N/G) relative to that
same state's **own unpulsed trajectory**. Comparing crossed and native responses
therefore subtracts relaxation caused by the state transfer itself.

| Mechanics | Recipient's native class | Negative-pulse effect | Positive-pulse effect |
| --- | --- | ---: | ---: |
| Feedback off | N-high | +0.002241 | −0.001931 |
| Feedback off | G-high | −0.002027 | +0.001679 |
| Combined feedback | N-high | +0.002291 | −0.001962 |
| Combined feedback | G-high | −0.002231 | +0.001840 |

Effects are crossed minus native responses at the refined source clock.
All eight signs agree between clocks. Absolute effects are 0.00168–0.00229:
larger than their numerical uncertainty, but only 17–23% of the registered
0.01 minimum. **Zero of eight clears the primary behavioral criterion.**
This is a small, reproducible state-dependent response under this dose/window;
it is not evidence that the two states are identical, and it is not a positive
result under the registered criterion. The threshold must not be lowered after
seeing these data.

In the unpulsed state transfers, the recipient retains the donor's N-high or
G-high profile at every saved time through twelve units. This holds in both
reciprocal recipient contexts, both mechanics branches, both source clocks,
all four solver/tolerance variants and all three classification thresholds.
Thus the initial intracellular state affects the retained expression profile
despite a common initial recipient environment. It does **not** establish
autonomous identity: the ligand, secretion and neighboring chemistry remain
coupled and evolve. Nor can it establish an effect of division before the
matched undivided-mother comparison is completed.

## Numerical and provenance review

A separate [saved-array review script](../archive/study-reviews/2026-10-29-daughter-response/review_completed.py)
recomputed the interventions, sampled ligand balance, threshold labels,
solver/source-clock discrepancies, response integrals and decision bounds without
using the production response/evaluation helpers. It verified all 162 pinned
inputs/sources and 247 unique file hashes, including the completed control outputs.

| Check | Recomputed result | Registered limit |
| --- | ---: | ---: |
| Full-network solver/tolerance maximum log discrepancy | 9.75 × 10⁻⁹ | 10⁻⁵ |
| Full-network source-clock maximum log discrepancy | 1.38 × 10⁻⁴ | 0.01 |
| Sampled relative ligand-budget residual | 2.32 × 10⁻¹⁵ | 10⁻⁸ |
| Largest source-clock discrepancy in the primary effect | 2.27 × 10⁻⁷ | Enters the five-times-uncertainty rule |
| Largest solver/tolerance discrepancy in the primary effect | 9.98 × 10⁻¹⁰ | Enters the five-times-uncertainty rule |
| Native-copy shams | Exact |

The sampled state arrays are finite and positive. Endpoint classifications
agree across source clocks, solvers and tolerances. Internal adaptive solver
states are not all saved; their positivity checks remain execution-time checks,
not independently reconstructed checks in this review. The no-division control
pair has a recorded maximum chemistry discrepancy of 1.06 × 10⁻⁸ and effective
phase discrepancy of 5.64 × 10⁻⁸, but its independent ODE reference is still
mandatory before acceptance.

## Why the job stopped and what comes next

The exception is a Python multiprocessing `PicklingError`: the dynamically
loaded module `response_amount_audit` is not registered as an importable module.
Its `solve_job` function therefore cannot be sent to spawned worker processes.
The loader creates and executes the module without registering it in
`sys.modules`. This is an execution failure before reference integration;
it is not a demonstrated numerical or biological failure of the control.

The next task is a separate recovery with an importable worker entry point and
a real spawned-worker regression check. Preserve this failed attempt and its
pinned sources. Reuse the hash-verified daughter data and two completed GPU
controls; finish their missing reference audit, then run the two combined-feedback
controls and the registered mother screen. Retain all original doses, horizons,
thresholds and acceptance limits. Do not launch a larger challenge or stronger
pulse to convert this small effect into a positive result.

[Machine-readable review](daughter_response_review.json) ·
[Registered design](daughter_response.md) ·
[Original daughter assessment](daughter_response_daughters_assessment.md)
