# Post-division state-context challenge: completed assessment

**Transferred N/G profiles persist in every tested daughter context and every
undivided counterpart.** This is finite-window state persistence in a coupled
chemical network. It does not show that division creates memory or that cells
have acquired autonomous identities.

The [registered protocol](daughter_context.md),
[configuration](daughter_context_config.json) and
[launch record](daughter_context_launch.json) precede the integrations.
The [separate read-only review](../archive/study-reviews/2026-11-05-daughter-context/review.json)
and its [code](../archive/study-reviews/2026-11-05-daughter-context/review.py)
verify the primary outcomes and explicitly separate the post hoc input
diagnostics below. Original outputs remain on data4 under
`output/studies/whole-generation-context-h1203`.

## What was tested

Use all 64 daughters at the t=24 endpoint of the whole-generation experiment,
plus all 32 cells in its no-further-division control, in **one reused history,
1203**, material feedback with chi=0. Each source has both original timesteps.
Sort opposite-profile addresses to form 32 daughter pairs and sixteen
undivided pairs. In each separate assay, exchange the two cells' actual N/G
concentrations reciprocally. Other cells, volumes, conductances, secretion/
uptake capacities and all initial ligand amounts remain intact. Record the
N/G amount change from unequal recipient volumes.

Geometry stays fixed; the finite ligand network continues to evolve and
respond to secretion. Run each challenge for twelve units, with native and
literal self-copy sham controls. This replaces intracellular states at two
sites; it does not move physical cells, impose a constant ligand reservoir,
or test co-evolving mechanics during the challenge.

## Registered outcomes

| Source context | Reciprocal exchanges | Challenged cells | Donor-profile endpoints | Resolved donor-nearer endpoint and late mean |
| --- | ---: | ---: | ---: | ---: |
| Undivided 32-cell tissue | 16 | 32 | 32 | 32 |
| Post-division 64-cell tissue | 32 | 64 | 64 | 64 |

All endpoint counts agree at the strict, primary and loose thresholds,
between source clocks and across every solver/formulation variant. Native
profiles remain stable, and native/sham trajectories are bitwise identical.
There are no intermediate endpoints or excluded contexts. No transient
source-clock classification disagreement appears in this new frozen assay.

**The retained profile is the transferred donor profile**, which is opposite
to the recipient's original native class. These results do not mean that
challenged daughters resisted the initial state replacement. The copied
state remains donor-like after twelve units of full chemical evolution.
Untreated recipient and donor trajectories provide the matched references.

Positive continuous nearness means closer to the native donor than to the
native recipient in log(N,G) space. Refined-clock endpoint nearness is
7.365–7.749 in the 32-cell contexts and 7.577–7.800 in the 64-cell contexts;
the final-unit mean gives the same conclusion. Every target passes the
registered 0.01 floor and fivefold numerical/source-clock uncertainty rule.

All 64 daughter-minus-mother nearness comparisons are numerically resolved
and positive: endpoint differences range from 0.02852 to 0.33520, with the
same direction for the late mean. This is a change in the declared distance
score across developmental contexts. The native class separation also differs
between the two tissues, so a larger raw score is not proof of stronger
memory. Geometry, cell number, chemical levels and ligand histories differ;
division is not isolated as the cause. In categorical terms both groups
show the same complete donor-profile persistence.

## Why this is a permissive context test

The following is an **explicitly post hoc mathematical diagnostic**, not a
new acceptance rule. Opposite N/G profiles do not necessarily receive strongly
opposing extracellular inputs. At the initial refined endpoints, the median
ligand difference between opposite-profile pair members is about **8.65%**
in the 32-cell tissue and **3.04%** in the 64-cell tissue.

The intracellular equations permit two states under the same fixed local
ligand input S. At a steady state,

$$
G=\frac{S}{1+N^2},\qquad
\left(\frac{S}{K}\right)^4=
\left(\frac{\alpha}{N}-1\right)(1+N^2)^2.
$$

A fold is where this stationary curve turns. Differentiation gives

$$
4N^3-3\alpha N^2+\alpha=0.
$$

For the unchanged alpha=10 and K=0.9, the two folds occur at
**S=2.08812 and S=5.17455**. Between them the fixed-input intracellular
subsystem has two locally stable expression states separated by an unstable
one. This calculation concerns N/G at a held input; it is not a stability
analysis of the full evolving ligand network.

| Challenged cells | Ligand range over saved samples and accepted steps |
| --- | ---: |
| Undivided counterparts | 4.11382–4.83467 |
| Daughters | 4.33949–4.74071 |

All checked inputs lie inside that local coexistence interval. The observed
environments therefore permit both profiles rather than supplying a unique
opposing instruction. This helps explain why exchange does not restore the
recipient's original class. It does not mathematically prove the coupled
system's attractors or exclude rate-dependent transitions under another cue.

As a separate diagnostic, dividing nearness by the native donor/recipient
separation gives 0.9654–0.99997 for undivided cells and 0.98635–0.999998 for
daughters. Both groups are close to the donor reference; the overlapping
ranges reinforce the limit on interpreting the raw generation difference.

## Numerical acceptance and execution

The service completes at **09:09:50 EST on 5 November 2026**. Integrations and
the registered audit take **154.8 seconds**, using eight single-thread CPU
workers. All 520 integrations, 104 source-clock contexts and **52 paired
contexts** complete with acceptance. Outputs occupy about 0.73 GB, including
accepted internal-step histories. No new GPU path or independent history is
added.

| Check | Maximum discrepancy | Limit |
| --- | ---: | ---: |
| Five solver/formulation variants | 2.72e-9 in sampled log concentration | 1e-5 |
| Source-clock comparison | 0.003842 in sampled log concentration | 0.01 |
| Incremental ligand budget | 4.27e-15 relative | 1e-8 |
| Native versus sham | Bitwise equality | Exact |

All accepted and sampled states remain finite and positive without clipping.
One SciPy BDF arithmetic warning is preserved in the log; the saved-state,
budget and independent Radau/concentration checks pass. No solver, threshold,
duration or precision was changed in response. Nineteen focused tests cover
intervention semantics, the independent equations/Jacobian, spawned execution,
source-mutation rejection and a complete synthetic assessment. The separate
read-only review verifies 1,145 input/output hashes and reconstructs 192
target/source-clock readouts.

## Decision and limits

Close this bounded exchange comparison. **Post-division chemical state can
persist after transfer into opposite-profile sites in this finite, adapting
network; the same behavior already exists without division.** Geometry alone
does not fix the observed twelve-unit assignment under this intervention.

The earlier whole moving-trajectory classification failure remains failed.
This new endpoint assay qualifies its own outcomes, not the old transition
times or inheritance gate. Cells, pairings, solvers and clocks remain nested
within history 1203; there is no population success-rate estimate, biological
identity, ligand-independent autonomy or irreversible commitment result.

A more discriminating identity challenge needs a declared signal excursion
that leaves the coexistence interval for a sufficient duration. More exchanges
within the same permissive input range would not answer that question.
Broader developmental replication also remains open. No further challenge,
larger cohort or moving run is queued automatically.
