# Transport-coupling continuation: completed assessment

**No finite positive coupling threshold for disappearance of the equilibria was found. Instead, the low stable state approaches zero concentration as coupling vanishes. A large abrupt reduction can nevertheless make the original low state switch to the high branch while the low equilibrium still exists.** Existence of a stable state and retention after an intervention are distinct findings.

[Registered design](fresh_coupling_continuation.md), [results](../archive/study-runs/2026-10-14-fresh-coupling-continuation/summary.json), [independent roots and BDF review](../archive/study-reviews/2026-10-14-fresh-coupling-continuation/review.json), [implementation](../embryo/fresh_coupling_continuation.py).

## What changed

Multiply the entire target transport operator by a coupling fraction s, scaling both incoming chemical supply and outgoing transport loss. Keep reactions, geometry and clamped neighbor concentrations fixed. s=1 is the original context; s=0 removes transport completely. This is an externally maintained neighbor environment, not an evolving finite reservoir.

Scan all 144 previously accepted fixed contexts: three independent histories, four mechanical endpoint branches, three chemical backgrounds, two selected targets and two source clocks. The grid contains 298 distinct positive coupling values from 1e-8 through 1, plus exact zero. Also analyze the discriminant of the equilibrium cubic to detect repeated-root candidates between sampled values.

Trajectory spot-checks use a smaller, **preselected subset**: the first registered target in the untouched polarity branch for each history, at both source clocks. They are not trajectories for all 144 contexts. Start from both stable s=1 equilibria and abruptly change s to 1, 0.1, 0.01 or 0; separately apply a 1% perturbation to both species at each stable s=0.01 equilibrium. Integrate for 960 model units. No finite discriminant candidates were found, so the registered additional checks around a candidate were not triggered. Total: 60 trajectories.

## Equilibrium results and the zero-coupling limit

Every context has three positive equilibria at every sampled positive coupling: two locally stable and one unstable. No positive discriminant roots occur in (0,1]. A separate Bernstein-basis check finds strictly positive coefficients for the deflated discriminant on [0,1] in all 144 contexts, supporting the absence of a repeated-root event for the computed polynomials. These are floating-point checks, not interval-arithmetic proof for uncertain parameters. Stability was checked on the registered grid; an exhaustive continuous Hopf analysis was not performed.

Let p0 and q0 be the original activator and inhibitor inputs from clamped neighbors. As s tends to zero from above, the two small-activator branches satisfy

$$
a=sC+O(s^2),\qquad b=sq_0/\beta+O(s^2),
$$

where

$$
\beta C^2-q_0 C+p_0q_0=0.
$$

The condition q0 > 4 beta p0 holds in every context. The lower small-concentration branch is stable in this limit; the other is unstable. Both approach the zero-concentration boundary, while the high stable branch approaches a=b=1. The reaction term a²/b is undefined at a=b=0, so those boundary limits are not valid positive equilibria of the exact s=0 system.

At exact zero coupling the only positive equilibrium is a=b=1. Both sampled starts reach it in every trajectory spot-check. The loss of positive-domain bistability at zero is therefore a singular boundary limit, not the finite-coupling fold initially considered. This calculation does not establish that arbitrarily tiny modeled concentrations represent viable biological states.

## Abrupt withdrawal: existence does not guarantee retention

Both source clocks agree on all trajectory outcomes:

| Preselected history/context | Abrupt reduction to 10% coupling from original low state | Abrupt reduction to 1% coupling from original low state | Small perturbation around the low equilibrium at 1% coupling |
| --- | --- | --- | --- |
| 1101, untouched polarity / first selected target | Retains low branch | Switches to high branch | Returns to low equilibrium |
| 1102, untouched polarity / first selected target | Retains low branch | Switches to high branch | Returns to low equilibrium |
| 1103, untouched polarity / first selected target | Retains low branch | Retains low branch | Returns to low equilibrium |

The high-state starts remain on the high branch at every positive tested coupling. All trajectories settle and match a stable equilibrium within the registered tolerance. At s=0, both starts converge to the single positive equilibrium. The 1% local perturbation checks show directly that the low state remains locally stable even where the large withdrawal fails to retain it.

The difference in histories 1101/1102 is consistent with the old low-state concentrations lying outside the low branch's attraction basin after the sudden parameter change. We have not mapped the basin boundary, located an exact switching threshold, or demonstrated a rate effect. A slow ramp was not part of this experiment.

![Coupling branches and withdrawal outcomes](../archive/study-reviews/2026-10-14-fresh-coupling-continuation/coupling-continuation.png)

Lines show equilibria; triangles show the endpoint after an abrupt change starting from the original low equilibrium. The figure uses only the preselected spot-check contexts. Exact zero is omitted from the logarithmic coupling axis and assessed separately.

## Numerical review and execution

Five tests pass across the continuation and crossed-context modules, including the discriminant formula, complete input/loss scaling, equilibrium residuals and unresolved classification. Coarse/fine stable-root counts and discriminant candidates agree in all 72 paired context comparisons. All 30 trajectory pairs agree on settled status and matched equilibrium branch.

An independent scalar-bracketing calculation checks **128,880 positive roots**, with maximum concentration log discrepancy 7.54e-12. It verifies the original local Jacobian stability classifications and the discriminant formula. All 60 trajectories pass a third integration with independently reconstructed equations and BDF: maximum log discrepancy 3.94e-9, below 1e-5. DOP853/Radau discrepancy is at most 3.13e-10. All source and parent-input hashes remain unchanged.

Production took 47.5 seconds; review took 34.0 seconds. **Operational deviation:** the registered plan described two CPU workers, but this implementation executed the scan and trajectory checks serially with one-thread numerical libraries. This affects runtime only; no scientific parameters, horizons, thresholds or selected cases were changed. The deviation is retained rather than editing the pinned plan. Original pending-review records remain preserved; acceptance is recorded separately. Manuscript and results ledger are unchanged.

## Interpretation and next priority

The model supports two different local chemical states under maintained positive neighbor coupling, including very weak coupling. But a currently occupied state can be lost by an abrupt change without the corresponding stable equilibrium disappearing. This adds a distinction between **equilibrium existence, attraction-basin accessibility and actual state retention**. It is not autonomous memory, because the low branch depends on continuing external chemical support and approaches the excluded zero boundary when that support vanishes.

**Next:** compare abrupt and gradual withdrawal to the same 1% coupling in these preselected contexts, with matched final observation windows. That directly tests whether the route to the same final environment changes state retention. Finite evolving reservoirs and moving geometry remain separate follow-ups. No further assay is launched here.
