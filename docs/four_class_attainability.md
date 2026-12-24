# Can four marker classes distinguish the stationary circuits?

Before fitting a clock, check whether the proposed observable distinguishes the
models under the assumed measurement rule. This is one bounded algebra and
calibration-label reconstruction audit. It creates no trajectories, roots,
kinetic fits, noise fits or new developmental histories.

## Conditional structural question

For a declared rectangular observation rule, a cell is high in N when
$N>c_N$, and high in G when $G>c_G$. The four quadrants are EPI-like
(high N, low G), PRE-like (low N, high G), DP (both high) and DN (both low).
These names denote the rule's outputs, not validated biological identities.
Equality belongs to low; the old strict low-G binary convention is not
silently substituted at ties.

If every stationary point lies on a decreasing N/G relation, **DP and DN
cannot both occur with common thresholds**. A DP point would exceed a DN point
in both coordinates, contradicting inverse ordering. Either DP or DN alone
can occur: a decreasing curve does not force DP fraction to zero. Shared
strictly increasing, noiseless marker maps preserve this partial ordering.

The current circuit obeys that relation at intracellular equilibrium, with
common coefficients, the same effective input in both equations and no
growth/dilution. The [stationary constraint](regulatory_constraint_assessment.md)
is global under those assumptions. The published comparator's
[three found roots](published_circuit.md) are also inversely ordered; that
finding is not a global theorem for all its states or parameter sets.

The test enumerates every independent threshold-placement region for the
three saved comparator roots and a declared synthetic three-point illustration
of the current curve. It asks which class combinations are possible. Points
are not populations, and attainable class combinations do not give frequencies,
basin occupancy, transitions or developmental accessibility.

## Does that rule describe the experimental labels?

Author `Identity.km` labels came from a joint-marker classification pipeline.
They are not assumed to be independent high/low cuts. For fixed labels on the
prepared processed-marker scale, the possible cut in each channel must satisfy

$$
\max(x_{\mathrm{low}})\leq c < \min(x_{\mathrm{high}}).
$$

The interval exists only if its lower bound is strictly below its upper bound.
An absent side gives an unbounded interval, not a measured calibration.
The audit reports these constraints and conflicting witness rows without
selecting cuts or fitting an approximate classifier. It keeps all four classes,
including rare DP and DN cells.

Groups are individual embryos, litter/sampling-point/arm groups, and pooled
starting or endpoint samples. Starting and endpoint scales are never pooled
together. Per-embryo DP/DN coexistence is descriptive; it does not reject a
biological mechanism without the observation and uncertainty assumptions.
Cells and reconstruction groups are not extra replication units: there are
four reused experimental litters. Exact duplicates are retained in primary
results and removed only in the declared sensitivity.

## A distinct ambiguity from label reconstruction

The bounded monotone map

$$
z=\alpha\,\operatorname{sigmoid}\left[
\operatorname{logit}(c/\alpha)+(x-t)/s\right]
$$

obeys $z>c$ exactly when $x>t$ for positive $s$. Re-anchoring it at different
latent cuts preserves every observed quadrant label. Yet one unchanged
synthetic latent point $(5,5)$ is DP with cuts $(4.5,4.5)$ and DN with cuts
$(5.5,5.5)$. Both witnesses use $\alpha=10$ and the same raw thresholds and
widths. This shows why even four-class reconstruction need not identify a
simulated state's marker class. The witness is not a plausible calibrated
instrument model, an estimate of noise or an actual biological/circuit state.

## Registration and stopping rule

[Protocol](four_class_attainability_protocol.json),
[runner](../benchmarks/stage_response/four_class_attainability.py),
[exact constraint helpers](../benchmarks/stage_response/quadrant_feasibility.py).
Sources and allowed input hashes are frozen before the new reconstruction is
evaluated. No late Saiz or reserved NG outcomes are opened. Earlier rank and
transient-search failures remain unchanged.

Every possible outcome leaves the model comparison **blocked on the
measurement map**. A failed rectangle is a failure to reconstruct fixed labels
with that rule, not a model rejection. A successful rectangle supplies a set of
compatible cuts, not calibrated activity units or observation uncertainty.
Close this single audit after reporting; no threshold, clock or noise search
follows its result.
