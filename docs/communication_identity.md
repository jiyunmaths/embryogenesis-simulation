# Communication, formation and loss of regulatory choices

This bounded study addresses two questions left by the qualified
[fresh formation study](fresh_identity_assessment.md) and
[endogenous continuation](endogenous_identity_assessment.md). Why does local
ligand destabilize many G profiles? Does communication help create opposing
choices, or mainly provide support for choices available inside each cell?

The [machine-readable protocol](communication_identity_protocol.json) fixes
the comparisons before new outcomes. Both parts reuse the same 24 fresh
chemical preparations. There are no new zygote histories, fitted parameters,
new noise seeds, physical cell movement or changes to intracellular kinetics.

## Formation from identical progenitors

Sixteen identical coexpressing cells begin with the original ligand and the
published G/N/R/ERK circuit. Compare four reception environments:

| Environment | Physical ligand | Receptor input |
| --- | --- | --- |
| Shared | Finite, capacity-weighted common pool | Common endogenous ligand |
| Local | Secretion, loss and conservative ring exchange | Own local ligand |
| Autocrine | Own secretion and loss; no exchange | Own evolving ligand |
| Common | Own secretion and loss continue | Fixed original S0 |

The common condition is an idealized receptor-input clamp. It is not blocked
reception or a physical bath, and it does not inject ligand into the amount
budget. The autocrine condition has full ligand dynamics and reception, rather
than a zero-signal intervention.

Use the original four batches, 24 preparation IDs, Gaussian streams and
Brownian bridges. Noise is on during 0–100 and off through 200, with matched
noise-off controls. Steps remain 0.000625 and 0.00125. The unchanged chemical
Langevin law makes fluctuations depend on current production and loss, so
equal random draws do not imply equal realized noise after the contexts diverge.
Record projection corrections and per-cell gene/ligand amount accounting.

The shared arm is recomputed by the new fast kernel solely to validate it
against the frozen parent. Its states, windows and ligand counters must pass
the registered anchor limits before new context outcomes are interpreted.
It is not another formation cohort. Noisy and noise-off results retain every
cell, coexpressing state, failed preparation and source-step discrepancy.

An opposing preparation has at least two strict N and two strict G cells at
each ten-unit window ending at 100, 150 and 200. Strict profiles use the
unchanged normalized thresholds: dominant activity ≥ 0.8 and opposite activity
≤ 0.1. Report final-only opposition and nearly resolved populations separately.
The latter additionally require at least twelve strict cells. Neither means
complete tissue differentiation.

## Causal reception controls on formed populations

Start every raw cell from both qualified formation endpoints, without washing
ligand or selecting targets. Restrict this part to undivided 16-cell populations
to separate signaling from division. Continue for 200 units; boundaries at
50, 75, 100 and 125 are identity events, not births or rewiring.

An independent donor and a receiver are integrated synchronously. The donor
has the original closed local or shared dynamics. Every receiver retains full
local physical ligand production, loss and conservative exchange:

$$
\dot F_i=q(N_i)-k_F F_i+\frac{1}{V_i}\sum_jg_{ij}(F_j-F_i).
$$

Here $q$ is the unchanged state-dependent secretion law, $k_F$ is ligand loss,
$V_i$ is compartment capacity and $g_{ij}$ is a symmetric conductance. Only
the receptor input $S_i$ differs between interventions:

| Mode | Receptor input | Purpose |
| --- | --- | --- |
| Local replay | Donor local F_i | Validate the pipeline against the parent local dynamics |
| Local-mean replay | Capacity-weighted mean of donor local F | Remove spatial heterogeneity while preserving the failed local population's mean trajectory |
| Local-floor replay | max(donor local F_i, 0.056) | Remove low-input excursions while retaining the rest of the local waveform |
| Shared replay | Donor shared F_i | Supportive waveform benchmark against parent shared chemistry |

Donors receive no feedback from receivers. These are reception interventions,
not autonomous receiver populations. Distinguish each receiver's perceived
input from its physical ligand. Independent amount budgets must pass for
both populations; no external receptor control is counted as ligand secretion.

Synchronous integration avoids interpolation of saved input histories. Local
replay reproducing its donor and shared replay reproducing shared chemistry
follow from uniqueness of the equations. They are validation benchmarks,
not new replication or new evidence for intracellular multistability.

The floor is continuous but has a kink. Its analytic derivative is one above
the floor and zero at or below it, with the inactive-side generalized
derivative chosen at equality. Independent Jacobian checks use central finite
differences away from the kink and second-order, branch-preserving one-sided
differences near it; no Jacobian tolerance is relaxed.

The floor 0.056 is the previously tested low receptor cue. It is not the
G-branch fold, approximately 0.05332175, and it was not optimized here.
Existing data inspected before registration show that 49/50 stable G origins
cross the sampled fold level on local undivided paths, yet five of those
later meet retention. Thus crossing, temporary strict-band departure and
lasting state change must remain separate measurements. Equilibrium folds
alone do not establish dynamic switching or its cause.

## Measurements, qualification and stopping

Retain all 24 preparations as the primary denominator. The 143 stable N and
50 stable G origins are a conditional measured subset, not independent
replicates. Causal retention requires the original strict band at windows
100, 150 and 200; regeneration also requires ten newly produced initial
dominant-marker amounts. Report late recovery separately. The full preparation
criterion also retains its original formation and origin-abundance conditions.
No new inheritance claim is made without a division in this assay.

For the prespecified preparation-level contrasts, report paired effects,
standard errors, individual IDs and both source clocks. A resolved effect
requires an absolute difference of at least 0.25, greater than two paired
standard errors, and agreement of direction and decision across numerical
methods. This operational rule is not a significance or equivalence test.

The causal maximum is 384 paired donor/receiver paths, with BDF and Radau at
rtol 1e-11 and atol 1e-13. Four single-thread workers and bounded memory are
used. Independently reconstruct rates, Jacobians, windows, source arrays,
amount balances, anchor agreement and reported decisions. Formation retains
the qualified parent aggregate timestep gates; exact stochastic cell selection
is reported separately and is not promoted by an aggregate pass.

Freeze sources and a source-only precheck before production. Preserve all
qualified parents and previous failures. Close both fixed comparisons after
assessment, including negative or unresolved outcomes, without adding seeds,
noise levels, diffusion values, kinetic changes, receptor floors or longer
windows to obtain a favorable answer.
