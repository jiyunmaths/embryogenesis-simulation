# Local instruction while the population divides

This bounded test asks whether a G-dominant regulatory state can form during
division, actually switch to N under a local opposing signal, and then recover
G or retain N after the signal is withdrawn. The
[protocol](growing_identity_challenge_protocol.json) fixes the inputs, clocks,
target rule and numerical gates before scientific production. The code is
under validation; this document does not report a result.

The preceding [signal-history and contact-recovery comparison](identity_feedback_recovery_assessment.md)
shows that supplied temporal signals can support formation and that restoring
contacts permits some lost G profiles to return. None of its challenged
families had acquired strict N. Here an observed opposing state is required
before interpreting recovery after a switch.

## Eight matched arms, with full ligand dynamics

Cross shared versus local ligand, undivided versus growing populations, and
sham versus pulse reception. All 24 preparations remain in each arm. Start
with 16 identical coexpressing cells and the unchanged published regulatory
circuit; no identity label enters its equations. These are changing
compartment graphs, not new zygote histories or moving 3D cells.

The four context/count prefixes evolve from 0 to 100. Growing populations
split at 50, while fluctuations still operate. At 100 each exact prefix state
forks into a sham and a pulse continuation. Growing populations split again
at 125, during the instruction. The pulse ends at 150; observations at 175
and 200 test behavior 25 and 50 model-time units after withdrawal. Thus one
division occurs during noisy formation and one during instruction, rather
than two divisions during initiation.

For local ligand, each cell has concentration $F_i$, capacity $V_i$, secretion
rate $q_i$ and degradation coefficient $k_f$:

$$
V_i\frac{dF_i}{dt}
=V_i(q_i-k_f F_i)+\sum_j g_{ij}(F_j-F_i).
$$

The finite-volume material ring uses $g_{ij}=D/\ell_{ij}$,
$\ell_{ij}=(V_i+V_j)/2$ and $D=0.0825$. Face area is one. This is a declared
one-dimensional transport preparation, not a calibrated 3D contact law.
Shared ligand instead uses the volume-weighted secretion rate of the whole
finite population. In either case, secretion, degradation and conservative
redistribution continue throughout the pulse; there is no ligand wash or
external physical reservoir.

Only receptor input changes during the pulse:

$$
S_i(t)=
\begin{cases}
0.25F_i(t), & \text{target descendants, }100\leq t<150,\\
F_i(t), & \text{otherwise}.
\end{cases}
$$

The factor multiplies endogenous ligand. It is not a supplied concentration
of 0.25. Physical ligand $F_i$ and perceived signal $S_i$ are saved separately.

## Division, fluctuations and conserved amounts

Daughter capacities are 0.45 and 0.55 times the parent's capacity. Both
daughters copy its G/N/R concentrations, ERK activity fraction and physical
ligand concentration. All molecule amounts, cumulative production/loss,
exchange counters, initial origins and stochastic corrections partition in
the same capacity fractions. Total capacity remains 16. This increases cell
count without continuous tissue growth or mechanical cytokinesis. It differs
from the earlier mature-tissue assay's equal-G/N/R-amount partition.

Before 100, G/N/R fluctuations have concentration variance proportional to
$(p_i+d_i)/(\Omega V_i)$ with fixed $\Omega=100$. Smaller daughter capacities
therefore have stronger concentration fluctuations. Division changes both
transport and fluctuations, so its effect is not a pure inheritance effect.
ERK and ligand have no added stochastic term. Signed noise and nonnegativity
projection amounts are retained separately from true initial amounts.

The two timesteps are 0.000625 and 0.00125, coupled by a temporal Brownian
bridge. A single orthogonal daughter rotation at 50 preserves the maternal
noise and supplies independent daughter increments. All random generators
stop at 100; the second split is deterministic. New branch seeds are fixed
alongside the reused fresh maternal/temporal seed set. Old growing-study
arrays belong to another seed set and are not matched by preparation ID.

## Select the target before the pulse

For each preparation and context/count prefix, select the lowest current
cell index that is strict G in both ten-unit windows ending 90 and 100 at
both timesteps. Pulse this one current cell and its later daughters. Its
first-birth sister remains untreated. Track the current challenge parent and
original 16-cell ancestry separately.

A preparation without a target stays in the all-24 denominator and has an
empty pulse mask. There is no replacement target, stronger dose or longer
exposure. Later sham stability, cue efficacy and recovery never determine
eligibility. Different arms may select different cells or have different risk
sets; their conditional responses are not a pure division or context effect.

The unchanged bands use G/N activities normalized by 2.202 and 1.856. Strict
G means normalized G at least 0.8 and N at most 0.1; strict N reverses these.
Coexpression means both at least 0.25; all remaining cells are Other. These
are operational regulatory profiles, not calibrated biological lineages.
Opposing formation additionally requires at least 2/16 of the total capacity
in each strict band at both 90 and 100. A selected G cell alone does not
establish population differentiation.

## Distinguish induction, recovery and persistent instruction

**Causal opposing instruction** requires every targeted descendant to be
strict N in the window ending 150, while its matched sham descendants remain
strict G. Normalized G must fall and N rise by at least 0.01 against the sham,
with G/N RMS displacement at least 0.01. If both arms become N, report an
opposing-state response or acceleration rather than cue-caused switching.
An ineffective pulse does not establish resistance or autonomous identity.

**Recovery after an actual switch** requires that instruction, every target
descendant back in strict G at 175 and 200, and instantaneous normalized
G/N/R/ERK RMS distance no more than 0.01 from its matching sham at both late
times. The sham must remain G. Report band recovery separately from this
stricter return. A failed late sham remains an outcome, not an exclusion.

**Persistent instruction** requires the verified switch followed by strict N
at both late windows while the sham remains G. This is not automatically
adoption of surroundings. A secondary local-only readout measures context
alignment using external current neighbor cells frozen at 100, excluding the
target's original ancestry and sisters. Track those cells and their subsequent
daughters, without expanding the set to entire original ancestral families.
Their measured N profiles must persist, and the target must become closer to
their weighted profile than to its original G sham. This alignment cannot
separate internal memory of instruction from causal neighbor support. Shared
pooling has no unique local neighborhood.

Both recovery and persistent instruction require actual new marker production.
Keep marker stocks and cumulative production at 100, immediately after the
125 event, and 150. For the relevant late marker, require post-withdrawal
production of at least ten times the larger of its actual 150 stock and its
allocated original 100 stock, plus ten actual post-event 125 stocks produced
after 125, evaluated at both 175 and 200. Subtract inherited production counters. The original-stock check
prevents a tiny marker amount after switching from making regeneration trivial.
Report the continuous production, proximity and sister-dispersion measurements
alongside the categories.

## Qualification and stopping

There are four noisy prefix arms, with noise-off controls, followed by 768
adaptive suffix paths: eight arms, 24 preparations, two source timesteps and
two solvers. BDF and Radau use tolerances 1e-11/1e-13, with exact boundaries
at 100, 125 and 150. Cells, daughters, timesteps and solvers are not additional
independent preparations. Four single-thread workers use an 8-GiB address-space
limit per process.

Freeze code and protocol before production. Check exact checkpoints, conservative
births, signed stochastic budgets, local CFL, all accepted-state finiteness,
independent rates/Jacobians, counter-subtracted regeneration and source/solver
decision agreement. Prefix projection checks use the actual noisy interval
and capacity-class denominators, without dilution by the later noiseless chase.
Nonuniform analytical checkerboard references test the deterministic prefix
against both adaptive solvers; they are numerical fixtures, not scientific
formation preparations.

Report all-24 formation, target availability, induced-switch, recovery,
persistent-instruction and unresolved yields; conditional denominators remain
explicit. Aggregate prefix convergence does not establish individual-cell
convergence. The selected-target response decisions must agree across source
clocks and solvers before a per-preparation response claim. An independent
saved-data reconstruction and falsified-count rejection precede interpretation.

Stop at the fixed dose and horizon, including no-target, ineffective-cue,
mixed-profile and failed-gate outcomes. An independent-cohort test follows
only once this comparison is qualified and interpretable. Neither result
alone establishes isolated-cell self-sufficiency, biological function or a
complete identity emerging during 3D embryogenesis.
