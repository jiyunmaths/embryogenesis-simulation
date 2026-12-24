# Formed profiles carry conditional intracellular memory

## Decision

The completed, independently qualified assay supports **cell-intrinsic
regulatory memory under an identical supplied receptor signal**. In all 24
selected preparation pairs, G-origin and N-origin cells reach different stable
states without neighbors, regenerate their activities, recover after an
initial-state disturbance and respond differently to the same weak signal
pulse before returning. Standardizing receptor and ERK initial states does
not erase this distinction.

This is a narrower and more informative claim than unqualified autonomous
identity. In closed isolation, with only their own evolving ligand perceived,
the same two origins converge to a common coexpressing state. Blocking
reception also removes the distinction. The supported memory is internal,
but its maintenance requires a permissive supplied input in this assay.

## What was tested

The [method](intrinsic_memory.md), [registration](intrinsic_memory_protocol.json)
and [source-only mathematical precheck](intrinsic_memory_precheck.json) were
fixed before new transfer outcomes. No kinetic coefficients, targets, doses,
duration or acceptance limits changed after outcomes.

Use the native unchallenged G/N/R/E states from the qualified
[local instruction assay](local_profile_challenge_assessment.md). Its
preselected common strict G and N targets supply one pair from each of the
same **24 reused chemical preparations**, at both inherited source clocks.
These are not new independent zygote histories. Selection conditions this
assay on formed, resolved source profiles; 24/24 is not a success rate across
all cells or all formation outcomes.

Each target enters its own fixed-capacity compartment. Extracellular ligand
is washed to the original progenitor value, $S_0=0.05854575468468396$, with
the wash amount recorded. Native G/N/R/E is preserved. There is no transport,
noise, mechanics, growth, division or neighbor. The common-input context is
an **idealized receptor-input clamp**, not a simulated physical perfusion bath.
Endogenous ligand continues to evolve in every context; in the common-input
and blocked contexts it is explicitly disconnected from reception.

All cells use the same published four-variable circuit and kinetic
coefficients. Neither G/N labels nor source-dependent equations lock a fate.
The comparison contains native starts, a 10% mix toward the common progenitor,
an R/E reset, and a common 10% receptor-input pulse during elapsed 100–110.
The horizon is 200 model time units, not calibrated hours. Strict profile
retention uses ten-unit G/N means ending at 150 and 200. Recovery also requires
return to the corresponding verified full five-variable stable root.

## Results

Counts below require agreement across **both inherited sources**; BDF and
Radau give the same decisions. Profiles, interventions, clocks and solvers
are nested within the 24 preparations.

| Reception and circuit | Pairs meeting the memory criterion | Native pairs reaching the same stable root | Outcome from the two origins |
|---|---:|---:|---|
| Identical supplied $S_0$, intact circuit | 24/24 | 0/24 | Distinct strict G and strict N |
| Own evolving ligand only | 0/24 | 24/24 | Same coexpressing profile |
| Receptor input blocked | 0/24 | 24/24 | Same strict N profile |
| Supplied $S_0$, direct G/N autoactivation removed | 0/24 | 24/24 | Same intermediate profile |

Under common input, the stable normalized profiles are approximately

$$
(g,n)_{G\text{-origin}}=(0.844714,\;0.074611),
\qquad
(g,n)_{N\text{-origin}}=(0.001353,\;0.993804).
$$

Their G/N root separation is 0.882092 RMS, above the registered 0.05 limit.
These are the same two equilibria reached repeatedly, not 48 different
identities. Full five-variable linearizations have largest real eigenvalue
$-0.0825$; this is the uncoupled ligand-loss mode. The intracellular
four-variable blocks are also stable, with largest real eigenvalues
approximately $-0.311222$ and $-0.673743$ for G and N, respectively.

All 24 pairs recover both native roots after the 10% progenitor mix and after
R/E reset. The latter supports storage in the G/N distinction under this
particular upstream reset, rather than requiring inherited receptor/ERK
differences. It does not establish recovery after every possible disturbance.

The weak pulse gives origin-dependent G/N window responses. Approximately,

$$
\delta(g,n)_G=(0.031249,\;-0.018690),
\qquad
\delta(g,n)_N=(0.000436,\;-0.000641).
$$

The maximum component of their difference is 0.030813, above the declared 0.01
response floor. Both profiles return to their corresponding native root in
24/24 pairs; the maximum later G/N/R/E discrepancy from native is
$1.66\times10^{-7}$. Thus the strongest registered combination—conditional
memory, R/E-reset recovery and distinct pulse responses with return—is met
in **24/24 selected pairs**. These are model regulatory responses, not measured
lineage functions.

The distinction is actively regenerated. In native common-input cases,
integrated new dominant-marker production is approximately 183–203 times its
initial amount across the two origins. Under the linear G/N/R loss terms,
the passive fraction of initial stock is at most
$e^{-200}=1.38\times10^{-87}$. This is a within-model accounting bound, not
measured protein turnover. ERK counters represent activity flux and do not
receive this protein-stock interpretation.

![Distinct profiles and support conditions](images/intrinsic-memory-profiles.png)

Final 190–200 G/N means and independently verified stable roots. Coincident
points can hide one origin's color when both origins merge. Shaded corners
show the unchanged strict observation bands; those bands do not define the
number of possible attractors.

![Recovery and regeneration](images/intrinsic-memory-restoration.png)

Recovery distances and production ratios are separate tests. Log-distance
plots display values below $10^{-14}$ at that plotting floor; it is not an
acceptance threshold or a nonzero measurement.

## What the controls explain

**A common input supports an internal choice, rather than specifying which
choice to make.** Both origins receive exactly the same signal and use the
same equations. Their different stable outcomes therefore depend on their
intracellular states. Neighbor-specific input and self-secreted ligand do
not continue to encode the choice in this context.

**This choice is not self-sufficient in closed isolation.** Autocrine cases
return to the common progenitor-like root, approximately
$(g,n)=(0.436148,0.808573)$. Blocked cases merge near $(0,0.995808)$.
The precheck separately proves that unchanged closed-cell kinetics cannot
support a stationary strict G state: low N permits too little self-produced
ligand to balance the required regulatory production and loss. This proof
does not classify nonstationary attractors or every intermediate state.

**The autoactivation intervention removes state choice for the tested starts.**
Both origins converge to the same stable root near
$(g,n)=(0.029012,0.436037)$. This continuous merging matters: deleting the
production terms also lowers maximum production below both original strict
bands, so band loss alone would be a trivial capacity effect. The intervention
changes drift and capacity; it does not isolate feedback topology from
production amplitude or establish a biological knockout mechanism. Finite
endpoint-seeded searches do not prove a globally unique attractor.

The ablated cells still respond to the pulse, but both origins respond almost
identically: origin-dependent contrast is only about $10^{-5}$, below 0.01.
Its registered pulse-return flag is 0/24 for a further specific reason:
unperceived ligand has not met the full five-variable settling limit by 200
(normalized residual distance about $4.27\times10^{-5}$ versus $10^{-5}$).
G/N/R/E has returned within 0.000731 of native and roots agree. Keep the
failed full-state flag; it is not evidence of reprogramming or irreversible
intracellular change.

**Strong-cue rewriting and weak-perturbation recovery are compatible.** The
earlier effective opposing cues produced 0/24 recovery of the old allocation
after withdrawal. That tests large state changes under opposing instruction
in a connected population; basin crossing was not established there. The
present positive result tests return within a
basin under standardized input. A memory can be locally stable and still
rewritable by sufficiently strong instruction. The two assays are not matched
geometry/localization controls.

![Memory hierarchy and common-pulse responses](images/intrinsic-memory-support-response.png)

The source clocks are shown separately, with their intersection as the robust
count. Loss of origin-specific response contrast in the ablation does not mean
loss of signal responsiveness. Lines join the four recorded observation
windows, rather than claiming continuous-time sampling at every point.

## Numerical qualification and provenance

Twenty focused preflight tests pass. All **2,304 cases / 6,912 segments** finish
in 371.78 seconds including producer summary, using four single-thread CPU
workers. All 6,926 producer gates, 365,148 independent checks and ten independent
numerical gates pass. Principal errors are:

| Check | Maximum | Registered limit |
|---|---:|---:|
| Normalized BDF/Radau physical path | $3.01\times10^{-9}$ | $10^{-6}$ |
| Normalized G/N window | $1.61\times10^{-10}$ | $10^{-6}$ |
| Relative regulatory amount balance | $7.35\times10^{-15}$ | $10^{-9}$ |
| Relative ligand amount balance | $6.80\times10^{-15}$ | $10^{-9}$ |
| Categorical solver disagreements | 0 | 0 |

The independent reader reconstructs rates, windows, budgets, source copies,
pulse boundaries, full five-variable roots, finite-difference Jacobians and
spectra. Both inherited sources agree on all categorical outcomes; continuous
source differences remain saved. A read-only audit repeat matches exactly
apart from runtime, and an intentionally altered positive preparation count
is rejected. All 543 parent-archive files remain unchanged.

[Full descriptive metrics](../archive/study-launches/2026-11-14-intrinsic-memory/assessment_metrics.json)
and [repeat/corruption verification](../archive/study-launches/2026-11-14-intrinsic-memory/verification.json)
retain the individual source/solver outcomes. Data are saved in
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/intrinsic-memory-v1`.

Result SHA-256:
`344a19f55a7572007307bd4daa0a20a91952977f8c66e99b374616603cc7cf0e`.
Independent audit SHA-256:
`52788f23b946a635f4a1af227baad00236426dbc17660eac360c1d41038912a4`.

## Scope and next decision

This closes the registered intrinsic-memory battery with a positive conditional
result and negative stronger support controls. Do not expand doses, times or
targets to seek unqualified autonomy. Multiple stable states are an imposed
capability of the published circuit; the new evidence is that profiles formed
in our simulations occupy, regenerate, recover toward and respond from those
intracellular basins. Other stable coexpressing states remain possible.

Biological identity, experimentally calibrated function, population-wide
two-lineage resolution, robust inheritance during moving development and
independent-zygote reproducibility remain open. The next distinct scientific
question is whether this conditional memory survives movement and division
when full local ligand coupling is restored, using matched common-input
controls. Keep those developmental tests separate from the positive isolated
cell result and the still-open experimental observation model.
