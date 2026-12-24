# Reconciling identity-formation studies

This is a comparison of completed, differently designed model assays. It is
not a new simulation or a pooled estimate of embryo differentiation. The
regulatory circuit and its multistability are imposed; the individual cells'
activity profiles are measured outcomes. Neither the noise scale nor the
activity bands are calibrated biological measurements.

## Starts, noise and observations

| Study | Initial cells and ligand | Noise and population | Division and transport | Registered formation readout |
| --- | --- | --- | --- | --- |
| [Noise formation](noise_formation_assessment.md), [protocol](noise_formation_protocol.json) | 16 identical cells: $(G,N,R,E)=(0,0,2.8,0.25)$; ligand 0.066. They begin with zero G and N, then express both. | 96 paired populations per context; no noise and $\Omega=10000,3000,1000,300,100$; G/N/R noise continues to time 300. | No division. Finite shared pool, conservative local ring, or noise-free shared-path receptor clamp. | At time 300, mean non-coactive fraction at least 0.05 in a communicating context, with a uniform noise-off control. This need not contain both strict types. |
| [Fresh formation](fresh_identity_assessment.md), [protocol](fresh_identity_protocol.json) | 16 identical coexpressing cells: $(G,N,R,E)=(0.960398,1.500711,2.541108,0.211485)$; ligand $S_0=0.0585458$. | 24 new chemical preparations; $\Omega=100$ through time 100, then noise off through 200; paired Brownian-bridge source steps. | No division during formation; finite endogenous shared ligand. Later prescribed splits belong to the separate transfer/memory assay. | At least two strict G and two strict N cells at **each** 10-unit window ending 100, 150 and 200. The full battery further requires stable origins and memory/challenge/inheritance gates. |
| [Communication formation](communication_identity_assessment.md), [method](communication_identity.md) | Same initial coexpressing state and same 24 preparations as fresh formation. | Same $\Omega=100$, noise window, source streams and source steps as fresh; noise-off controls. | No formation division. Compare shared pool, local ring, secretion without exchange, and a fixed $S_0$ receptor override. | Same retained-opposition criterion as fresh. The shared replay is an implementation anchor, not a second cohort. |
| [Growing challenge](growing_identity_challenge_assessment.md), [protocol](growing_identity_challenge_protocol.json) | Same coexpressing start and $S_0$ as fresh. | 24 reused maternal chemical preparations with declared daughter streams; $\Omega=100$ through 100, then noise off. | Shared pool or local ring; undivided versus prescribed 16→32 at time 50 during formation, followed by 32→64 at time 125 during challenge. Total capacity remains 16. | At least 2/16 of **capacity**, rather than two cell counts, in each strict band in both windows ending 90 and 100. The time-125 division occurs after the formation readout. |
| [Independent growing repeat](independent_growing_identity_assessment.md), [protocol](independent_growing_identity_protocol.json) | Same coexpressing start and $S_0$. | 24 new chemical realizations with new declared streams; other settings retained. | Same shared/local and undivided/growing comparison. | Same capacity-based 90/100 criterion, with no additional zygote-derived histories. |

For these strict profiles, the dominant normalized G or N activity is at least
0.8 and the opposite activity at most 0.1; coexpression requires both at least
0.25. Window averages, normalization and full details are specified in each
registered protocol. Cells and daughters are nested within preparations;
timesteps and branches are paired comparisons, not extra replicates.

## What the outcomes actually say

In the older noise sweep, the shared-pool mean time-300 composition at
$\Omega=1000$ was 14.8% N-dominant, 0% G-dominant and 85.2% coactive. At
$\Omega=300$ it was 31.2% N, **4.5% G** and 64.3% coactive; the local ring
gave 26.6% N, **0.6% G** and 72.6% coactive. At $\Omega=100$, the shared
pool gave 47.2% N, 46.2% G and 5.1% coactive, while the ring gave 49.5% N,
11.6% G and 36.1% coactive. These are fractions of cells averaged over 96
populations, not counts of populations meeting the newer retained-opposition
criterion. The old formation criterion is met in the shared pool at 1000 and
in both communicating contexts at 300 and 100. It is therefore incorrect to
say that *any* formation, or the presence of both G- and N-dominant cells,
appears only at $\Omega=100$.

In the fresh and communication study, retained opposition at the stricter
100/150/200 windows occurred in **13/24 shared**, **2/24 local**, **0/24
autocrine** and **0/24 fixed-input** preparations. In the shared arm, 180 of
384 cells were still coexpressing at time 200. Both 13/24 and 2/24 are paired
outcomes from the *same* 24 preparations. Those 13 shared preparations also
passed the full fresh battery's additional gates; that conjunction should not
be generalized to all cells or other kinetic regimes. Noise-off prefixes did
not produce opposing profiles.

The growing comparison uses an earlier readout and capacity weighting. At the
fine/coarse source steps, its retained pre-cue opposition counts were **12/12
shared undivided, 23/23 shared growing, 1/1 local undivided, and 19/20 local
growing**, each out of 24. The independent chemical repeat yielded
**11/11, 22/22, 1/1 and 16/16**, respectively, out of another 24. The
local-growing 19 versus 20 discrepancy is retained; the independent study's
selected-target decisions agree across the two source steps, but its
unselected-cell stochastic trajectories are not all converged. The readout
does not establish persistence of whole-population opposition after the later
challenge.

## Comparisons and cautions

1. **Starting state matters.** The zero-G/N sweep traverses early expression
   growth with ongoing fluctuations, whereas the newer assays perturb an
   already coexpressing state and stop noise at 100. Do not attribute their
   differences to $\Omega$ or transport without a matched intervention.
2. **The definitions differ.** The old ≥5% non-coactive criterion can be met
   with no G-dominant cells. A mean pooled fraction also cannot determine the
   number of preparations that have at least two cells of each type at all
   windows. Capacity-weighted 90/100 opposition is a third outcome. Do not
   compare 13/24 directly with a pooled cell percentage or claim 16/24 and
   2/24 are a matched estimate of division's causal effect.
3. **Transport and growth are bundled with other changes.** Within the
   communication assay, the same preparations are paired across contexts,
   but local, shared and fixed reception have different input histories; a
   constant-input comparison does not rule out an appropriately changing
   uniform input. In the growing assay, division also changes per-daughter
   noise amplitudes and exchange topology. Its result is a joint effect of the
   prescribed schedule, noise and transport, not pure mechanical division.
4. **Removal and addition are follow-up interventions, not formation
   replicates.** [Shared removal](noise_removal_assessment.md) and
   [shared addition](noise_addition_assessment.md) reuse the older
   noise-formed populations and select eligible subsets. At $\Omega=300$,
   the mean shared removal recovery ratio at 300 was 1.02 in 89 eligible
   populations, with substantial population scatter. Shared N addition did
   not trim the original N hosts. [Ring removal](noise_ring_removal_assessment.md)
   and [ring addition](noise_ring_addition_assessment.md) give different
   neighbor-dependent responses; the latter failed its registered site-choice
   timestep gate. The later [enclosure numerical check](noise_enclosure_numerics_assessment.md)
   qualifies a 24-preparation conditional response, not general formation.
5. **Scope.** All these are chemical preparations and simplified finite
   pools or graphs, not independent zygotes, physical cytokinesis or embryos.
   Existing reports give numerical checks specific to their readouts. The
   noise magnitude, initial states, signal transport interpretation and
   mapping from activity bands to measured markers remain assumptions.

The next stability/ramp comparison should use a declared single initial
state, full ligand dynamics, fixed kinetics and explicit uniform versus
nonuniform perturbations. It can test a proposed formation mechanism without
retroactively merging the older assays or interpreting a ligand ramp as an
endogenous developmental signal.
