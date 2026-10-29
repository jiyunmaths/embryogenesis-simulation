# Moving mechanics: completed sorting and shape assessment

**Activity-dependent adhesion changes contact weighting, but the tested
interventions do not produce cell sorting or qualifying additional tissue
elongation over sixty model-time units.** Chemical heterogeneity remains
strong. This is an informative negative outcome for a specific mature-tissue
parameter set, not a rejection of mechanochemical organization in general.

The [registered experiment](moving_mechanics.md) is complete: **24 trajectories,
12 full-window timestep pairs, three existing independent histories**. All
numerical gates pass. A separate saved-data and checkpoint review reproduces
the measurements and scientific classifications. The original reporting
failure is retained in the [recovery record](moving_mechanics_recovery.md);
the repaired final path finished at **23:59:47 EDT on 27 October 2026**.

## Scope and outcome

Each history starts from its mature feedback-off t=258 endpoint, retaining
chemistry, polarity and numerical correction arrays. The four conditions are
passive, adhesion only (c_A=0.9), polarity only (chi=0.35), and their combination;
c_gamma=0 throughout. Each uses the same starting arrays at dt=0.001875 and
0.0009375. Geometry and chemistry co-evolve until t=318. No new zygotes,
chemical resets, divisions or prescribed identities are introduced.

| History | Passive final I | Adhesion final I | Combined final I | Adhesion axis-ratio excess | Combined axis-ratio excess |
| --- | ---: | ---: | ---: | ---: | ---: |
| 1101 | -0.5173 | -0.4138 | -0.4147 | +0.0039 | +0.0062 |
| 1102 | -0.4897 | -0.3899 | -0.3912 | +0.0071 | +0.0037 |
| 1103 | -0.4471 | -0.3387 | -0.3384 | +0.0036 | -0.0016 |

These are refined-clock endpoints. I is conductance-weighted Moran's I of
the initial log-activator scores, retained on cell IDs. Shape excess is
relative to the matched passive trajectory. Branches and numerical repeats
are nested within histories, not independent experimental units.

**Sorting is not demonstrated in any of the three histories.** Adhesion
raises I relative to passive by 0.100–0.108 at the endpoint, but I remains
negative: neighboring scores are still contrasting. Current-chemistry I is
also negative. Late unweighted I remains negative at all three diagnostic
contact cutoffs. Upper-tail endpoint permutation p values are 0.914–0.994
across refined conditions, providing no evidence of positive clustering.
The registered sorting screen therefore fails even before considering its
required gained and lost contacts. A favorable initial derivative from the
local force screen does not imply that the finite trajectory reaches sorting.

**Additional shape organization is not demonstrated.** The late-window
axis-ratio excess never reaches the required +0.05 throughout elapsed 48–60.
The largest final excess is +0.0071. The combined condition slightly lengthens
histories 1101/1102 relative to passive and slightly shortens 1103. Polarity
alone has the same history-dependent sign: final excess +0.0029, -0.0027 and
-0.0050, respectively. Existing elongated shapes persist, but the intervention
does not establish a newly selected axis.

## What changes mechanically and chemically

At the simulated relative contact cutoff of 0.02, all conditions retain their
initial contact support except history 1103 combined. In that condition,
**both timesteps lose the contact between cell IDs 21 and 28 at the same
sampled elapsed time, 50.1**, and it stays absent through sixty. No contact is
gained. The normalized overlap crosses the cutoff, from 0.02957 initially to
0.01884 finally. A reproducible threshold crossing is not by itself a physical
neighbor exchange or a sorting event.

Cutoffs 0.01 and 0.04 produce additional recorded losses in some trajectories;
no durable gained contacts appear at those cutoffs. Exact edge counts therefore
depend on the diagnostic cutoff. The absence of positive late clustering is
consistent across these diagnostics.

Total conductance falls by about **5–6% under passive mechanics**, **6–7% with
adhesion**, **14–15% with polarity**, and **15–16% with both**. Communication
changes substantially while gross shape changes remain small. Chemical spread
persists and increases modestly: initial SD(log activator) is 1.60–1.63 and
final values are 1.63–1.75. These are finite-window distribution measurements,
not proof of fixed individual identities or asymptotic stability.

![Completed mechanics comparison](../archive/study-reviews/2026-10-28-moving-mechanics/results.png)

All curves use the refined clock. Gray shading marks the late evaluation
window. The dotted line in the lower row is the required +0.05 shape excess;
positive I is a necessary, insufficient condition for the sorting screen.
[PDF figure](../archive/study-reviews/2026-10-28-moving-mechanics/results.pdf).

## Numerical review and reporting repair

All 24 actual-start CPU/original-GPU comparisons, twelve six-unit pairs and
twelve full-window pairs pass. Completed checkpoint reports retain exact
eight-step restart checks. The largest full-window chemical-log discrepancy
is **6.58e-6**, relative transport discrepancy **6.55e-6**, and represented
endpoint-phase discrepancy **2.51e-7**. There are zero sampled contact-support
or axis-availability mismatches between timesteps.

Maximum recorded cell-volume error is **1.058%**, minimum radius **8.51
voxels**, phase clipping zero, dilution amount error at most **3.33e-16**,
boundary occupancy at most **3.84e-9**, and transport-conservation residual
at most **8.88e-16**. Saved cells and contact graphs remain connected.

The separate [review script](../archive/study-reviews/2026-10-28-moving-mechanics/review.py)
imports no simulation modules. It verifies source/input hashes and the explicit
reporting-only recovery, all short/final checkpoint hashes, unchanged saved
lineage/random state/targets, chemical states, correction-array finiteness,
and complete observation windows. It reconstructs volumes, centers, transport,
cell connectivity and aggregate shape from all 24 final phase fields, and
independently recomputes endpoint phase differences and all full-window
chemical and organization comparisons. It also recomputes contact changes,
permutation screens and late-window outcomes at both clocks, checking the
refined results against the runner's summary.

Independent phase-field reconstruction differs from recorded endpoint volumes
by at most 1.45e-15 relatively, transport by 7.18e-7 relatively, and axis ratio
by 4.45e-16 relatively. Saved-observation organization metrics reproduce to
6.67e-16. These checks support the stated numerical comparison; they are not
an independent long CPU simulation or a continuum-limit test.

The JSON repair converts NumPy contact indices to Python integers; the
equations and numerical solver are unchanged. Original evidence is preserved.
The saved t=318 endpoint was verified by replay, including exact agreement with
the post-probe failure state at t=318.015. That probe state was not substituted
for the scientific endpoint. The regression repair passed 27 focused tests.

Evidence and hashes: [acceptance record](moving_mechanics_assessment.json),
[saved-data review](../archive/study-reviews/2026-10-28-moving-mechanics/review.json),
[registered protocol](moving_mechanics.md),
[retained partial assessment](moving_mechanics_partial_assessment.md).

## Interpretation and next decision

Accept the bounded numerical comparison and its negative sorting/additional-
shape outcome. It shows that chemical contrast and changes in contact strength
can coexist without large spatial organization. It does not show that mechanics
has no effect, that sorting is impossible at other parameters, or that a
different outcome could not develop over longer times or during cleavage.
General geometric transport accuracy and spatial convergence remain open.

The mature general-adhesion backend is accepted only for these sources,
coefficient combinations, clocks and window. It does not support division.
Do not automatically lengthen this experiment or broaden its parameter sweep.
The next scientific priority is to design a controlled inheritance-through-
division pilot, starting with 16 to 32 cells and separating partition at birth
from subsequent recovery in changing neighborhoods.
