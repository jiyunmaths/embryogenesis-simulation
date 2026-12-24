# Formation across one division during chemical fluctuations

This bounded experiment asks whether an initially equivalent coexpressing
population can develop distinct regulatory profiles while its cell count
increases from 16 to 32. The comparison uses fixed kinetics, a finite shared
ligand pool and one prescribed division event. It is **not development from a
zygote**, a mechanical cytokinesis calculation, a local-transport experiment
or a demonstration of biological identity or autonomous inheritance.

The [registration](growing_profile_formation_protocol.json) fixes all choices
before outcomes. This method contains no simulation results. It follows the
[formation feedback controls](formation_feedback_control_assessment.md) and
differs from the [mature-profile partition pilot](profile_partition_pilot_draft.md):
division now occurs during ongoing fluctuations, rather than after a mature
allocation has already formed.

## The matched comparison

All 24 original homogeneous-start, Omega-100 preparations are reused, with
their original preparation IDs and Gaussian streams. Every cell starts from
the same endogenous coexpressing equilibrium, approximately

$$
(G,N,R,E)=(0.9603981,1.5007111,2.5411085,0.2114855),
\qquad F=0.05854575.
$$

There is no initial expression spread, imposed fate label, external cue or
outcome-based selection. These are **24 reused random chemical preparations**,
not 24 new developmental histories. Cells, daughters, maternal families,
arms and timestep copies are nested observations.

| Choice | Undivided arm | Divided arm |
|---|---|---|
| Before time 50 | 16 unit-capacity cells | The exact same stored prefix |
| Event at time 50 | Continue unchanged | Every mother produces two daughters |
| After the event | 16 capacities of 1 | 32 capacities alternating 0.45 and 0.55 |
| Total effective capacity | 16 throughout | 16 throughout |
| Chemical fluctuations | Through time 100 | Through time 100, with capacity-scaled intensity |
| Noise-free chase | Time 100 to 200 | Time 100 to 200 |

The event takes place **after completing the integration step ending at 50**.
It is not triggered by chemical state. Some preparations may already contain
distinct profiles then; the pre-event observation distinguishes their
maintenance from new observed formation. The event time will not be changed
after seeing those classifications.

The full four-variable intracellular circuit and the N-dependent ligand
production law remain unchanged. G and N are transcription-factor activity
coordinates, R is receptor activity and E is an active-ERK fraction. Their
model units are not calibrated marker fluorescence or molecule counts.
The equations are implemented in [tristable.py](../embryo/tristable.py);
the new integration/mapping adapter is
[growing_profile_formation.py](../embryo/growing_profile_formation.py).

## What is conserved at division

Effective capacity V is a declared bookkeeping surrogate. It is used both
to weight intracellular amount proxies and to define the shared-pool source;
it does not resolve extracellular and cytoplasmic volumes. For each mother,

$$
V_0=0.45V,\qquad V_1=0.55V,
\qquad x_0=x_1=x_{\mathrm{mother}},\quad x=(G,N,R,E).
$$

The G/N/R amount proxy is A=Vx. Copying concentrations therefore partitions
each amount in proportion to daughter capacity and conserves it per mother:

$$
V_0x_0+V_1x_1=Vx_{\mathrm{mother}}.
$$

E is copied as an activity fraction; no ERK molecule-count conservation is
claimed. This is a concentration-copy event, unlike the earlier equal-amount
partition into unequal capacities. No daughter concentration is clipped at
the deterministic production-bound normalizers. There is no net tissue-volume
growth and hence no continuous growth-dilution term in this experiment.

Let Q be total endogenous ligand amount. The uniform shared concentration F
and amount balance are

$$
F=\frac{Q}{V_{\mathrm{total}}},\qquad
\frac{dQ}{dt}=\sum_i V_i q(N_i)-k_FQ,\qquad V_{\mathrm{total}}=16.
$$

The numerical field stores one equal concentration value per cell; copying
that value does not duplicate its amount, because Q is reconstructed with
capacity weights. The corresponding concentration equation is

$$
\frac{dF_i}{dt}=\frac{\sum_jV_jq(N_j)}{16}-k_FF_i.
$$

Q, total capacity, cumulative production P, cumulative loss D and the original
time-zero budget origin are preserved at the event. At all later times the
audited identity is Q−Q_initial−P+D=0. The ligand source, turnover and all
intracellular variables remain dynamic. No pool reset, clamp, new local
graph or medium law is introduced.

## Capacity-scaled fluctuations and paired random streams

Only G, N and R receive chemical-Langevin fluctuations. For their production
and loss rates p and d per unit capacity, one Euler–Maruyama update adds

$$
\Delta x_{\mathrm{noise}}=
\sqrt{\frac{\Delta t\,(p+d)}{\Omega V_i}}\,\xi_i,
\qquad \Omega=100.
$$

E and ligand follow deterministic rate equations between events. Smaller
daughters have greater concentration fluctuations under the same declared
noise law; the two arms do **not** have equal per-cell noise amplitudes after
division. This tests a combined division/capacity-fluctuation perturbation,
not a pure change in cell number or a mechanical division mechanism. Omega
and capacity remain uncalibrated surrogates for molecular scale.

For each maternal unit Gaussian draw xi, a newly drawn independent branch
Gaussian eta defines the two daughters' draws:

$$
\xi_0=\sqrt{0.45}\,\xi+\sqrt{0.55}\,\eta,
\qquad
\xi_1=\sqrt{0.55}\,\xi-\sqrt{0.45}\,\eta.
$$

This orthogonal transform gives independent standard-Gaussian daughters
unconditionally. At the instant when their rates agree, their capacity-weighted
amount noise equals the mother's because
sqrt(0.45) xi_0 + sqrt(0.55) xi_1 = xi. Their subsequent nonlinear paths need
not coincide. Branch streams are consumed **only for intervals after time 50**,
never before or at the event.

Both numerical steps share a Brownian construction. The fine step is
h=0.000625; the coarse step is 2h=0.00125. Each original coarse draw xi and
independent temporal bridge zeta give fine draws (xi+zeta)/sqrt(2) and
(xi−zeta)/sqrt(2). The coarse integrator uses the original xi directly rather
than a reconstructed sum of transformed floating-point values. The new branch
stream has the same temporal construction.

| Preparation IDs | Original noise seed | Temporal bridge | New branch seed | Branch temporal bridge |
|---|---:|---:|---:|---:|
| 0–5 | 2026112301 | 2026114301 | 2026116301 | 2026117301 |
| 6–11 | 2026112302 | 2026114302 | 2026116302 | 2026117302 |
| 12–17 | 2026112303 | 2026114303 | 2026116303 | 2026117303 |
| 18–23 | 2026112304 | 2026114304 | 2026116304 | 2026117304 |

All streams stop after the update ending at 100. No further noise is drawn
during the chase. The full undivided calculation at **both steps** must replay
the preceding formation-feedback study's intact arm bitwise, including fields,
windows, counters, comparable projection totals and recorded Gaussian draws.
The common prefix is stored once; post-event arrays contain only the 16 or
32 physical cells appropriate to their arm.

## Profile and formation readouts

Normalize G by 2.202 and N by 1.856, the unchanged production bounds. These
scales do not impose upper limits on noisy activities. The original bands are

| Band | Condition on normalized activities g and n |
|---|---|
| N | n ≥ 0.8 and g ≤ 0.1 |
| G | g ≥ 0.8 and n ≤ 0.1 |
| Coexpressing | g ≥ 0.25 and n ≥ 0.25 |
| Other | Complement of these three bands |

Other is not an additional identity. Classification uses ten-unit G/N means
ending at 100, 150 and 200. Continuous activities, capacity-weighted and raw
cell fractions, and weighted/unweighted G/N means remain visible alongside
the labels. Raw daughter counts do not become new replicate counts.

The primary opposing-pattern criterion is **N capacity at least 2 and G
capacity at least 2**, each 12.5% of the unchanged total capacity of 16.
For undivided cells this equals the earlier two-N/two-G-cell criterion.
Copying one G mother into two daughters cannot manufacture a new primary
pattern. Daughters in mixed families can still contribute genuine G or N
capacity, so the primary criterion does not require whole-family agreement.
Raw two-cell counts and counts of whole N/G families are descriptive only.

Retained capacity-opposing means that the criterion holds at **all three**
post-event readouts. The separate pre-event 40–50 mean supplies the primary
pre-existing-pattern flag. An instantaneous time-50 flag is descriptive and
is not combined with that window flag. Conditional categories are

- **Maintenance:** pre-existing pattern and retained post-event pattern.
- **New observed formation:** no pre-existing-window pattern, then a pattern
  at every post-event readout.

All 24 preparations remain the primary denominator; any conditional denominator
is reported explicitly. The first observed opposing pattern is located only
among the registered 50/100/150/200 observations. This is not a precise onset
time or proof of uninterrupted persistence between observations. Formation
already present at 50 cannot be attributed to subsequent division.

The paired arm contrast is divided minus undivided retained-capacity indicators.
It is resolved only if the absolute mean difference is at least 0.25 and
exceeds two paired standard errors, with the decision agreeing at both steps.
All signed effects, fractions and individual timestep disagreements remain
reported even when that decision is unresolved.

## Numerical qualification

Four single-thread CPU workers run the four original six-preparation batches.
There are no new root searches, adaptive scientific continuations, fits or
independent developmental histories. A numerical-only off-root calculation
reuses the first two original alpha-0.75 preparations and the four pinned
intact BDF/Radau trajectories from the preceding study. Both Euler steps are
run noise-free with the prescribed division, and deterministic daughter paths
must lift the undivided reference because copied equal-concentration cells
remain identical without noise.

Qualification covers exact shared-prefix/baseline replay, per-mother capacity
and amount mapping, unchanged Q/F/counters, finite nonnegative fields, the
E activity box, conservative ligand budgets, independent rate reconstruction,
window reconstruction and reference agreement. The exact registered limits
are in the protocol. Key nonzero limits include

| Check | Limit |
|---|---:|
| Event capacity/amount conservation | 1e−12 |
| Relative ligand budget | 1e−10 |
| Shared-pool concentration spread | 1e−12 |
| Fine/coarse mean band fraction and G/N mean differences | 0.03 |
| Fine/coarse retained-fraction difference | 0.125 |
| Noise-free Euler/reference path and window error | 0.002 |
| BDF/Radau reference disagreement | 1e−6 |
| Deterministic daughter-reference lift | 1e−8 |
| Independent sampled update | 1e−11 |

Direct readout windows accumulate post-step values. Cumulative concentration-time
quadratures are also stored and copied as ancestral bookkeeping, not a claim
that daughters existed before birth. Capacity-weighted family integrals conserve
their inherited values. A separate normalized 1e−8 limit accounts for subtraction
roundoff when reconstructing windows from these longer cumulative integrals.

Negative G/N/R values are projected to zero; E is projected into [0,1]. Gene
values above production-bound normalizers are recorded and **not clipped**.
The primary projection gates are a hit fraction at most 0.05 and normalized
correction rate at most 0.005, using actual cell-step and cell-time opportunities.
The undivided cell-time denominator is 16×200; the divided denominator is
16×50+32×150. Prefix/noise-only, capacity-weighted and post-event 0.45/0.55-class
summaries are reported separately. These gates bound numerical correction
burden; they do not establish physiological fluctuation calibration.

Every cross-step individual band, opposing-preparation and retention mismatch
is saved. Aggregate agreement does not assert identical stochastic cell
trajectories. A failed gate remains a failure: there is no automatic finer
step, alternative division time, stronger noise, larger cohort or longer run.

## A pre-outcome constraint: division does not create a linear instability here

At the uniform coexpressing root, write A for the four-variable cell Jacobian
at fixed F, b for its derivative with respect to F, and q' for the derivative
of secretion with respect to N. The weighted mean perturbation is
z=sum_i V_i delta x_i / 16. With copied identical kinetics and fixed capacities,

$$
\dot z=Az+b\,\delta F,\qquad
\dot{\delta F}=q' z_N-k_F\delta F.
$$

This five-variable collective block does not depend on the number of cells
or how the fixed total capacity is partitioned. Perturbations with zero weighted
mean evolve under A. Consequently the full physical spectrum consists of the
same five collective eigenvalues and n−1 copies of A's four eigenvalues.
Division from 16 to 32 adds copies of existing cell modes rather than moving
those eigenvalues across zero.

A Jacobian-only calculation, performed before stochastic outcomes, confirms
this decomposition:

| Preparation | Physical modes | Largest real eigenvalue |
|---|---:|---:|
| 16 unit-capacity cells | 65 | −0.08948280427493549 |
| 32 daughters, capacities 0.45/0.55 | 129 | −0.08948280427493434 |
| Five-variable collective block | 5 | −0.09329043573466306 |
| Four-variable cell block A | 4 per copy | −0.08948280427493555 |

The largest spectral multiset discrepancy is 1.29e−14 and the uniform physical
rate residual is 1.39e−17. Auxiliary quadrature zeros and artificial directions
that assign different values to duplicated shared-pool fields are excluded:
the physical shared pool has one ligand degree of freedom. The
[pre-outcome receipt](growing_profile_uniform_spectrum.json) and
[reproduction script](../benchmarks/stage_response/growing_profile_uniform_spectrum.py)
preserve the calculation. No equilibrium search or trajectory integration is
needed to obtain it.

Thus **this division cannot create a linear Turing instability at this root**.
Any observed formation difference must instead involve finite fluctuations,
nonlinear basin selection, the capacity-dependent noise law or profiles
already present at the event. This statement is about the declared uniform
root and shared-pool model, not every nonuniform state or a future evolving
local graph. It narrows the interpretation before results are seen.

To reproduce the spectral diagnostic without touching its original receipt:

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m benchmarks.stage_response.growing_profile_uniform_spectrum --protocol docs/growing_profile_formation_protocol.json --output /tmp/new-growing-spectrum-receipt.json
```

The study stops after this registered comparison and its independent audit.
Development from fresh zygotes, repeated divisions, cell-cycle mechanics,
experimental observation mapping and conservative local-graph remapping remain
separate decisions after the result is assessed.
