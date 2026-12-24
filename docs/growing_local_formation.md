# Formation during division with local or shared ligand

This registered comparison asks whether the effect of a prescribed 16-to-32
division on regulatory-profile formation depends on how cells communicate.
The four conditions combine **shared versus local endogenous ligand** with
**undivided versus divided compartments**. Kinetics, initial conditions,
fluctuation streams, observation rules and total capacity are held fixed.

The [registration](growing_local_formation_protocol.json) fixes the design
before new outcomes. This document reports the method and pre-outcome
operator diagnostics, not cohort results. The experiment uses an idealized
one-dimensional material ring. It is not a 3D mechanics calculation,
development from a zygote, an experimentally calibrated identity assay or
a proof that division establishes autonomous identity.

## The four matched conditions

All 24 original homogeneous-start chemical preparations are retained,
including preparations that did not previously form opposing profiles.
Every cell starts from the same endogenous coexpressing root,

$$
(G,N,R,E)=(0.9603981,1.5007111,2.5411085,0.2114855),
\qquad F=0.05854575.
$$

G and N are transcription-factor activity coordinates, R is receptor
activity and E is the active-ERK fraction. Their units and the observation
bands below are model conventions, not calibrated lineage markers. The
four-variable circuit and the N-dependent ligand production law remain
unchanged; see [tristable.py](../embryo/tristable.py) and the fixed numerical
parameters in the registration.

| Communication | Undivided | One division at time 50 |
|---|---|---|
| Shared finite ligand pool | Reuse qualified 16-cell arrays | Reuse qualified 16-to-32 arrays |
| Local ligand on a material ring | Newly integrate from time zero | Newly integrate from time zero, with the same local prefix |

The shared controls are loaded by pinned hashes from
`growing-profile-formation-v1`; their stochastic integrations are not rerun.
The two local arms are newly integrated. Within each context, both arms
have exactly the same prefix through the step ending at time 50.
The split occurs after that step and affects every mother, irrespective of
its chemical state. Time 50 was fixed before outcomes and is not assumed
to precede every preparation's differentiation.

These are **24 reused random chemical preparations**, not 24 independent
embryos or new developmental histories. Cells, daughters, mother families,
contexts, arms and timestep copies are nested measurements. All summaries
and paired effect estimates use the preparation as the replication unit.

## A conservative local transport law

Effective capacity V is identified with compartment width in a periodic
ring of fixed length 16 and cross-sectional area 1. The parent widths are
all 1. Daughter widths alternate 0.45 and 0.55, in maternal order. This is
a declared geometry, not a contact network inferred from cell images.

The center of compartment i and the distance to its next neighbor are

$$
c_i=\sum_{j\le i}V_j-\frac{V_i}{2},
\qquad \ell_{i,i+1}=\frac{V_i+V_{i+1}}{2}.
$$

The diffusivity is fixed at D=0.0825 in model length-squared/time units,
the historical conductance for unit-width neighboring compartments.
With area A=1, each face conductance is

$$
g_{i,i+1}=\frac{DA}{\ell_{i,i+1}}.
$$

Parent conductances are 0.0825; daughter conductances are 0.165. Conductances
increase because center distances halve, rather than because a degree
normalizer or fitted exchange multiplier changes. There are no gaps,
free-surface losses, external bath or imposed ligand reservoir.

Only ligand F is transported. G, N, R and E remain cell-local. The local
ligand equation is

$$
\frac{dF_i}{dt}=q(N_i)-k_FF_i+
\frac{g_{i,i+1}(F_{i+1}-F_i)-g_{i-1,i}(F_i-F_{i-1})}{V_i},
\qquad
q(N)=b_F+\frac{v_F N^z}{K_F^z+N^z}.
$$

Here b_F=0, v_F=0.6, K_F=5, z=4 and k_F=0.0825. Each cell produces
ligand according to its own dynamic N state. Receptor/ERK activation reads
its own F_i. Neither ligand nor intracellular kinetics is clamped.

Equivalently, with mass matrix M=diag(V_i), the transport operator is

$$
\Delta_V=-M^{-1}K,
\qquad K_{ii}=g_{i-1,i}+g_{i,i+1},
\qquad K_{i,i+1}=-g_{i,i+1}.
$$

K is symmetric and positive semidefinite; constants lie in its nullspace.
Every face contributes equal and opposite *amount* fluxes. Consequently,
with Q denoting total ligand amount,

$$
Q=\sum_i V_iF_i,
\qquad \frac{dQ}{dt}=\sum_iV_iq(N_i)-k_FQ.
$$

Cumulative production P and degradation D_loss are integrated using this
same balance; the audited identity is Q-Q_initial-P+D_loss=0. The symbol
D_loss denotes accumulated degradation, whereas D above is diffusivity.

In the reused shared context, each cell reads the same F=Q/16 and its
concentration source is the capacity-weighted mean of all q(N_i). Moving
from shared to local communication therefore changes **source mixing and
finite ligand exchange together**. It is not an intervention on conductance
alone.

## Division, inheritance bookkeeping and fluctuations

For every mother, the event maps capacities and concentrations as

$$
V_0=0.45V,\qquad V_1=0.55V,
\qquad x_0=x_1=x_{\rm mother},\quad x=(G,N,R,E,F).
$$

For G/N/R and ligand, this conserves the amount proxy Vx separately for
each mother. E is copied as a fraction; ERK molecule-count conservation is
not asserted. Total capacity remains 16. There is no tissue growth or
continuous growth dilution in this experiment. Ancestral concentration-time
quadratures are copied for bookkeeping, and original production/degradation
budgets are inherited once rather than duplicated.

Copying F is a conservative piecewise-constant prolongation. The newly
created intra-mother flux is initially zero, but inter-mother face distances
and conductances change. Local divided deterministic paths therefore need
not equal copied undivided paths. Division here combines a change in
compartment capacities, concentration fluctuations and transport
discretization. A difference cannot be assigned solely to biological
cleavage or mechanical contact remodeling.

The integrator uses Euler-Maruyama fluctuations for G/N/R through time 100,
followed by a noise-free chase to time 200. E and F are deterministic
conditional on the fluctuating cell states. For variable x,

$$
dx_i=(p_i-d_i)\,dt+
\sqrt{\frac{p_i+d_i}{\Omega V_i}}\,dW_i,
\qquad \Omega=100.
$$

The effective system size Omega is fixed and uncalibrated. Smaller
daughters have stronger concentration fluctuations; the experiment does
not isolate division from this capacity dependence. Fine h=0.000625 and
coarse 2h=0.00125 use the existing maternal Gaussian streams. A temporal
bridge produces paired fine draws (xi+zeta)/sqrt(2) and
(xi-zeta)/sqrt(2), while coarse integration uses xi directly.

New branch streams are drawn only after time 50. With f=0.45, independent
unit-variance daughter draws are constructed as

$$
\xi_0=\sqrt f\,\xi+\sqrt{1-f}\,\eta,
\qquad
\xi_1=\sqrt{1-f}\,\xi-\sqrt f\,\eta.
$$

This couples daughter and maternal amount fluctuations while retaining
independent daughter innovations. The four original batches and four new
branch/temporal seeds are pinned in the registration. No extra seeds or
post-outcome noise choices are allowed.

G/N/R have no upper clipping at their production-bound normalizers.
Negative-coordinate and E-box projections are counted. Primary projection
rates use actual cell-step and cell-time opportunities: undivided cell-time
16×200, divided cell-time 16×50+32×150. Prefix/post-event, noise-only,
capacity-weighted and daughter-capacity-class summaries are descriptive;
mother counters are inherited only once.

## Observations and preparation-level comparisons

Use 10-time-unit G/N means in windows ending at 100, 150 and 200. Normalize
g=G/2.202 and n=N/1.856. The fixed observation bands are:

| Observed profile | Rule |
|---|---|
| N | n≥0.8 and g≤0.1 |
| G | g≥0.8 and n≤0.1 |
| Coexpressing | g≥0.25 and n≥0.25 |
| Other | Complement of those bands |

Both capacity-weighted and raw cell fractions are reported, together with
weighted/unweighted continuous G/N means and dispersion. Coexpressing and
Other cells remain visible. A preparation is **capacity-opposing** when
N-band capacity and G-band capacity are each at least 2 of the total 16
(12.5% each). Opposing at all three post-event windows is called retained
opposing profiles. This observation rule does not establish biological
identity, autonomous memory or unobserved persistence between windows.

The primary pre-existing flag uses the 40–50 window, computed separately
within each communication context. The instantaneous time-50 flag is
descriptive. Maintenance means pre-existing and retained; newly observed
formation means not pre-existing and retained. Report all 24 preparations
first, then conditional counts with explicit eligible denominators.
Different context-specific eligible subsets must not be treated as the
same paired subcohort. First *observed* opposing profiles at 50/100/150/200
are not exact onset times. Raw ≥2N/≥2G cell and whole-family counts are
descriptive, since daughter duplication can inflate raw counts and mixed
sisters may validly occupy distinct profiles.

Five registered preparation-paired retained-profile contrasts compare
divided minus undivided separately under shared and local communication,
local minus shared separately in the undivided and divided arms, and the
difference of the two division effects. A contrast is resolved
only if its absolute mean is at least 0.25 and exceeds twice its paired
standard error; the decision must agree across timesteps. Effect estimates
are reported even when unresolved. No cell or family is counted as an
independent replicate.

## Pre-outcome transport and linear-stability checks

The [transport receipt](growing_local_transport_preflight.json) records the
pre/post-event matrices, conservativity, positive widths and explicit
transport-plus-decay CFL. The coarse loss fractions are 0.000309375 before
division and 0.001019792 after division, both below the positivity bound 1.

The receipt also compares pure diffusion against exact sinusoidal
cell-average solutions on a periodic length-16 interval, using matrix
exponentials to separate spatial and time errors. Uniform-mesh L2 orders
over 16/32/64/128 compartments are 1.988, 1.997 and 1.999. Alternating-width
orders are **1.046, 1.902 and 2.003**. The coarse alternating 16-to-32
second-order expectation failed and is preserved as
`strict_all_pairs_second_order=false`; monotonic convergence and the finest
two approximately second-order pairs passed. Mass errors remain at most
about 3×10^-14. These checks support a conservative compartment law with a
convergent manufactured diffusion limit, not mesh-independent regulatory
outcomes or a continuum proof from one 16-to-32 division.

The independent [spectrum receipt](growing_local_uniform_spectrum.json),
reproduced by [growing_local_spectrum.py](../benchmarks/stage_response/growing_local_spectrum.py),
uses only the fixed uniform root and Jacobians, with no trajectory
integration or root search. If A is the four-variable cell Jacobian,
b its ligand-response derivative and q_prime the N-source derivative,
each nonnegative eigenvalue lambda of -Delta_V gives the physical block

$$
J_{\lambda}=\begin{pmatrix}
A & b\\
q_{\rm prime} e_N^{\mathsf T} & -k_F-\lambda
\end{pmatrix}.
$$

Because only F diffuses and all cells have the same root, these blocks
reconstruct the full 5n-dimensional physical spectrum. Quadrature and
budget bookkeeping coordinates are excluded.

| Diagnostic | Parent 16 | Daughter 32 |
|---|---:|---:|
| Positive transport spectral gap | 0.01255988 | 0.01268047 |
| Largest eigenvalue of -Delta_V | 0.33 | 1.33333333 |
| Physical eigenvalue count | 80 | 160 |
| Largest real part of coupled eigenvalues | -0.09329044 | -0.09329044 |
| Supported unstable graph modes | 0 | 0 |
| Full/block spectrum matching error | 1.47×10^-14 | 2.54×10^-14 |

Thus neither declared local graph supports a linear Turing instability at
this uniform root. Finite-fluctuation/basin selection remains possible;
the check does not establish stability at every other state or transport
coefficient. Unlike the shared-pool algebraic copy control, local division
changes the graph spectrum, but these particular supported modes remain
stable. Formation differences must not be described as the creation of a
linear Turing instability without additional evidence.

## Qualification and stopping rule

The producer checks exact source reuse, local prefix/event mappings,
capacity conservation, ligand budgets, physical ranges, projection
opportunities, observation-window reconstruction and timestep agreement.
Eight numerical-only BDF/Radau references use the first two existing
off-root amplitude-0.75 inputs in both local arms. Each reference integrates
its own prefix and mapped continuation; copied local paths are not assumed
to lift undivided trajectories. The four earlier shared references remain
pinned reused artifacts rather than new fits.

An independent saved-data audit checks the operator, sample updates,
remapping, budgets, observation classifications, paired contrasts and
registered numerical gates. Numerical qualification applies to this
bounded protocol, not to experimentally calibrated cell identity.

The study stops after this one fixed 2×2 comparison. No additional seeds,
graphs, diffusivities, noise amplitudes, division times, division rounds,
kinetic refits or longer horizons are added to rescue an unresolved result
or a failed gate. All failures and stochastic timestep mismatches remain
part of the report.
