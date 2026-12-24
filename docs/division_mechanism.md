# Dissecting the formation effect of one prescribed division

This bounded experiment separates two interventions that occurred together
in the previous local-communication division assay: stronger concentration
fluctuations in smaller daughter compartments, and a change in the ligand
transport operator. Every arm divides from 16 to 32 compartments at time
50. Intracellular kinetics, endogenous ligand production, total capacity,
initial preparation, Gaussian streams and observation rules remain fixed.

The [registration](division_mechanism_protocol.json) fixes the comparison
before outcomes. No parameter sweep, additional seeds or adaptive choice of
division time is allowed. The study investigates an idealized chemical
compartment model; it does not isolate biological cytokinesis or demonstrate
autonomous cell identity.

## The four paired arms

| Arm | Daughter concentration fluctuations | Ligand transport after division |
|---|---|---|
| `geo_capacity` | Capacity-scaled: amplitude proportional to 1/sqrt(V) | Geometric local ring; qualified prior arrays reused |
| `geo_fixed` | Unit-capacity amplitude, independent of daughter V | Same geometric local ring |
| `parent_capacity` | Capacity-scaled: amplitude proportional to 1/sqrt(V) | Conservative parent-rate-preserving control |
| `parent_fixed` | Unit-capacity amplitude, independent of daughter V | Same parent-rate-preserving control |

The exact `geo_capacity` arrays come from the qualified
`growing-local-formation-v1` divided arm and are pinned by hashes. The
other three arms resume its exact stored local prefix after the step
ending at time 50; time zero through 50 is not reintegrated. All 24
original homogeneous-start preparations remain included. The former
undivided 16-compartment arm is a pinned descriptive reference only; it
is not an additional formal contrast in this experiment.

There are 24 reused random chemical preparations, not new embryos,
zygote histories or experimental replicates. Cells, daughter families,
arms, timesteps and reused references are nested observations. Preparation
means and preparation-paired outcomes are the units of comparison.

## Conservative concentration copying at the event

All mothers split, regardless of their chemistry. Daughter capacities are
f_0=0.45 and f_1=0.55 times the unit maternal capacity, with total capacity
remaining 16. Both daughters copy maternal G/N/R/E concentrations and the
maternal endogenous ligand F. This partitions G/N/R and ligand amount
proxies Vx in proportion to daughter capacity and conserves each amount
per mother. E is copied as an active fraction; ERK molecule conservation
is not asserted. There is no tissue growth or continuous growth dilution.

The event inherits cumulative production, degradation and original ligand
budget origin once. Ancestral concentration-time integrals are copied for
observation bookkeeping. Existing prefix projection counters and their
actual cell-step/cell-time opportunities are inherited once, rather than
duplicated. No mature restart, ligand reset or constant ligand clamp is
introduced.

## Noise-strength intervention

G/N/R retain the same reaction drift p_i-d_i and independent Gaussian
daughter innovations. E and endogenous ligand remain deterministic
conditional on chemical states. The two fluctuation laws are

$$
\sigma_{i,\mathrm{capacity}}=
\sqrt{\frac{p_i+d_i}{\Omega V_i}},
\qquad
\sigma_{i,\mathrm{fixed}}=
\sqrt{\frac{p_i+d_i}{\Omega}},
\qquad\Omega=100.
$$

Thus the intervention changes the amplitude of daughter concentration
noise alone; it does not change drift, physical capacity weights, source
amounts or the transport mass matrix. Unit-capacity noise is a control
convention, not a calibrated alternative chemical system-size model.

The existing fine/coarse temporal bridge and maternal/branch streams are
preserved. For f=0.45, daughter unit draws are

$$
\xi_0=\sqrt f\,\xi+\sqrt{1-f}\,\eta,
\qquad
\xi_1=\sqrt{1-f}\,\xi-\sqrt f\,\eta.
$$

Both daughter draws have unit variance and are mutually independent.
Capacity-scaled noise preserves the old maternal aggregate amount-noise
variance at the instant of copied equal concentrations, because
sqrt(f) xi_0+sqrt(1-f) xi_1=xi. With unit-capacity concentration noise,
the corresponding family variance is instead

$$
f^2+(1-f)^2=0.505
$$

times the maternal variance at those copied states. The intervention
therefore also reduces family-level fluctuation strength. Calling it
"mother-strength noise" would be misleading. Once sisters differ, reaction
production/loss amplitudes need not be equal, so the copied-state variance
identity must not be extrapolated to all later times.

Noise acts through time 100, followed by a noise-free chase to time 200.
The fine step is h=0.000625 and coarse step 2h=0.00125. Prefix RNG draws
are neither restarted nor reused at time 50: the continuation uses the
original advanced maternal streams, with branch streams beginning only
after the event. No mass renormalization or compensation is applied to
either fluctuation law.

The first resumed update is saved separately for each clock: at 50+h for the
fine path and 50+2h for the coarse path. State, ligand, production/degradation
amounts and the actual Gaussian draw are independently reconstructed from
the restored event state and the next original streams. This checks that
continuation does not silently restart or skip random draws.

## Transport intervention

The geometric arm retains the periodic length-16, area-1 finite-volume
ring. Capacities equal widths, center distances are half the sum of
adjacent widths, and g=D/distance with D=0.0825. All geometric daughter
faces have g=0.165. Only F is transported. Local production q(N_i),
degradation k_F F_i and receptor response to local F_i remain dynamic.

The parent-rate-preserving arm is a **deliberately non-geometric control**.
For every original maternal face with conductance g_parent=0.0825,
connect all four daughter pairs across that face with

$$
g_{(i,a),(j,b)}=f_a f_b g_{\mathrm{parent}},
\qquad a,b\in\{0,1\}.
$$

Within each maternal family, retain the physical sister-face conductance
g_internal=0.165. All these conductances are symmetric and positive.
The same physical daughter capacities form M=diag(V), and the operator
remains Delta=-M^-1 K. Paired fluxes therefore conserve total ligand
amount. The alternative graph has additional cross-family edges; it is
not a new physical diffusion law on the same geometric mesh.

Let P copy mother concentrations to daughters and R compute their
capacity-weighted family means. With R P=I, the control satisfies

$$
\Delta_d P=P\Delta_p,
\qquad R\Delta_d=\Delta_pR.
$$

The first identity preserves old transport rates on copied states. The
second means that the *transport contribution* to family averages follows
the parent operator even when sisters differ. Full nonlinear family
chemistry does not close after sister divergence: the average of a
nonlinear reaction is not generally its value at the average state.

For these fixed fractions and parent-ring degree two,

$$
\Delta_d=P\Delta_pR-\eta(I-PR),
\qquad
\eta=2g_{\mathrm{parent}}+
\frac{g_{\mathrm{internal}}}{f_0f_1}
=0.8316666667.
$$

The control retains the 16 parent transport eigenvalues and adds 16
sister-difference modes with eigenvalue -eta. This algebra gives an exact
deterministic copy invariant when sisters start equal and noise is absent.
It does not imply agreement of stochastic trajectories, stability of all
nonuniform steady states or calibrated biological inheritance.

The [pre-outcome operator receipt](division_mechanism_operator_preflight.json),
reproduced by [division_mechanism_preflight.py](../benchmarks/stage_response/division_mechanism_preflight.py),
checks both transport laws and their full uniform-root physical Jacobians.
The same cell Jacobian, ligand-response derivative, local ligand-source
derivative and supported graph modes are used; budget and
observation-integral bookkeeping coordinates are excluded. Algebraic
identity errors are below 6×10^-17, and the parent transport-spectrum
matching error is 6.66×10^-16. Both 160-eigenvalue physical spectra have
largest real growth rate approximately -0.09329044 and no supported growing
mode. Coarse transport-plus-decay CFL loss fractions are 0.001019792
(geometric) and 0.000767708 (parent-rate), both below 1.

An auxiliary engineering check at fractions 0.2/0.8 initially produced a
row-sum residual 1.11×10^-16 against an excessively tight 10^-16 tolerance.
Before any cohort outcomes, that auxiliary tolerance was replaced with
32 machine epsilons times the operator norm. The declared production
operator-identity gate remains 10^-12. This records a floating-point test
correction, not a change in the scientific protocol.

Neither transport law creates a linear Turing instability at this root.
That statement is local to the declared equilibrium and operators; it does
not decide finite-amplitude basin selection or stability at all other
states.

## Readouts, contrasts and qualification

The observation model remains unchanged: 10-unit G/N means ending at
100, 150 and 200, normalized by G_bound=2.202 and N_bound=1.856. N-band
means n≥0.8 and g≤0.1; G-band means g≥0.8 and n≤0.1; coexpressing means
g,n≥0.25; Other is the complement. Report all four capacity-weighted and
raw cell fractions, continuous G/N means and dispersion.

Primary opposing profiles require at least 2 N-band and 2 G-band capacity
out of total 16. Retained profiles satisfy that rule in every registered
post-event window. The context is local in every arm, so all four share
the exact 40–50 pre-event observation and eligibility. All 24 are primary;
conditional maintenance/formation rates retain explicit denominators.
This does not measure exact onset or persistence between readouts.

Five preparation-paired retained-profile contrasts are fixed: capacity
minus fixed noise under each transport law, geometric minus parent-rate
transport under each noise law, and the difference of those two noise
effects. A contrast is resolved only when its absolute mean is at least
0.25 and exceeds twice its paired standard error, with the same decision
at both steps. The earlier undivided arm is shown descriptively without
adding post-outcome inferential comparisons.

Old numerical thresholds remain fixed: conservative event and ligand
budgets, exact baseline reuse, prefix/counter/RNG continuity, operator
symmetry/nullspace/positive-flux checks, physical bounds, projection
opportunities, observation reconstruction, adaptive-reference and
timestep agreement. The exact deterministic parent-rate copy reference
must agree to 10^-8. All eight numerical reference rows are reused or
algebraically derived from pinned earlier references: four old divided
BDF/Radau paths validate geometric transport, and four old undivided
BDF/Radau paths are lifted to daughters for the parent-rate control. No new
adaptive solves or fitted reference states are introduced. Independent
augmented-RHS checks validate the lift, including concentration-time
quadratures and production/degradation bookkeeping. Noise-free Euler
continuations from the pinned off-root time-50 checkpoints validate both
drift laws, with the parent-rate result also checked against the lifted
old undivided Euler continuation. These use the same first two existing
preparations, not an expanded scientific cohort. Every cross-step
cell-band mismatch is listed even when cohort
retention agrees; strongly different individual profiles are not described
as marginal threshold disagreements.

The experiment stops after these four fixed arms, with the qualified
geometric/capacity arm reused rather than rerun. No additional seeds,
conductances, within-family couplings, noise intensities, horizons or
division times are tuned to repair a failed gate or strengthen a finding.
Any resolved effect is conditional on this particular lumping and noise
control; general biological division mechanisms require separate evidence.
