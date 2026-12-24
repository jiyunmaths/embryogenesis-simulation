# Formation through endogenous communication on a regular cell network

This theoretical assay asks whether a population of initially similar cells
can amplify temporary differences into sustained opposing G/N profiles. It
uses one fixed published intracellular architecture and compares two ways of
communicating. No cell identities, fate locks or target proportions are supplied.
It does not fit or score the early Saiz experiment. The incomplete experimental
observation map remains incomplete; model-state trajectories are observable
directly in this separate theoretical question.

The [pre-outcome protocol](regulatory_network_formation_protocol.json) fixes all
parameters, initial profiles, transport, duration and numerical gates. The
parameters and ligand secretion/loss are copied from the existing
[source-checked endogenous model](endogenous_pair.md). Local transport and
capacities are explicit modeling assumptions, not measured embryo properties.

## Matched communication preparations

Sixteen identical four-variable circuits have state x_i=(G_i,N_i,R_i,E_i).
Let C(x_i,F_i) denote the existing De Mot intracellular right-hand side and
p(N) the fixed endogenous secretion law. In the local preparation,

$$
\dot x_i=C(x_i,F_i),\qquad
\dot F_i=p(N_i)-k_F F_i-\sum_jK_{ij}F_j.
$$

K is the symmetric graph Laplacian of an undirected 16-node ring. Every
effective signal-pool capacity is one; each neighbor conductance is k_F=0.0825.
Thus the two equal edge-exchange rates are declared relative to ligand loss.
There is no resolved extracellular mesh or medium compartment. These pools
represent an effective cell-associated signaling neighborhood, not literal
intracellular FGF4.

For the exactly well-mixed preparation,

$$
\dot x_i=C(x_i,F),\qquad
\dot F=\frac1{16}\sum_i p(N_i)-k_F F.
$$

The total effective capacity is 16, with total amount 16F. Only spatial mixing
is idealized as instantaneous; ligand production, accumulation and loss remain
fully dynamic. The two preparations have the same uniform trajectory, mean
initial ligand amount, intracellular equations and loss/secretion parameters.
There is no maintained unequal reception. Two cumulative coordinates track
total ligand production and loss in each preparation.

## Initial conditions and nonlinear outcome

All cells start with G=N=0, R=2.8, E=0.25 and F=0.066, as in the source
preparation. The exact-uniform case is a negative control. Three zero-mean
profiles perturb initial R by a relative factor of 1e-6: a long-wavelength
cosine, an alternating mode and a broad-spectrum one-cell impulse balanced by
the remaining cells. Each is tested with both signs. These are numerical
probes of formation opportunity, not measured expression noise or imposed
regulatory identities. Coefficients become identical immediately after the
initial condition; no forcing sustains the differences.

Follow for 100 model time units and retain all 401 observations. Sustained
opposing contrast requires both normalized G and N ranges to exceed 0.001 and
their centered covariance to be negative at every observation in [80,100].
Report ranges and standard deviations continuously even when this screen
fails. This does not classify cells into exactly two types, require a 50:50
population or establish asymptotic stability, commitment or biological identity.

## Growth along the actual common trajectory

The uniform five-state trajectory is integrated with ligand turnover. Its
intracellular Jacobian is A(t), signal derivative is b(t), and secretion
derivative is p'(N(t)). For a ring Laplacian eigenvalue lambda,

$$
B_\lambda(t)=
\begin{pmatrix}
A(t)&b(t)\\
p'(N(t))e_N^T&-k_F-\lambda
\end{pmatrix}.
$$

The ring eigenvalues are
lambda_m=2k_F[1-cos(2 pi m/16)]. Nine distinct values, m=0,...,8, cover all
sixteen spatial modes; the nonzero/non-alternating values have multiplicity two.
The well-mixed uniform block is B_0. Its transverse cell differences obey A(t):
zero-mean changes do not perturb the shared ligand to first order.

Integrate each normalized propagator from the identity and report its largest
singular value over time, along with instantaneous eigenvalue real parts.
Normalization uses invariant production/ligand bounds, fixed before outcomes.
A positive instantaneous growth rate is not itself a proof of finite-time
growth or pattern formation. A large propagator gain does not establish stable
nonlinear differences. Singular values also allow mathematically unrestricted
directions that may violate nonnegativity at the initial zero-gene boundary.
Their maximum is an amplification bound, not a physical noise probability.

Compare the feasible receptor perturbations against the corresponding linear
response until the first predicted normalized displacement above 1e-4. Use
signed paired nonlinear runs to cancel the common baseline. The broad impulse
response sums all real Fourier components; the nonlinear experiment therefore
does not depend solely on the two singled-out spatial modes.

## Numerical checks and scope

Use BDF/Radau at the same two source tolerances. Four uniform references, forty
variational integrations and fifty-six nonlinear integrations give a fixed
ceiling of **100 integrations**, with zero root searches, fits, developmental
histories or GPU runs. Two CPU processes are sufficient; numerical variants
and perturbation orientations are controls, not independent embryos.

Check analytic Jacobians independently, conserved transport, ligand budgets,
physical bounds, exact-uniform invariance, the common uniform reference and
the graph rotations exchanging low/alternating sign pairs. The broad positive
and negative profiles are not graph rotations and need not follow identical
nonlinear paths. Check full solver agreement, propagator agreement and small-
perturbation linear response. Save actual accepted internal states as well as
regular observations; never clip a failed trajectory into its physical box.

Sources are copied and hashed before running. A separate saved-data audit
rebuilds the source equations, graph, observables and growth diagnostics without
importing the assay's analysis helpers. If formation is absent or a numerical
gate fails, report that result without enlarging the coupling, noise or time
window. Any next stage requires a separate decision; growth and division are
not launched automatically.
