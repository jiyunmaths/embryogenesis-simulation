# Equilibrium and stability after finite-cue withdrawal

## Decision before analysis

The [completed cue study](sustained_cue_assessment.md) establishes switching
under opposing ligand, but its recovery endpoints are still changing. Test
whether these readouts are equilibria, whether the intermediate state they
pass near is unstable, and which stable equilibrium candidates are found
near the saved endpoints. This is a bounded mathematical diagnostic of the
existing data, not a longer recovery run or another dose/memory grid.

Use the four pinned 32/64-cell snapshots in history 1203, two original source
clocks, with native/high/low trajectories at all five accepted numerical
variants. The prior native/sham arrays are bitwise identical and their hash-
verified acceptance is retained; the sham is not a distinct root search. No
new independent history, time integration, geometry or parameter change is
introduced. Preserve the previous late-window results and failed older
moving-trajectory gate. New data go to data4 under
`output/studies/whole-generation-cue-equilibria-h1203`.

## Exact stationary reduction

At fixed geometry, write E_i=eta V_i and let L=diag(g 1)-g be the positive
conductance Laplacian. Define the clearance/transport matrix

$$
H=\operatorname{diag}(\theta E_i+u_i)+\ell^2 L.
$$

Its positive diagonal clearance makes H invertible for the supplied networks.
The ligand and G equations can be solved exactly at a steady state:

$$
F=W N,\qquad W=H^{-1}\operatorname{diag}(q_i),\qquad
G_i=\frac{F_i}{1+N_i^2}.
$$

Here q_i and u_i are inherited secretion/uptake capacities; ell squared scales
conservative ligand exchange. W is a physical steady response to secretion,
not a normalized sensing graph. **Do not normalize its rows.** Varying q,
u or clearance generally makes W 1 differ from 1. The time constants vanish
from this stationary relation, but remain in the full stability calculation.
Substitution reduces the 3n stationary equations to n equations:

$$
r_i(N)=\frac{\alpha(1+N_i^2)^2}
{(1+N_i^2)^2+((WN)_i/K)^4}-N_i=0.
$$

Solve in log(N), with the physical bounds exp(-30) <= N <= alpha. Use analytic
reduced derivatives and bounded least squares, tolerance 1e-12 and a fixed
budget of 2000 evaluations. One search starts from the actual N at each
native/high/low endpoint, all five variants and both clocks: **60 endpoint
searches**. There is one extra intermediate-state search per snapshot: four
searches. Its initial N is constant, using the positive scalar stationary
solution with gain equal to the median row sum of W. The final root may be
slightly nonuniform; do not describe this as an exact uniform equilibrium.
An intermediate reference must also classify every cell as intermediate at
all three thresholds; otherwise record it as not found.
This search rule is fixed before running it; no alternate seeds or retries
are selected after seeing outcomes. Root failures remain recorded.

## Residual and stability gates

Lift every candidate back to full N/G/F. Require maximum absolute RHS <1e-8
and maximum componentwise relative RHS <1e-8, with denominator
max(concentration, 1e-12). Refine accepted reduced roots independently using
the full concentration equations in log(N,G,F), analytic full Jacobian, and
hybrid root finding at tolerance 1e-12/2000 evaluations. The refined root must
pass the same residual gates and differ by <1e-6 in maximum log concentration.
Optimizer success alone never replaces the residual/proximity checks.

Compute eigenvalues of the full **3n tissue Jacobian** at accepted equilibria.
The separate amount and independent concentration Jacobians, after coordinate
conversion, must agree to 1e-10 relative matrix error; spectral abscissae must
agree within 1e-7 and unstable-mode counts must match. Include all N, G and F
dynamics and their original time constants. Exclude budget integrals and the
disconnected reservoir, whose neutral directions do not test tissue stability.
A root is locally stable if every eigenvalue has real part <-1e-6, unstable if
any real part is >1e-6, and otherwise unresolved. Record near-zero modes.
At a nonstationary endpoint, the Jacobian is only an instantaneous derivative:
**its spectrum is not an equilibrium-stability result**.

Compare endpoint-seeded roots across input solver variants (<1e-5 maximum
log difference) and source clocks (<0.01), with matching categorical profiles
at all three established thresholds and matching stability labels. Distinct
roots or failures produce explicit unresolved numerical/root-selection records;
they do not invalidate the earlier accepted cue trajectories. A nearby stable
root is a candidate, not proof of the endpoint's basin or eventual assignment.
Do not report a complete attractor map or asymptotic memory rate.

## Test the proposed intermediate-state mechanism on saved trajectories

If the intermediate root is accepted and unstable, find the saved recovery
sample (elapsed >=12) closest to it in maximum log concentration distance.
Use one predeclared one-unit window beginning there, provided the entire
window is saved. It is eligible only when its start and all samples in that
window stay within maximum log distance 0.1 of the root.

In componentwise relative coordinates delta=(y-y*)/y*, propagate the full
linearization, delta_lin(t)=exp(J_relative t) delta(0), with
J_relative=diag(y*)^-1 J diag(y*). Compare with the observed nonlinear
trajectory; require maximum Euclidean prediction error divided by the largest
observed perturbation norm (floor 1e-10) <0.1. Report actual and predicted
amplitudes. Call a consistent window a local departure only if both observed
and predicted perturbation norms increase over the window. No single leading eigenvector is selected from a potentially
nearly degenerate set of unstable modes. This uses the whole tangent dynamics.
Check both clocks and every solver variant; failed proximity or prediction
remains an uninformative/inconsistent local check, not a cue-study exclusion.
A successful local test supports passage near an unstable intermediate state;
it does not establish a global basin or identify every eventual high cell.

Native endpoints are the stationarity/retained-pattern control. Record full
RHS residuals of every endpoint, distance to each endpoint-seeded candidate,
candidate profiles, spectra and accepted/unresolved search counts. Save roots,
complex spectra in native numerical arrays and every local prediction
metric. Pin exact parent assessment/review, consumed trajectory/snapshot files,
protocol/configuration, code, tests and test log before analysis. An independent
saved-output audit recomputes residuals and spectra. Run at most eight single-
thread CPU workers under 48 GiB/no-swap service and 12 GiB per-worker limits.
No moving simulation or additional follow-up is queued automatically.
