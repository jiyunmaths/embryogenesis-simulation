# Full-network continuation after the kinetics screen

Design recorded before the full run, 2026-10-26. Extend the existing parameterized
CPU assay framework. This is a bounded theory/robustness study, not another
target-only memory grid or a new developmental cohort.

## Question and equations

Do the inherited and exchanged patterns remain stable when **every cell**, not
just a target with held neighbors, receives basal activator production? Where
do these branches lose stability or end as communication is reduced?

For all sixteen cells on each accepted frozen endpoint,

$$
\dot a_i=\rho+\frac{a_i^2}{b_i}-a_i+sD_a(\Delta a)_i,
\qquad
\dot b_i=\beta(a_i^2-b_i)+sD_b(\Delta b)_i.
$$

All 32 variables evolve. There is no clamped reservoir, mechanical motion,
dilution or division. The operator and volumes retain their accepted values.
This first full-network study fixes saturation at zero and tests two slices:

1. Basal production rho from 0 toward 0.2 at full coupling s=1.
2. Coupling s from 1 toward 0 at rho=0.001, the value that removed low-state
   retention at s=0.01 in all three preselected held-neighbor withdrawals.

The homogeneous state is a=1+rho, b=(1+rho)^2, **not (1,1)**. Its Jacobian is
checked both directly (32 by 32) and via the 2 by 2 reaction/transport blocks
for each graph eigenvalue. The reusable model also supports saturation, but
this study does not survey it.

## Inputs and numerical method

- All 24 accepted endpoint graphs: three existing fresh histories 1101–1103,
  four inherited mechanical contexts, both source clocks. Use settled native
  (`untouched`) and exact-exchange (`exact`) patterns. The uniform family is
  calculated separately. Mechanical branch names describe inherited graphs;
  no mechanical coefficients are being swept in this frozen calculation.
- Use the compact, accepted crossed-context input arrays, verifying their
  consumed hashes and parent assessment. These arrays include the entire
  chemical state, conservative graph and compartment volumes. No need to reload
  or rehash unrelated phase fields. No new histories are generated.
- Correct initial states to equilibria at each slice's starting parameter.
  Track the residual, stability, full spectrum and chemical contrast at every
  accepted point. Use log concentrations to maintain positivity.
- Pseudo-arclength coordinates are log concentrations divided by sqrt(32),
  with parameter scaled by 0.05 for rho and by 1 for coupling. Correct both the
  steady-state equations and the arclength constraint. Continue through folds
  onto unstable branches; do not substitute time integration for continuation.
- Repeat every branch with maximum arclength step 0.04 and 0.02. Adaptive steps
  may decrease to 1e-5; stop after 1500 attempted points or at a physical
  parameter boundary, or when log-activator SD falls below 1e-5 near the uniform
  branch. A step floor/budget failure is unresolved, not a biological transition.
  Corrector trial parameters may leave the physical interval; retained points
  and scientific classifications must stay in it.
- Detect turning points by a sign change in the parameter tangent. Refine with
  the full steady-state equations plus a zero real Jacobian eigenvalue. Check
  simple nullity, parameter transversality and quadratic curvature before
  interpreting a resolved point as a nondegenerate fold. Record complex leading
  eigenvalue stability crossings as Hopf *candidates*, not proven periodic
  orbits. Sampled continuation is not an exhaustive search for all branches.

## Checks and decision rules

Require max absolute ODE residual <1e-8 and positive finite states. Stable means
largest real eigenvalue < -1e-8; positive above 1e-8 is unstable; retain critical
margins separately. Fold equation residual and near-zero eigenvalue must be
<1e-7, next singular value >1e-5, and absolute transversality and curvature
>1e-6. These are floating-point checks, not rigorous bifurcation certification.

Compare detected event parameters between arclength steps (<1e-4) and between
source clocks (<1e-3). Match equilibrium anchors by parameter and state, not
array index. Require corresponding state log RMS <1e-4 between arclength steps
and <1e-3 between source clocks, with stability/termination agreement except
explicitly identified near-critical cases. Numerical failures remain visible.

A separate implementation reconstructs residuals, full Jacobians and uniform
dispersion spectra from saved arrays. It checks fixed-parameter anchor roots
with another solver and validates selected outcomes by Radau/BDF integration
on the refined graphs: native/exchanged starts and their uniform references
at rho=0.01,s=1 and rho=0.001,s=0.01, for 960 units, with deterministic
0.1% log perturbations that preserve each species' starting amount.
Both methods must agree in sampled log concentrations within 1e-5.
Settled endpoints require residual <1e-6 and growth < -1e-8; otherwise label
unresolved. Pattern contrast uses log-activator SD >0.1; a uniform return
requires max log distance to the **new** homogeneous state <1e-4.

In particular, do not infer that the full network has only one attractor merely
because these starting families reach uniform chemistry. Branch existence,
local stability and accessible outcomes are separate measurements. A stable
pattern at basal production does not establish formation from small fluctuations
or identity inheritance.

## Reporting and next decision

Report outcomes by **three histories**, with contexts, seeds, source clocks and
continuation refinements nested within them. Preserve the earlier target-only
screen and its exact source snapshot. New science arrays go to the data4 output
root. Make the current claim depend on full-network evidence if supported;
then proceed to existing-data predictors and the transport/shape/inheritance
priorities rather than expanding this parameter grid indefinitely.
