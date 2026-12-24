# A coupled state map before developmental expansion

Registered 13 November 2026 before these calculations. Existing single-cell
fold estimates, noise-formation results and source-restoration outcomes are
known. [Protocol](identity_state_map_protocol.json). This is a deterministic
mechanism study, not an empirical calibration or a new cohort.

## Questions

1. Which physical equilibria of the published four-variable intracellular
   circuit exist across ligand input, and which are stable?
2. Which mixtures are self-consistent when those cells produce and lose their
   own common ligand? Does the reference system support distinct profiles, or
   does it require a declared source/loss change?
3. Are actual native/restored tissue endpoints close to stable roots of the
   same fully coupled graph equations?
4. Can a uniform endogenous progenitor amplify infinitesimal differences, or
   does formation require finite perturbations/noise or a changing environment?

## Exact equilibrium reduction, not a fast-variable approximation

The intracellular state is x=(G,N,R,E). At equilibrium, receptor activity R is
fixed algebraically by its production and turnover. ERK activity E is the unique
physical root of its balance equation on [0,1]. Substitute these exact stationary
relations into the two G/N rate equations. Solve those two equations on their
physical bounds, then verify the full four-component residual and Jacobian.
No timescale separation is introduced: stability still uses the full dynamics.

The single-cell input grid and deterministic 7×7/13×13 seed refinements are
fixed in the protocol. Retain unstable roots as well as stable ones. Search for
fold candidates using the equilibrium equations and singular reduced Jacobian;
check the full near-zero eigenvalue and nondegeneracy diagnostics. The finite
discovery procedure is not a mathematical proof that every root was found.
Preserve coverage disagreements. Activity bands describe roots and do not
define their existence or stability.

## Self-consistent mixtures

For a shared ligand pool with k candidate profile groups, group sizes n_j and
total n=16, require

$$
f(x_j,F)=0,\qquad
\sum_j\frac{n_j}{n}q(N_j)-k_F F=0.
$$

Here f is the unchanged intracellular reaction law; q is N-dependent secretion;
k_F is ligand loss. Group membership is a root-search representation. The same
equations apply to every cell; no fate-specific law or target ratio is imposed.
Groups may merge at a root and must not be counted as distinct identities.

Enumerate all integer partitions of sixteen cells into up to three groups.
Use fixed root templates and primary/refinement signal seeds. Fixed-input
unstable templates are also used for singleton groups; repeated groups require
stable cell modes to make a stable population. Evaluate all discovered roots
using the collective (4k+1)-variable Jacobian plus each cell's four eigenmodes
repeated n_j−1 times. This accounts for all 4n+1 modes. Testing the collective
matrix alone could falsely certify a mixture unstable to splitting within a group.

Keep reference coefficients first. Four explicit sensitivity variants halve or
double secretion or loss separately. They are changes to inherited published
model coefficients, not measured uncertainty or fitted improvements. Discoveries
at altered coefficients do not validate the original parameterization. Primary
and refinement seed discoveries are compared; absence remains bounded-search
evidence, not an impossibility theorem.

## Actual tissues and initiation

For every original parent preparation, polish both native and restored t=300
endpoints at both timesteps. Use the exact alive-cell graph and full chemistry
and ligand variables. Compare analytic-Jacobian Newton and bounded least-squares
roots, physical residuals, movement from the saved state and full graph spectra.
A root farther than 0.05 in normalized coordinates is not a qualified nearby
endpoint equilibrium. Report instability, marginality, solver disagreement or
nonconvergence as outcomes. Graph relabelings are not independent identities.

At uniform endogenous roots also examine ring and degree-six local-transport
modes with matched total conductance. Uniform-state stability answers local
initiation, not finite-amplitude basin access or stochastic switching. This
calculation does not silently substitute an idealized background for the saved
heterogeneous tissues.

## Verification and stopping

Manufactured tests check exact reduction, analytical derivatives, grouped versus
full population spectra, within-group unstable modes, source balance and root
classification. An independent reader reconstructs rates, finite-difference
Jacobians, stability and reported summaries from saved roots, without importing
producer analysis. A successful root/stability audit does not certify exhaustive
branch discovery. No experimental datasets, new noise histories, divisions,
mechanics, data fitting, irreversible fate locks or biological identity claims.
The next integration is decided only after this map and registered separately.

## Assessment

[Results, numerical qualification and next decision](identity_state_map_assessment.md).
The state map separates stable alternatives from their developmental formation;
no source fitting or growth study is implied by a verified mixed root.
