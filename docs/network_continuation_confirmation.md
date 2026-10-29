# Confirmation of alternative patterns after global withdrawal

Registered after the main continuation/integration audit, before these additional
checks. This is a targeted confirmation of **all** unexpected patterned outcomes
at coupling s=0.01, rho=0.001: exact-exchange starts in history 1102 feedback-off,
history 1103 feedback-off, and history 1103 tension/adhesion. The original 72-case
screen and its passed audit remain unchanged.

1. Repeat each withdrawal from the corresponding coarse-source graph and its
   corrected s=1 starting state, using the same 0.1% amount-preserving preparation,
   960-unit horizon and independent Radau/BDF methods. Require patterned,
   settled outcomes and maximum endpoint log difference <0.001 versus the fine
   source. This adds three trajectories, not three histories.
2. On each actual coarse/fine endpoint, apply both signs of a deterministic 1%
   log-concentration perturbation and renormalize each species to its own initial
   amount. Integrate 240 units with Radau and BDF. Require positivity, solver log
   disagreement <1e-5, residual <1e-6, negative full-Jacobian growth below -1e-8,
   and return within volume-weighted log RMS 1e-4 of the corresponding endpoint.
   Twelve perturbation trajectories, nested in the same two histories.
3. Preserve failures as failures. No extra parameter search, additional histories,
   longer horizon, or saturation change is allowed in this confirmation.

Agreement would establish local stability of these alternative weak-coupling
patterns and source-clock reproducibility for these three selected contexts.
Together with the original uniform returns, this supports sampled local
uniform/pattern coexistence. It does not find every attractor, establish basin
volumes, preserve the original chemical roles, or measure biological identity.
