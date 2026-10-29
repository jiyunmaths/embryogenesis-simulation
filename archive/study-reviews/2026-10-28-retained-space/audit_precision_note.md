# Independent transport-distance audit precision

The first saved-data audit stopped while checking a parent continuous
expression-distance reduction. The independent transport linear program used
HiGHS defaults and differed from the exact expanded-assignment calculation by
3.17532234e-9 in a reduction near -0.005463. This exceeded the audit's unchanged
rtol=1e-8/atol=1e-9 comparison, though it is far below the registered 1e-4
effect guard. No scientific acceptance was granted by that attempt.

The audit was corrected by requesting dual simplex with primal and dual
feasibility tolerances of 1e-10. This strengthens the independent optimizer's
precision; the assertion tolerance, simulation code, trajectories, protocol,
effect guard, numerical gates and stopping rules are unchanged. The rerun
still verifies primal/dual feasibility and primal/dual objective agreement.
