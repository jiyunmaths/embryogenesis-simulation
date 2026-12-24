# Fixed-bond doublet: same-start temporal refinement

This registration precedes the run. The only preparation is the first saved
state of `high_dt010_remesh` in the qualified strip continuation. Verify its
saved trajectory hash and previous independent audit before proceeding. All
three paths start from byte-identical vertices and identical connectivity.
This is one engineered doublet, not a cohort or a developmental simulation.

Retain the established fixed-bond force, volume, friction and energy-budget
model (free tension 1, interface tension 2.4, mobility 0.05). Requested
maximum steps are 1/256, 1/512 and 1/1024, with horizon 1/4, twice the
previous screen. The exact dyadic observation clocks are 0, 1/16, 1/8, 3/16
and 1/4. Force steps to land exactly on these clocks; record all accepted
steps, rejections and rational physical clocks. Stop a path on the existing
solver guard, a mesh audit failure, a step below 1e-8, or 4096 accepted steps;
retain partial data. No parameter or guard adjustments based on outcomes.

At each accepted state, require finite coordinates, closed oriented shells,
valid interface ownership and no detected nonlocal intersection (the exact
predicate with conservative broad phase); relative volume error <=1e-10,
triangle quality >=0.05, physical energy increment <=1e-11 and the existing
one-percent per-step dissipation budget. Sampling checks endpoints, not swept
faces. Keep the static remesh energy jump separate from physical dissipation.

For a full refinement pass require all three paths to complete and their
nonzero accepted-dt sets to be pairwise disjoint. At all common clocks,
compute maximum vertex displacement normalized by the cube root of mean
starting cell volume, and absolute interface-area difference normalized by
the initial interface area. Fine-versus-medium differences must each be <=
0.005 and 0.01 respectively, and no greater than 0.8 times the corresponding
coarse-versus-medium difference (unless both are below 1e-12). The signed
area trajectories, all pairwise discrepancies and actual accepted-dt counts
must be reported regardless of pass. These are screen thresholds, not an
established error bound, and comparison on one mesh cannot qualify spatial
convergence. Pin the protocol, starting state and physical source files.

No junction opening, contact-event model, chemical transport, ligand dynamics,
division, biology or experimentally calibrated prediction is claimed.
