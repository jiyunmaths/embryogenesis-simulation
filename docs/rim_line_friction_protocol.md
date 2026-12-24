# Finite contact-line friction: staged manufactured-cap test

Registered before calculation, after the earlier shape-response mesh failure
and the post-result Young-force and boundary-line-force diagnostics. This is
one manufactured, fixed-contact doublet family; it is not an embryo model or
a fitted treatment. **No prior result is overwritten.**

## Metric and controls

Keep the full original area energy, forces, two cell-volume constraints,
mobility 0.05, free tension 1 and contact tension 1.2. Change only the
overdamped friction metric. Let `A_i` be the lumped physical-triangle area,
counting the shared interface once; `L_i` is half the sum of lengths of all
incident edges of its physical contact rim, each rim edge counted exactly
once. Set `M_i = A_i + ell L_i` and use it in the constrained-velocity and
volume-retraction calculations at each configuration. The friction length
`ell = zeta_line/zeta_area` has units of length and remains fixed across mesh
refinement. This is line *friction*, not line tension or an energy term. The
metric damps all three velocity components at rim nodes; it is not asserted
to be a measured biological constitutive law. Use model length units, not
microns: no absolute experimental calibration exists.

Static stage: lengths `ell = 0, 0.05, 0.20` in those units. Use the audited
16/32/64-sector control and determinant-one shape starts from the earlier
factorial study. Save full per-node area metric, line weights, total metric,
energy gradient, volume gradients, Lagrange multipliers, velocity, constrained
force and each nodal dissipation, plus unique physical rim edges. Independently
check finite positive metric; identical energy and energy gradients across
lengths; `sum(L_i) = perimeter` to 1e-12 relative; exact identification of
the shared rim with both free-patch boundaries; zero line weights elsewhere;
volume tangency, pressure KKT and `gradient·velocity + dissipation = 0`, each
to 1e-10 normalized by max(1, relevant quantity). `ell=0` must reproduce
the unmodified solver's weights, velocity and constraint projection to
1e-12. Static saved arrays and independent code-review/audit must pass before
launching the dynamics. A failed prerequisite is reported, not repaired by
changing this registration.

## Predeclared moving panel

For the only moving intervention select `ell=0.20`, specified now regardless
of static outputs; `ell=0.05` is static-only. Reuse `ell=0` baseline paths
from independent audited earlier studies: 16/32 sectors at dt 1/512 and
1/1024, and 64 sectors at dt 1/4096 and 1/8192. Run 12 new paths with the
same corresponding shape, mesh, starts, actual-clock targets and horizon
1/128. No shape or control is selected based on the observed effects.
Verify the baseline hashes and audit, and require every accepted timestep at
each mesh to equal its prescribed cap with disjoint fine/coarse sets. This
is temporal checking on each fixed mesh; the clocks are not identical across
mesh sizes. Report all pairs, including any incomplete or guard failure.

Save all accepted states, exact rational clocks, attempts, full forces, nodal
metric weights and velocities. Check each initial and accepted frame for
sampled triangle intersections and mesh topology, minimum triangle quality
>=0.15, initial interface quality >=0.5, volume error <=1e-10, energy increase
<=1e-11 and the existing one-percent dissipation budget. The saved-frame
check does not rule out a collision between frames. Affine volume ratios must
match their declared determinant to 1e-12. Max 256 accepted steps and 300 s
per path checked at step boundaries, one worker and single-thread BLAS/Numba,
6 GiB address space, total wall limit 40 minutes. One audit call cannot be
preempted; retain every attempted path and explicit incomplete/error state.

For each case compute `y=(Afinal-Ainitial)/Ainitial` and fractional energy
loss. Time comparisons require absolute discrepancies <=1e-5 (y) and <=1e-6
(energy), and disjoint full accepted-step sets. Each matched shape-minus-
control effect S must exceed the inherited 1e-6 floor and, for both time and
adjacent 16→32 and 32→64 mesh comparisons, retain its sign and differ by at
most 0.5 times the smaller magnitude. Adjacent-mesh branch y and energy-loss
discrepancies must be <=2e-4 and <=1e-5 respectively. Record raw signed
values regardless of gates, and report below-floor effects as unresolved.
Gates apply to the finite-friction panel and baseline separately, without
assuming the baseline failure disappears. Independent saved-frame audit is
required. A favorable result would be a bounded sensitivity finding for this
changed model, not proof of continuum convergence, contact detachment,
chemical transport, division or biological calibration.
