# Four closed cells: track changing shared interfaces and conservative exchange

## Representation decision and bounded question

The [curved-interface test](contact_geometry_assessment.md) measured supplied
patches but did not create their adjacency. The [dry-contact test](contact_dynamics_assessment.md)
updated two-object events under an imposed indentation law, without constructing
closed deforming cells. Neither supplies the production phase-field model with
a qualified moving contact network.

For this feasibility check, choose **explicit material partitions with shared
interfaces** rather than another fit to diffuse overlap. Use four closed
rectangular 3D cells and an explicit medium region. Their face locations move;
adjacency is derived from the resulting partition, not supplied as contact
labels. This is the first restricted topology-changing smoke test of that
representation. It is not a replacement mechanics model or a general mesh
tracker, and it does not reconstruct these cells from phase fields.

The observable is the shared-interface area A_ij and resulting passive-tracer
concentration c_i=m_i/V_i. The observation map is geometric area to direct
conductance, g_ij=P A_ij, followed by amount exchange. Its independent references
are analytic geometry and a separate ODE implementation, **not embryo data**.
This is numerical/representation feasibility, not an unfitted experimental
prediction. No new cell identity, spontaneous axis or developmental history is
claimed. Physical calibration still needs the previously identified pipette,
pressure and sample-crosswalk inputs.

## Geometry and motion fixed before execution

[Configuration](contact_tracking_config.json),
[contact utility](../embryo/contact_geometry.py),
[existing benchmark runner](../benchmarks/contact_geometry.py).

The domain is [-1,1] by [-1,1] by [0,1]. Two cells occupy the bottom row and two
the top row. Their vertical cuts are b(t) and a(t), respectively, where

$$
a(t)=\begin{cases}-0.3+0.6t,&0\le t\le1,\\0.9-0.6t,&1<t\le2,\end{cases}
\qquad b(t)=-a(t).
$$

Owners 1/2 are bottom-left/right; owners 3/4 are top-left/right. Without medium,
the rows meet at y=0. In the medium control their adjacent faces are at
-g/2 and +g/2, with g=0.1 and an explicit medium slab between them. All cells
span the full z height. The box coordinates define a sharp material embedding
with no hidden sub-resolution film. This assumption does not resolve ambiguity
in the old diffuse fields or establish a biological contact law.

The candidate receives closed box bounds, owner IDs and medium bounds; it must
validate finite positive volumes, disjoint interiors and complete domain
coverage. Shared partial faces are intersections of opposed coincident material
faces. A positive gap is never rounded into contact. Zero-area edge/point
intersections carry no conductance. New contact episodes get new interface IDs;
lost edges cannot retain stale conductance or reuse an old episode ID.

Independent geometry gives A12=A34=1-g/2. At g=0,

$$
A_{13}=1+\min(a,b),\quad A_{24}=1-\max(a,b),\quad
A_{14}=[b-a]_+,\quad A_{23}=[a-b]_+.
$$

At positive g all four cross-row direct-contact areas are exactly zero. This
does not prohibit extracellular diffusion; that transport route is absent here.
The 1--4 interface has two positive-area episodes, the 2--3 interface one.
All sampled topologies must agree, including the zero-area exchanges at t=0.5
and t=1.5. These times and the reversal at t=1 align with every registered grid;
this does not test general event localization or off-grid crossing accuracy.
Implementation uses the equivalent factored a=0.6*(0.5-abs(t-1)) so those
mathematical zeros are exact on the registered grids, without deleting any
positive contact by a tolerance.

## Transport and fixed calculation budget

Use initial concentrations (1,0.2,0.8,0.1), permeability P=0.2, and a matched
P=0 control. Volumes change with the prescribed cuts. Advance **amounts**, not
concentrations, using

$$
\dot m_i=\sum_j P A_{ij}(t)\left(\frac{m_j}{V_j(t)}-\frac{m_i}{V_i(t)}\right),
\qquad c_i(t)=\frac{m_i(t)}{V_i(t)}.
$$

The candidate freezes the generator at each step's midpoint and applies its
matrix exponential. Equal and opposite pair fluxes conserve total amount.
With P=0 every cell's amount stays fixed while its concentration changes by
prescribed dilution/concentration. No reaction or ligand kinetics are added.
Medium is not a chemical compartment in this direct-contact assay.

Run the touching cycle, resolved-medium cycle and zero-permeability cycle at
dt=1/32,1/64,1/128: **nine candidate paths**. Reuse one analytic-geometry Radau
and BDF reference per case: six reference trajectories, split into 24 smooth
solver intervals. The independent audit may run one DOP853 reference per case:
three further trajectories in twelve intervals. These are numerical controls,
not independent histories. There are zero experimental datasets, parameter
fits, GPU jobs or new developmental simulations.

## Prospective gates and stopping

Require every required geometry to resolve; abstention is a failure of this
restricted panel. Verify closed consistently oriented cell meshes independently,
positive volumes, reciprocal interfaces and volume/area agreement within 1e-12.
Require exactly zero cross-row direct conductance through the medium, correct
contact-episode counts and no stale edges. The zero-permeability control must
retain the touching case's topology and each cell's amount to 1e-12.

Relative total-amount error must be at most 1e-12; amounts stay nonnegative to
roundoff. Candidate/reference concentration errors must be at most 1e-4 at
every timestep, with finest-grid error at most 1e-5. Errors must not increase
under refinement, allowing 1e-12 roundoff slack. The two source reference
solvers must agree within 1e-9. Flat closed-box faces are exact geometry here;
no curved-mesh convergence or mechanical energy-dissipation claim is made.

Freeze configuration, design and implementation before execution. Preserve
failures without retuning. One report and independent saved-array audit close
the test. A pass qualifies this chosen kinematic embedding and moving-volume
exchange only. Force-driven deformation, wet-contact calibration, arbitrary
curved topology, division and integration with the production mechanics remain
separate requirements; another manufactured-area panel cannot supply them.

## Result: changing explicit adjacency and moving-volume exchange pass

The nine-path candidate panel completed on 9 November 2026 in **3.42 seconds**.
All registered geometry, topology, amount, control and accuracy gates pass.
The independent reader passes **49,108 checks with zero discrepancies** in
5.87 seconds, using exactly its three registered DOP853 reference trajectories.
Ninety-two focused tests pass, retaining the earlier curved-patch behavior.

| Case | Maximum concentration error, dt=1/32 | dt=1/64 | dt=1/128 |
| --- | ---: | ---: | ---: |
| Contact cycle | 2.052e-5 | 5.130e-6 | 1.283e-6 |
| Resolved-medium control | 1.569e-5 | 3.922e-6 | 9.805e-7 |
| Zero permeability | Roundoff | Roundoff | Roundoff |

These table errors use the source Radau reference. Independent DOP853 errors
agree to rounding; zero-permeability amounts agree exactly with its reference.
The approximately fourfold improvement on halving dt is consistent with
second-order accuracy for this aligned-event prescribed trajectory. It is not
a general order proof for changing curved meshes or off-grid contact events.
The maximum Radau/BDF concentration discrepancy is 1.01e-10.

Every required sampled and midpoint partition resolves. Shared areas differ
from the source analytic formulas by at most 1.11e-16; volume relative error
is at most 2.22e-16. Independent saved-embedding checks pass, including mesh
edge incidence, outward orientation, surface area, signed volume and coverage.
Maximum mesh-volume relative error is 4.44e-16 and vector-area closure error
is zero.

The tracker finds the two 1--4 episodes and one 2--3 episode, retires lost
interfaces, and assigns a new ID on recontact. The zero-area exchanges at
0.5/1.5 carry no diagonal conductance. All cross-row direct areas are exactly
zero in the medium case. At P=0, topology is unchanged and every cell's amount
is exactly constant, while its concentration still changes with volume.
Maximum relative total-amount error across all nine paths is **1.55e-15**.
No fitted cutoff or deleted positive-area contact was used.

![Closed-cell geometry, contact episodes and transport refinement](images/contact-tracking.png)

The three snapshots show closed cell meshes from the saved touching-cycle
path. Colors and numbers identify persistent owners, not fates. The outer box
is fixed and cell-face motion is prescribed. The lower panels show the changing
partial interfaces and registered transport errors. Neither imposed motion nor
the contacts it causes count as spontaneous shape symmetry breaking.

The bounded conclusion is that **an explicit closed material embedding can
supply a changing contact graph and conservative moving-volume exchange without
inferring contact from diffuse overlap**. This is demonstrated for axis-aligned
boxes only. It does not identify topology in the current phase fields, evolve
cells under force, explain wet adhesion/film drainage, qualify curved-cell
rearrangements or implement division. The chosen prototype representation is
explicit shared interfaces; it has not replaced the production solver.

Close this kinematic smoke test. Further integration needs a force-driven
closed-surface model and a justified physical contact/medium law, rather than
another supplied-area or prescribed-motion panel. The missing calibration inputs
and moving-material qualification remain open. No experimental outcomes,
reserved datasets, developmental histories or GPU kernels were changed.

Artifacts are under
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/four-cell-contact-tracking-v1/`.
The compact NPZ, including closed meshes and transport midpoints, occupies
0.26 MB. Candidate and benchmark files with the same basename are archived in
separate source subdirectories. Summary SHA-256:
`23524690afc2c387e008fd44bee9c2f94b055be4f0ef56d78404051979216609`.

```bash
python benchmarks/contact_geometry.py prepare --config docs/contact_tracking_config.json \
  --output /tmp/four-cell-tracking-recheck
python benchmarks/contact_geometry.py run --output /tmp/four-cell-tracking-recheck --workers 1
```
