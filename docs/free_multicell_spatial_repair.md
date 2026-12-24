# A free-surface sampling repair candidate, before another moving run

This is a new static numerical-method experiment. It does not promote the old
failed free four-cell panel, and it does not launch physical trajectories,
division, fresh zygotes or experimental fitting. The exact method and stopping
rules are in [the registration](free_multicell_spatial_repair_protocol.json).

## What the first reconstruction establishes

The original strong facet Young-force residual is nonzero even on an exact
stationary continuum clipped-sphere geometry represented by flat triangles.
Independent reconstruction gives raw RMS values 0.31107, 0.16349 and 0.10829
at subdivisions 6, 9 and 12. They decrease further at 18 and 24. These are
preliminary reference observations obtained before registering this candidate;
they are not blind predictions or new mechanical trajectories.

All three original limits, 0.40, 0.25 and 0.18, are nevertheless met on those
reference meshes. The saved relaxed shapes give 0.51762, 0.33933 and 0.23807.
Thus an expected finite-facet bias alone cannot excuse the old failures.

At the saved time-180 geometries, independently reconstructed motion is
dominated by free-patch tangents (70.84%, 83.19% and 91.48% of weighted squared
speed), followed by tangents along contact rims (28.66%, 16.75% and 8.51%).
The original free-patch force remains active. Previous maintenance redistributes
triple curves and interface interiors; it does not redistribute free-patch
interior samples. That omission supplies a concrete new representation-method
question, rather than a reason for another timestep-only recovery repeat.

The full discrete variational residual is

$$
r=\nabla_X E-\sum_{k=1}^4 p_k\nabla_X V_k,
\qquad
\dot X_i=-\frac{\mu}{m_i}r_i.
$$

Here $m_i$ is the area-lumped friction weight counting every physical triangle
once. The pressures enforce all four instantaneous volume constraints. The
surface gradient itself splits exactly into contact-rim boundary loads,
other patch-boundary loads, and internal facet-crease loads. A strong local
edge conormal sum omits both the surrounding crease contributions and pressure
loads. The new diagnostic reconstructs all of them and checks their sum against
the direct energy derivative. This is a pressure-aware measurement, not a new
force law or a replacement acceptance threshold.

## The proposed zero-time map

Only the vertices strictly inside free-surface patches may move. Rims, triple
curves, multicurve junctions and every shared-interface vertex stay exactly
fixed, including during volume correction. A free vertex is proposed toward
its old neighbor centroid, with its unscaled displacement capped by

$$
r_{\rm map}=0.01\frac{h_{\max}^2}{L}.
$$

$h_{\max}$ is the largest free-patch edge and $L$ is the original reference
length. Each fixed strength, 0.25, 0.125 or 0.0625, starts from the **same**
original geometry. The candidate is projected to the nearest point on that
vertex's actual old incident triangles. No sphere, fitted plane, target angle,
axis or continuum stationary shape constrains the map.

A volume-only Newton correction then uses the same free-patch interior
coordinates, leaving shared interfaces and boundaries fixed. It restores the
original four physical target volumes; it does not retarget them to measured
rounding errors. Its iteration, condition-number and backtracking budgets are
fixed. All physical coordinates and the complete original tangential and
normal force field are available again during subsequent physical motion.

This is a numerical ALE representation map with zero physical time. Finite
flat triangles change under resampling. Its signed energy change must therefore
be recorded as a representation defect, never physical dissipation. The
original surface-energy functional and volume law are unchanged.

## What would constitute progress

The registered panel contains five analytic reference meshes and six saved
states: times 170 and 180 on meshes 6, 9 and 12. It tests 33 single maps. Every
map must meet the volume, quality, orientation, finite energy-defect and
geometry bounds. Shared geometry and direct contact areas must stay bitwise
fixed. For equal connectivity, barycentric correspondence gives a constructive
two-sided Hausdorff upper bound equal to the maximum vertex displacement;
this is stronger than checking only a finite nearest-point sample.

Independent gradient, volume and physical-velocity reconstruction and two
fixed directional finite differences check the arithmetic. Geometry/energy
defects must decrease as map strength halves; analytic geometric defects must
also decrease with mesh refinement. The fixed strongest map must reduce free
tangential squared speed by at least 1% without increasing free normal squared
speed by more than 1% at all four saved mesh-9/12 states. These prospective
method criteria are separate from the unchanged failed physical gates.

If any admissibility, consistency or efficacy criterion fails, report that
failure and stop this candidate. A smaller strength is not an outcome-dependent
rescue condition. A favorable static speed change alone does not qualify
mechanics or establish that all shape, force and dissipation errors improve.

Only after a separate freeze and all applicable static gates pass could a
bounded moving panel be considered: baseline/candidate on meshes 9 and 12,
using exact saved time-170 inputs, ending at 180, with at most 10,000 accepted
steps and 30 minutes per path. The scheduling and accounting of maps would
need a concrete registration first. That future panel remains **not admitted**.
Budget exhaustion would be recorded as incomplete, rather than a physical
failure or a reason to extend the run automatically.

## Developmental and experimental readiness

Mechanical cytokinesis, changing multicell topology and fresh zygote cohorts
remain blocked on their prerequisites. The confined contact/medium bridge is
qualified in its own scope; it does not qualify free multicell development.
No cavity-driven tissue axis follows from the current fixed-topology model.

The experimental identity prediction still lacks the same four inputs:
readout/error law, starting ensemble, physical clock and drug-to-signaling
intervention. This numerical study supplies none of them. Reserved outcomes
remain closed, and no fit or new biological prediction is scored.

[New arithmetic and map implementation](../embryo/free_patch_reparameterization.py),
[static runner](../benchmarks/free_multicell_spatial_repair.py),
[manufactured tests](../tests/test_free_patch_reparameterization.py),
[external readiness evidence](identity_next_external_gates.md).
