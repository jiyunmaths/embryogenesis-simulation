# Pairwise interface law and explicit-contact reference: bounded CPU screen

Registered before running the panel. This is a constitutive/reference test, not
another symmetric-doublet sweep, a developmental simulation, or permission to
replace the production backend. Outputs go to data4. No chemistry is integrated.

Use an independently specified symmetric matrix of positive interface tensions.
Test the four-phase matrix with upper triangle (01,02,03,12,13,23) =
(1,1.2,1.4,1.1,1.3,1). It satisfies strict triangle inequalities but cannot be
written as sigma_ij = k_i + k_j. This separates pairwise expressivity from the
previous additive-phase model. Complete-wetting cases are excluded here.

The candidate diffuse energy follows the asymmetric XMPF construction of
[Toth, Pusztai and Granasy](https://arxiv.org/abs/1508.04311), equations 29–35:

$$
E=\int\left[\frac{3\delta\bar\sigma(\mathbf u)}{2}
\sum_i|\nabla u_i|^2+\frac{3\bar\sigma(\mathbf u)}{\delta}g(\mathbf u)\right]dV,
\quad \bar\sigma=\frac{\sum_{i<j}\sigma_{ij}u_i^2u_j^2}{\sum_{i<j}u_i^2u_j^2},
$$

$$
g=\frac1{12}+\sum_i\left(\frac{u_i^4}4-\frac{u_i^3}3\right)
+\frac12\sum_{i<j}u_i^2u_j^2.
$$

Here u_i are phase fractions, including medium when used for cells; delta is the
logistic length (old epsilon / sqrt(2)), and sigma_ij is energy per area.
On a binary interface, u=logistic(x/delta) has energy per area sigma_ij.
The pair-weighted coefficient allows different tensions without changing delta.
At pure vertices the ratio is undefined; its bounded fallback contributes no
energy where both the barrier and spatial gradient vanish. Spatial energy uses
midpoint fractions on grid faces. The implementation must include derivatives
of the coefficient, not just substitute it into the old force.

Relax with a symmetric pair mobility u_i u_j / ((1-u_i)(1-u_j)), interpreted as
zero when either phase is absent and one on an exact binary edge. Pair fluxes
sum to zero and dissipate energy. Reject steps leaving the simplex or increasing
energy; do not clip, renormalize or conceal rejected steps. Keep boundary values
fixed. This is a new CPU reference discretization, not a qualified GPU kernel.

## Fixed panel and gates

- All six binary interfaces, delta=0.03, domain [-0.45,0.45], spacings 0.01/0.005:
  relative planar energy error <=1%; finer error must not increase. Adding absent
  phases must preserve energy and active forces within 1e-10.
- Verify the analytic discrete force with independent centered directional
  energy differences (relative error <=1e-6), relabeling invariance (1e-10),
  zero summed phase rate (1e-10), and nonpositive energy rate.
- Relax interface 02 in four phases, with zero or 0.001 localized total seed
  split between absent phases 1 and 3. Both spacings and dt=0.00005/0.000025,
  horizon 0.2. Require finite simplex values, nonincreasing energy, absent phase
  <=1e-12 when unseeded, seeded peak <=1.01 times its initial value, paired final
  field difference <=1e-4, and refined planar energy error <=1%. No extension
  after seeing a failed gate. Record every backtrack and actual accepted time.
- Solve a sharp three-interface junction independently by minimizing weighted
  segment lengths to three fixed anchors. Equal tensions and (1,1.3,1.6), two
  off-center starts each. Force residual <=1e-7 and angles within 1e-4 degrees
  of the Neumann triangle. This is a reference target, NOT a diffuse-junction
  verification. A moving diffuse junction and asymmetric doublet remain next.
- Define direct membrane contact as the shared area of two explicit opposed
  planar polygonal faces. Parallel but separated faces have zero direct contact;
  edge/point contacts have zero area. Test circles as 64/128-vertex polygons,
  radii 0.15/0.2, rotated and unrotated, gaps 0, 0.25, 1, 4 old-interface widths.
  Area error <=1%; nonzero-gap leakage <=1%. Machine-coordinate tolerance is
  distinct from an interface-width/graph cutoff. Unresolved near-tolerance
  geometry must be rejected, not silently classified as contact.
- Check unequal-volume conservative exchange with g=P*A and separately g=D*A/ell
  (relative amount and concentration errors <=1e-12); a gap must preserve initial
  concentrations exactly. P and D are not calibrated or interchangeable.

These geometric faces are supplied ground truth. This test does not reconstruct
them from diffuse fields; no passing result can remove that unresolved step.
Biological ligand communication across extracellular space must not be set to
zero merely because direct membrane contact is absent. Retain full ligand
kinetics and choose the transport mechanism before coupling it to geometry.

## Decision

Report diffuse material checks, sharp-junction reference and explicit-contact
checks separately. Even an all-pass result only permits the next asymmetric
moving-interface/junction test. Four-to-eight-cell packing, topology changes,
physical permeability, volume mechanics and developmental integration remain
unqualified. No new developmental histories are added.
