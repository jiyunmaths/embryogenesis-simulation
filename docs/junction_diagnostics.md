# Saved-junction energy and tangent diagnostics

Prospective specification for analysis of the completed moving-junction test.
This is a new diagnostic, not a correction of its failed physical gates. No
trajectories will be extended and no production solver will change. Save outputs
under data4. The existing run's source pins and artifact hashes must verify.

## Fixed saved-state panel

Use all eight paths at t=5,5.5,6 for tangent readouts (24 states). For insertion
energetics use the four exactly unseeded paths at those times (12 states).
For removal energetics use the four seeded endpoints at t=6. Preserve mesh,
timestep and seed identities; none is an independent embryo history.

## Energy response

Let a saved unseeded state have u3=0 and sum_i u_i=1. For each prescribed
nonnegative profile q, perturb along the simplex:

$$
u_i(\eta)=(1-\eta q)u_i\quad(i=0,1,2),\qquad u_3(\eta)=\eta q.
$$

Use Gaussian width 0.09, centered either on the saved equal-fraction junction or
on the original initial junction (the original seed location). Set q=0 on the
fixed exterior; use its natural peak without renormalization. Amplitudes are
1e-6,1e-5,1e-4,1e-3. No optimization of the perturbation after seeing the result.
With mu_i = delta E / delta u_i, the directional derivative is

$$
E'(0)=\int q\left(\mu_3-\sum_{i=0}^2u_i\mu_i\right)\,dA.
$$

Compare it with the physical, one-sided second-order estimate
[-3E(0)+4E(eta)-E(2eta)]/(2eta). Require a derivative agreement at eta=1e-5
within 1e-6 absolute plus 1e-4 relative; report every amplitude and error.
Measure actual energy changes, not just the sign of a calculated force. A
resolved energy-lowering insertion requires E'(0)<-1e-8 and E(eta)-E(0)<-1e-12
at eta=1e-5 and 1e-4. Other outcomes remain unresolved or non-lowering under
these probes. These floors are numerical, not biological effect thresholds.

Also evaluate the mobility-predicted small-amplitude rate, since an exactly
absent phase cannot appear under this mobility:

$$
\lim_{\eta\to0^+}\frac{\dot u_3}{\eta}
=q\sum_{i=0}^2\frac{u_i}{1-u_i}(\mu_i-\mu_3).
$$

Compare it with the actual perturbed rate at all amplitudes (fixed exterior
excluded). Report integrated rate and spatial discrepancies. This is a
one-sided directional response, not a full Jacobian spectrum or proof of
asymptotic stability. For seeded endpoints also remove u3, redistribute its
fraction proportionally among the other phases, and measure the energy change.
This changes the local fractions; it is not an independent equilibrium solution.

Controls: complementary planar 0/2 profiles, same tensions and delta=0.03,
at spacings 0.02/0.01, with only phase 3 seeded by a width-0.09 Gaussian. Use a
1D domain [-0.5,0.5], fixed endpoint values. Report derivative, finite-amplitude
energy and rate rather than demanding an exactly zero discrete derivative.
These are planar reference energy calculations, not new relaxation runs.

## Independent interface directions

Extract u_i=u_j contours by marching squares for pairs 01,12,20. Keep points
where the pair dominates the other phases. Fit each segment by orthogonal
least squares, without forcing it through the equal-fraction center. The center
is used only to select distance bands and orient rays outward.

Keep all three bands: 3–5 delta, 5–7 delta, 7–9 delta. Exclude points within
2 delta of the fixed disk boundary. Require exactly one retained segment per
pair, at least four points, along-line span >=0.03 and RMS transverse residual /
span <=0.03. Unresolved/curved bands must be reported, not substituted with a
more favorable band. Retain fitted directions, residuals and sample counts.
Angles follow from the three fitted outward directions. Reconstruct their
least-squares intersection independently and report its displacement from the
equal-fraction center and non-concurrence residual. A good fit is not a guarantee
of a physically correct triple junction or sharp-interface limit.

Validate on manufactured symmetric/asymmetric straight-ray interfaces and on a
curved segment that must fail the straightness gate. Compare measured tangent
angles with the sharp prediction and the original radial measurements. No
new tangent result can retroactively turn the original radial-angle test into
a pass. The question is how much of the failed angle readout is due to its
measurement definition, rather than an already-proved force-law error.

## Decision

If consistent energy-lowering insertions are found, prioritize constitutive
stability of multiphase junctions; longer integration or finer timestep alone
is not a remedy. If tangent angles substantially reduce the discrepancy, retain
that as a readout diagnosis while keeping the energy failure separate. Otherwise
propose controlled interface-width/boundary checks. Do not launch such a sweep
as part of this diagnostic. Volume-constrained cells, packing, contact
reconstruction and developmental integration remain gated.
