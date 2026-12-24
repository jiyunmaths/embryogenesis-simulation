# Moving alpha=1 ternary-overlap junction: registered test

This is the moving qualification of the [screened candidate](junction_ternary_assessment.md).
No original study or production source is modified. It asks whether the new
energy suppresses an extra phase while relaxing to acceptable junction geometry.
No volume control, cells, chemistry, polarity, division or new histories are added.

## Fixed design

Use the same displaced three-sector initial geometry, fixed exterior disk and
pair tensions as the original moving-junction study. Add the ternary-overlap
energy at alpha=1; use its exact derivative and the unchanged pairwise mobility.
The candidate is isolated in `embryo/moving_ternary.py`. Float64 Numba code must
match the independent NumPy candidate before launch; no fast-math or clipping.

Eight paths: dx=0.02/0.01, dt=0.00005/0.000025, fourth-phase Gaussian seed=0/0.001.
Delta=0.03, disk radius=0.45 in the square [-0.5,0.5]^2. Initial displacement,
seed width=0.09 and fixed exterior match the earlier study. End at model time 6;
observe every 0.25; save fields at 0,1,...,6 and 5.25,5.5,5.75. No automatic
extension or substituted run. Four independent one-thread CPU workers. The
8-step numerical probes and 200-step timings are implementation preflight, not
scientific evidence. Save new outputs on data4.

At each fixed step reject nonfinite fractions, values outside [0,1], or energy
increases above 1e-12*max(1,abs(energy)). No clipping, renormalization or adaptive
step recovery. Preserve fixed exterior fractions exactly and require maximum
simplex error <=1e-10. Save explicit failure evidence; no partial-panel pass.
At initial and final states compare energy/force and eight-step trajectories
against NumPy (absolute discrepancy <=1e-10) and require exact split-step restart.

## Prospective readouts

Retain original center and radial measurements as diagnostics only. The primary
angle measurement uses the independently fitted interface tangents in the
3–5 delta band; it must resolve in every late observation, t=5 through 6.
For fine-grid paths also require the 5–7 delta band to resolve. Keep all three
bands in output; report coarse 5–7 and all 7–9 unresolved results without selecting
favorable replacements. The original radial failures remain unchanged.

Require each measured tangent angle in every required band to be within 5 degrees
of the sharp tension prediction. On the fine grid, agreement between the two
required bands must be within 2 degrees. The extrapolated line intersection and
original equal-fraction center are reported separately. Position/motion gates
continue to use the latter, so no origin is chosen to improve a comparison.

## Gates

Numerical paths must pass the fixed-step, boundary, simplex, reference and restart
checks. Compare all five late saved states. Timestep differences: full field
<=0.002, center <=0.002, angles <=0.5 degrees. Mesh differences: fine-to-coarse
interpolated field <=0.03, center <=0.015, primary tangent angles <=2 degrees.
No extrapolation. Fine-grid clock pairs also compare the second required band.

For every path require displacement >=0.05, final distance to the sharp position
<=0.03 and <=25% of initial distance, and late maximum phase rate <=0.001.
Use the angle gates above. These are bounded synthetic tolerances, not wet-lab
calibration or a sharp-interface limit.

For the unseeded paths require maximum extra-phase fraction <=1e-12. For seeded
paths, peak over all steps <=1.01*initial peak; the recorded integral must never
exceed 1.01*initial integral. Both final peak and final integral must be <=0.1
of their initial values. Report these ratios even if another gate fails.
No positive numerical floor is imposed on the decaying phase.

On all unseeded late states (4 paths x 5 times), re-evaluate proportional-insertion
slope density over every evolving voxel and the local infinitesimal extra-phase
growth coefficient. Require minimum S>=-1e-8 and maximum L<=1e-8. If any active
fraction reaches 1 and makes L singular, report its count and mark the local
growth gate unresolved/failed; do not replace its denominator or omit those voxels.
The instantaneous limit is not a theorem for the full evolving system.

During the final saved-field audit independently evaluate the energy derivative
at each unseeded late state's minimum-S voxel using the independently checked
local-energy stencil. The moving state may have much smaller minor fractions
than the old saved fields, so prescribe relative perturbations in advance:
let s be the smallest strictly positive active fraction at that voxel, capped
at 1; use eta=s*10^-k for k=5,...,11. Set working decimal digits to
max(70,60+2*ceil(-log10(s))) to resolve changes of order s squared. This is a
fixed state-scaled rule, not amplitude selection after seeing convergence.
Record s, actual amplitudes and precision. Exact pure vertices are still reported
as unresolved for the growth gate above, not repaired by this derivative audit.

Use `mp.diff` as an independent cross-check. Require the last two derivative
estimates and `mp.diff` to be >=-1e-8 times voxel volume. Each must agree with the
NumPy analytic slope to 1e-12*voxel volume + 1e-4*abs(analytic slope), and the last
two estimates must agree within the same tolerance. Evaluate gates in high
precision and retain string values for differences below float64 range. This
avoids the previous broad absolute-error and oversized-perturbation loopholes.
If convergence is unresolved under this fixed rule, fail the precision gate
without extending the amplitude panel.

## Acceptance and scope

The panel qualifies only when all eight numerical paths, eight mesh/clock pairs,
all physical gates and all twenty late precision checks pass. The auditor must
reconstruct observations and gates from saved fields and verify source/artifact
hashes. An absent or failed path cannot become an ensemble conclusion.

Passing permits planning a controlled width/boundary study; it does not permit
volume-constrained cells, packing or developmental adoption yet. Failure remains
informative about numerical saturation, relaxation, angles or extra-phase
stability; do not silently retune alpha, time, tolerances or mobility.
Pin the candidate sources, tests, protocol/configuration and prior screen plus
precision evidence before launch. All previous study outcomes remain intact.
