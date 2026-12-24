# Volume-centroid load for doublet release tests

Claude session, 16 November 2026. This note describes a geometric
replacement for the nodal-mean load. The diagnosis is in
[load_release_relaxation_assessment.md](load_release_relaxation_assessment.md):
q = b:x, the difference between the mean heights of the two cells' vertices,
changes when vertices slide tangentially. That lets the load do unlimited work
against drag, and the bonded doublet never comes to rest.

## Definition

`embryo/centroid_load.py`:

- `volume_moment(x, faces)` gives the exact V and ∫z dV of a closed,
  outward-oriented triangulated shell, with analytic gradients. It uses
  ∫z dV = ½∮z² n_z dA, which is exact per triangle.
- The load coordinate is q(x, g) = z̄₀(x) − z̄₁(x) + g, where z̄ₖ is the
  volume-centroid height of cell k.
- In the open phase each shell translates rigidly by ±g/2, so ∂q/∂g = 1
  exactly. The same g-row relation therefore holds: at rest the bonded
  reaction is 8A − F.
- `CentroidLoadGap` subclasses `SharedShapeGap`. It changes only the load
  direction, b(x) = ∂q_c/∂x, re-evaluated at every solve. Energy, drag
  metric, constraints and the open-phase geometry are unchanged.
- The load is equivalent to a uniform axial body force F/Vₖ spread over each
  cell's volume. It does not depend on how vertices are distributed over the
  surface.

## Checks

**Unit tests (`tests/test_centroid_load.py`, 4 passing):**
- Sphere centroid exact to 1e-12.
- Finite-difference gradient.
- A rigid translation moves q one-for-one.
- In-plane sliding on a flat face leaves q unchanged.
- Two-shell separation.

**Static checks on the qualified 16- and 32-sector doublet starts**
(`benchmarks/centroid_load_static.py`; output
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/centroid-load-static-v1/result.json`).
All gates pass:

| Check | 16 sectors | 32 sectors |
|---|---:|---:|
| Shell volume vs model | exact | 6e-15 |
| Finite-difference gradient (relative) | 7e-10 | 1.2e-9 |
| Open-phase identity q(open) − (q_c + g) | 3e-15 | 1.3e-14 |
| KKT and tangency at F = 1 | 2e-16 | 4e-15 |
| Alignment with a random tangential field: centroid / nodal | 8e-4 / 0.021 | 6e-5 / 0.013 |
| Load change along the observed F = 12 creep sliding field: centroid / nodal | 0.019 (exact) / 0.243 | not computed |
| Bond reaction at F = 0 (8A) | 15.62 (15.67) | 15.97 (15.98) |
| Instantaneous reaction slope per unit load | −0.50 | −0.46 |
| Instantaneous zero-reaction load | 31.2 | 34.4 |

What the checks show:

- **Sliding does almost nothing to the new load.** Tangential sliding moves
  the centroid load 13–200 times less than the nodal load, and the
  difference grows with refinement, as expected for a geometric quantity.
- **The remaining sensitivity is real.** It comes from the change of the
  polyhedral surface itself.
- **The bond now feels the load immediately.** The bonded reaction responds
  about eight times more strongly to load at the instant of loading (slope
  −0.5 against −0.06). The instantaneous threshold drops from about 250 to
  about 31.

**Runner smoke test** (unregistered load 4000, scratch only): release is
bracketed at F = 31.2, matching the static instantaneous threshold. The
open-phase energy residual falls 5.41 → 1.48 → 0.37 per halving of dt.

## What this does not establish

- **No resting state has been shown yet.** It is not shown that the loaded
  bonded doublet comes to rest under this load, nor that release happens near
  8A once it does. That is the purpose of the draft release protocol below.
- **The load is still prescribed and uncalibrated.** Applying it as a uniform
  body force is a modelling choice, not a measured traction.
- **Rates are unchanged.** The friction length 0.2, mobility 0.05 and the
  doubled interface/rim drag of the shared-gap model still set every rate, and
  none is calibrated.

The release test has since been registered and run; see
[centroid_load_release_assessment.md](centroid_load_release_assessment.md).
- F = 40 releases at 31.17.
- F = 12 and F = 24 never come to rest: the contact peels until the
  interface quality guard stops the path.
