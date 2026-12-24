# DRAFT: centroid-load release test (superseded)

**Superseded on 16 November 2026.** This draft was registered as
[centroid_load_release_protocol.json](centroid_load_release_protocol.json)
and run. The results are in
[centroid_load_release_assessment.md](centroid_load_release_assessment.md).
This file is kept as the pre-registration draft.

This draft has not been registered or run. To register it, turn it into
`docs/centroid_load_release_protocol.json` (the runner
`benchmarks/centroid_load_release.py` refuses to run without that file), pin
the hashes, and only then launch.

## Design

**Unchanged from `load-release-relaxation-v1`:**
- Model: the 16-sector start, the consistent P1 drag with friction length
  0.2, mobility 0.05, two-update retraction and the projected midpoint
  integrator.
- Event handling: the near-release margin of 1.0, 16 refinement substeps,
  bisection to 1e-10, and the open phase.
- Gates: quality, volume, KKT, energy ≤ 1e-4·max(1, D) with a residual ratio
  ≥ 3 per halving, and clock agreement.

**Changed:** the load is the volume-centroid coordinate
q = z̄₀ − z̄₁ + g, with step work F_mid·Δq computed exactly.

**Ramp:** F(t) = F_p·min(t/(1/128), 1), with clocks 1/1024 and 1/2048 and
horizon t = 4.

**Plateaus chosen from the static analysis** (16 sectors: 8A = 15.67; the
instantaneous zero-reaction load is 31.2):

| F_p | Expected | Why |
|---:|---|---|
| 0 | no release | control |
| 12 | no release; the reaction settles toward 8A − 12 ≈ 3.7 if the shape comes to rest | below the threshold at rest |
| 24 | **release only after relaxation**, the key discriminating arm | above 8A but below the instantaneous threshold of 31 |
| 40 | release during the ramp, near F ≈ 31, at t ≈ 0.0061 | above the instantaneous threshold |

**Pre-run check to add:** a zero-load stability probe of the midpoint step
with the centroid load. This reveals no loaded outcome, because the step
operator at zero load does not involve the load.

## Draft forecast (to be fixed at registration)

| Item | p |
|---|---:|
| F = 0: no release, completes | 0.95 |
| F = 40: released during the ramp, with the release load within 10% of 31.2 | 0.80 |
| F = 12: completes to t = 4 without a guard stop | 0.55 |
| F = 12: end reaction within 1.0 of 8A_end − 12 | 0.45 |
| F = 24: released within t = 4 | 0.55 |
| F = 24, if released: shape speed at release ≤ 0.5 × plateau-start speed | 0.60 |
| Release-time clock agreement (released arms) | 0.80 |
| Energy gates pass on all paths | 0.70 |

**Main risks:**
- Real elongation under a body-force load may still degrade mesh quality
  before the shape relaxes, at F = 24 in particular.
- In the open phase, the shells may separate quickly, beyond the sampled
  containment checks.
