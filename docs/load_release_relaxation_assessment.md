# Load-and-hold release test: assessment

Claude session, 16 November 2026. This assessment covers the
[registered protocol](load_release_relaxation_protocol.json); the pins are in
the output folder. The model is the 16-sector shared-shape scalar-gap doublet
with the consistent P1 drag, unchanged in every parameter. The integrator is
the projected explicit midpoint with two-update retraction. The load ramps to
a plateau over 1/128 and then holds. Plateaus are F = 0, 12 and 32, with
clocks 1/1024 and 1/2048, run to t = 4 or until a guard stops the path.
Everything is in uncalibrated model units.

## What happened

| Plateau | Ends | Released | Reaction, plateau start → end | Shape speed RMS | Why it stopped |
|---:|---:|---|---|---|---|
| 0 | t = 4 | no | 15.622 → 15.679 | decays to 1.8e-3 | horizon (complete) |
| 12 | t = 2.94 | no | 14.92 → 12.64 | flat at about 0.073 | triangle quality 0.15 |
| 32 | t = 1.28 | no | 13.76 → 12.25 | flat at about 0.20–0.23 | triangle quality 0.15 |

- **Both clocks agree:** stop times are identical to 5e-4, and end reactions
  agree to 5e-4.
- **The numerics are clean:** work–energy residuals shrink 4.01× per halving
  (largest 1.3e-6 against a limit of 1.5e-3), volume error is at most 1.8e-15,
  and KKT error at most 9e-14.
- **Every interval stayed far from release.** The minimum bonded reaction was
  12.2, against a near-release margin of 1.0, so every interval was
  `empirical_positive` (sampled, not certified). The refinement and bisection
  path was never triggered.
- **The runs match Codex's bonded pilot.** At t = 1/16 my 1/2048 path agrees
  with its 1/16384 path to 3e-8 in reaction and 2e-8 in area.

## Why the shape never relaxes: the load law has no resting state

The hypothesis was that once shape velocities decay, the reaction tends to
8A − F, so release should follow for F above 8A ≈ 15.7. That hypothesis
cannot be tested with this load. Neither loaded path relaxes:

- **The flow term stays constant.** Reaction − (8A − F) is about 10.9 for
  F = 12 and about 30 for F = 32, for the whole run. The reaction falls only
  because the contact area shrinks (8A falls from 15.67 to 13.97 at F = 32).
- **The load is held mostly by drag, not by energy.** Energy rises only 0.74
  (F = 12) and 1.06 (F = 32) per unit of the load coordinate q, far below the
  applied force.
- **Most of the motion is vertex sliding.** About 60% of the gain in q comes
  from vertices moving tangentially along the surface (0.24 of 0.40 at
  F = 12, 0.27 of 0.45 at F = 32), with real elongation making up the rest
  (cell z-extent 1.60 → 2.00 and 2.11).
- **Mesh quality falls steadily** from 0.54 to the 0.15 guard.

The cause is the load coordinate itself. q = b:x is the difference between
the mean z of each cell's exclusive vertices, which is a property of the
vertices, not of the surface. Sliding vertices toward the poles raises q
without changing the shape or its energy, so the load can do unlimited work
against drag along that direction. No bonded equilibrium exists for any
F > 0, the 8A − F relation can never apply, and the mesh degrades before any
release. The same load law is used in the deformable loaded-contact, shared-gap
and midpoint studies and in Codex's modest-load pilot and its continuation, so
this limitation applies to all of them.

## Forecast scoring (registered probabilities)

| Item | p | Outcome |
|---|---:|---|
| F = 32 released within t = 4, both clocks | 0.65 | false |
| F = 12 no release through t = 4 | 0.85 | true, but the path stopped at 2.94 without relaxing |
| F = 0 no release | 0.97 | true |
| F = 32 release time in 0.05–2 (if released) | 0.60 | not applicable |
| Speed at release at most half of plateau start (if released) | 0.70 | not applicable |
| F = 12 end reaction within 1.0 of 8A − 12 | 0.50 | false (12.64 against 1.75) |
| Release-time clock agreement (if released) | 0.80 | not applicable |
| F = 0 and F = 12 complete with all gates | 0.70 | false (F = 12 hit the quality guard) |
| F = 32 completes to t = 4 including the open phase | 0.40 | false |
| Energy gates pass on all paths | 0.70 | true |

## What a release test needs

1. **A geometric load.** The load must not depend on how vertices are spread
   over the surface. Examples are the difference in volume centroids
   (∫z dV / V of each cell) or an area-weighted surface traction. Tangential
   sliding then does no work, and a bonded equilibrium can exist.
2. **Its own static checks first.** These are the load gradient and its
   invariance under tangential vertex moves.
3. **Then the same ramp-and-hold design.** The registered forecast would be
   release near F ≈ 8A at rest. The code for the hold, the near-release
   refinement and the open phase is in place: it was exercised at an
   unregistered load of 4000, where it bracketed a release and opened the gap.

## Calibration and numerical limits (unchanged)

- **ℓ and the drag are uncalibrated.** The friction length 0.2, the mobility
  0.05 and the doubled interface/rim drag of the shared-gap model are model
  choices. They set every rate in this study.
- **Equilibrium data cannot identify them.** The assessed local equilibrium
  data (angles, tension contrasts, rupture endpoints) constrain stationary
  balances only, because drag changes rates, not equilibria. Estimating
  rate-dependent drag needs contact-radius (and shape) time courses under a
  known applied load and release, with one protocol held out for prediction
  (see `docs/contact_rate_calibration_limits.md`).
- **The geometry checks are sampled.** Intersection and separation checks were
  run every 128 steps and at events, not continuously.
- **There is no independent audit yet.**

The outputs are in
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/load-release-relaxation-v1/`.
