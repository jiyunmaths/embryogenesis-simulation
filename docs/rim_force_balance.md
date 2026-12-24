# Rim force balance in the free four-cell panel: registered method

Registered 14 November 2026 by a Claude session at the user's request, before
any outcome was computed. **Not yet run.**
[Frozen protocol](rim_force_balance_protocol.json), SHA-256
`1073de612104bfc2e5f8a7d47d927c88eb7fb41748da11b7bedd182439d7578a`.

## Question

The free curved four-cell panel (`free-four-cell-full-clock-refinement-v1`)
still fails two gates:

- **Raw facet rim force:** 0.518, 0.339 and 0.238 on meshes 6, 9 and 12,
  against limits of 0.40, 0.25 and 0.18.
- **Late full speed:** 2.4e-4 and 3.8e-4 L on meshes 9 and 12, against a
  limit of 1e-4.

Are these real force imbalances, or artifacts of how the two quantities are
measured?

## Why the observables are suspect

- **The raw facet readout uses one triangle per patch.** Its conormal is the
  in-plane direction of the single triangle beside the rim edge, so it tilts
  from the true surface tangent by about half the triangle's height over the
  curvature radius. On meshes built from exact spheres and planes, where the
  continuum balance is exactly zero, the readout gives 0.311, 0.163, 0.108,
  0.064 and 0.045 on meshes 6, 9, 12, 18 and 24: roughly first order in mesh
  spacing.
- **Late speed is almost all tangential.** The earlier contact-area
  diagnostic found 99.5–99.98% of late squared speed tangential. Tangential
  vertex motion moves the mesh along the surface without changing its shape.

## Observables

All are computed from saved vertices. The code rebuilds topology and forces
independently of the mechanics modules.

| Observable | Definition |
|---|---|
| One-facet rim residual | The parent readout, reproduced exactly |
| Quadratic rim residual | Each single-triangle conormal replaced by the conormal of a quadratic height field fitted to the patch within two rings of the edge |
| Discrete rim force | The actual constrained force at each rim vertex (area gradient minus volume-pressure terms, using the mechanics' multipliers), divided by the vertex's rim length share |
| Remaining speed | Velocity with the reparameterization part removed: the tangent-plane part at patch interiors and the along-curve part at rims and triple lines; junctions kept whole |

On the exact control meshes the quadratic residual falls at order 2.18
between meshes 12 and 24, against 1.28 for the one-facet residual. These were
measured while developing the method, before any study output existed.

## Decisions

| Rule | Passes when |
|---|---|
| D1, discrete equilibrium | Discrete rim force ≤ 0.01 on all six paths at 170, 175 and 180 |
| D2, rim geometry converges | Quadratic residual within the original limits (0.40, 0.25, 0.18) on all paths; decreasing from mesh 6 to 9 to 12 on the refined clock; order from 9 to 12 at least 1 |
| D3, settling is drift | Remaining speed ≤ 1e-4 L at all 41 late snapshots of all paths |

The run is invalid unless the parent's archived late speed and final raw
facet values are reproduced to 1e-10 relative and the control orders hold.

| Outcome | Next registered step |
|---|---|
| D1 and D2 | A fresh full panel gated on the quadratic residual (and on remaining speed, if D3), at unchanged thresholds |
| D1 without D2 | A rim discretization repair, tested against the unchanged physical gates |
| Not D1 | Diagnose the step and projection near the rims |

**No result here qualifies the existing panels**, which stay failed. The
fitted Young-angle trend failure is out of scope.

## Forecast

Written before any study value was computed:

- **D1 passes.** Discrete rim force stays at or below 0.002 (90%).
- **Quadratic residual, refined clock:** 0.15–0.35 on mesh 6, 0.06–0.20 on
  mesh 9 and 0.04–0.15 on mesh 12. D2 passes with probability 50%.
- **D3 passes.** Remaining speed stays at or below 2e-5 L (95%); this is
  largely known from the contact-area diagnostic.
- **Outcomes:** estimator bias 50%, equilibrated but biased rim geometry 45%,
  rim force imbalance 5%.

## Running

```bash
OMP_NUM_THREADS=1 PYTHONPATH=. nice -n 19 python -m benchmarks.rim_force_balance --protocol docs/rim_force_balance_protocol.json --output /mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/rim-force-balance-v1
```

The run uses one CPU and should take under a minute. Sources are pinned by
hash in the protocol: `embryo/rim_force_balance.py`,
`benchmarks/rim_force_balance.py`, `tests/test_rim_force_balance.py` (9 tests)
and the two vertex modules it reads.
