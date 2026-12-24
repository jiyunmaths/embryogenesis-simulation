# Rim force balance: the remaining four-cell failures are measurement artifacts

Run 14 November 2026 by a Claude session at the user's request, from the
[registered protocol](rim_force_balance_protocol.json) (SHA-256
`1073de61…7578a`) and [method](rim_force_balance.md). It took 10.5 s on one CPU.
No physical step, mesh map or trajectory was added.

## Result

Outcome **`rim_failure_is_estimator_bias`**, settling
**`reparameterization_drift`**. All validity checks and all three decision
rules pass:

- **D1, the paths reached discrete equilibrium at the rims.** The actual
  constrained rim force is at most 0.0020, against a limit of 0.01.
- **D2, the rim geometry converges to Young balance.** The quadratic-fit rim
  residual is within the original limits and falls with mesh refinement.
- **D3, late motion is mesh sliding.** With the reparameterization part
  removed, speed is 4–6e-6 L, against a limit of 1e-4 L.

So the two gates the free four-cell panel still failed (raw facet rim force
and late full speed) measured the mesh, not the mechanics. **The old panels
stay failed.** This result only justifies a new panel gated on the corrected
observables.

## Numbers

Base and refined clocks agree to four digits in every value, so the table
shows one row per mesh.

| Mesh | Raw facet rim (limit) | Quadratic rim | Exact-geometry quadratic | Discrete rim force | Full late speed / L | Remaining speed / L | Tangential share of squared speed |
|---|---:|---:|---:|---:|---:|---:|---:|
| 6 | 0.518 (0.40) | **0.300** | 0.229 | 9.0e-4 | 6.0e-5 | 4.0e-6 | 99.50% |
| 9 | 0.339 (0.25) | **0.079** | 0.046 | 2.0e-3 | 2.4e-4 | 5.9e-6 | 99.94% |
| 12 | 0.238 (0.18) | **0.031** | 0.022 | 1.8e-3 | 3.8e-4 | 4.8e-6 | 99.98% |

- **Quadratic residual on the refined clock:** 0.300, 0.079, 0.031, with
  order 3.2 from mesh 9 to 12. It sits 1.3–1.7 times above the
  exact-geometry control, which converges at order 2.2.
- **Raw facet readout on exact geometry:** 0.311, 0.163, 0.108. It converges
  at order 1.3 even where the continuum balance is exactly zero.
- **Reproduction:** the parent's archived late speed and raw facet values are
  reproduced to at most 8e-14 relative.
- **Where the late force sits:** on free-surface interiors (5e-3 per unit
  area on mesh 12) and along the rims. Interface interiors, triple lines and
  the central junction are 100–1000 times smaller. The free-surface force
  decays slowly over 170–180, consistent with tangential mesh drift.
- **Exact geometry is not a discrete equilibrium.** Its discrete rim force is
  0.039, 0.018 and 0.011, larger than at the relaxed states. Relaxation tilts
  the rim triangles, which is why the raw readout grows from about 0.11–0.31
  on exact meshes to 0.24–0.52 after relaxation.

## Forecast check

| Forecast | Observed | Met |
|---|---|---|
| Validity passes | Passes | yes |
| Discrete rim force ≤ 0.002 | 0.00201 at mesh 9 | **no**, by 0.5% (D1 itself passes) |
| Quadratic, mesh 6: 0.15–0.35 | 0.300 | yes |
| Quadratic, mesh 9: 0.06–0.20 | 0.079 | yes |
| Quadratic, mesh 12: 0.04–0.15 | 0.031 | **no**, lower |
| D2, 50% | Passes | — |
| D3, remaining speed ≤ 2e-5 L | ≤ 5.9e-6 | yes |
| Outcome probabilities | Estimator bias (forecast 50%) | — |

## Limits

- **The two clocks add no independent check.** They relax to the same
  states, so the evidence is three meshes of one deterministic preparation.
- **The order of 3.2 from mesh 9 to 12 is above the control's 2.2.** Mesh 9
  is probably not yet in the asymptotic range, so the true order is not well
  determined from three meshes.
- **The quadratic estimator was designed after the raw readout had failed.**
  It was registered and validated on exact geometry before any study value
  was computed, but the choice of observable was not blind to the earlier
  failure.
- **One gate is not addressed:** the fitted Young-angle trend gate (excess
  1.1e-4 over a 1e-4 allowance) stays failed.
- **Equilibrium is shown only in the sampled late window.** This does not
  establish continuous collision safety, contact rearrangement, division or
  any developmental claim.

## Next step and a caution about it

The registered next step is a full panel gated on the quadratic rim residual
and on remaining speed, at unchanged thresholds. **Rerunning the same
preparation would reproduce these same deterministic paths**, so it would
only apply the new gates to trajectories already seen. A meaningful
prospective test needs an unseen preparation, for example a different initial
distortion or unequal cell volumes. Its protocol must also settle the
fitted-angle trend gate before running. That design is not registered here.

## Artifacts

- Output:
  `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/rim-force-balance-v1`
  (`result.json`, `receipt.json`, `registration.json`, `source/`).
- Result SHA-256:
  `7a994ef3d756d1f11c801aa4e5302ac030d6954a244edb0d3a76c40440502cfc`.
