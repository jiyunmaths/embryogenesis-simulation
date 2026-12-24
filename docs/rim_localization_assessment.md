# Saved-frame localization of the moving-cap mesh sensitivity

The 12-path saved-frame diagnostic localizes the measured contact-area response to the rim and identifies large, opposing surface-gradient terms in its instantaneous rate. **The rim localization is largely imposed by the planar interface and the choice of observable:** the gradient of the area of a flat triangulated disk vanishes at its interior vertices. It is not evidence that modifying the rim alone will remove the mesh sensitivity. The mathematical force split is a diagnostic, not a force-removal experiment, and the moving mechanics remain unqualified for coupling to chemistry.

## What was tested

The [registered protocol](rim_localization_protocol.md) reuses every saved accepted state for the audited `dt=1/1024` control, volume-preserving shape change, uniform volume change and combined change at 16, 32 and 64 sectors. No new mechanics was run. The n=64 control and volume paths had shared accepted clocks in the earlier two-requested-timestep study, so these data do not add an independent timestep-refinement result. All comparisons use the same absolute physical time; the volume change also changes the length scale.

For each frame the analysis reconstructs all three patch energy gradients, two volume gradients and their global pressure multipliers, friction weights, constrained force, velocity and interface-area gradient. Node-wise arrays are saved. Material bands use distance from the **undeformed** rim at each resolution, with node identities held fixed for matched conditions; current-distance bands are supplementary. Boundaries are at 0.08 and 0.16 model length units. The 16-sector middle band has no nodes; the band-associated physical area and node count differ across meshes. At 64 sectors, 12 nodes lie within 0.005 of each boundary. The undeformed polygon rim differs from the analytic circle by a maximum chord sagitta of approximately 0.01537, 0.00385 and 0.000964 at the three resolutions; the transformed-condition values are saved too. Consequently, these bands do not establish pointwise spatial convergence.

| Sectors | Shape effect on fractional area | Integrated rate contrast | Control near-band node count | Control near-band physical area |
|---:|---:|---:|---:|---:|
| 16 | −8.5498e−5 | −8.5457e−5 | 16 | 2.1506 |
| 32 | −1.7564e−4 | −1.7540e−4 | 32 | 1.0887 |
| 64 | −3.4143e−4 | −3.3988e−4 | 228 | 1.4472 |

The volume-only effects remain below the previous study's `1e−6` response floor, so they are unresolved by that screen. The shape contrast in the integrated rate lies effectively entirely in the near material band in all three cases; the same is true for the volume and combined contrasts. This does **not** imply that the globally coupled forces away from the rim are irrelevant. In the control and shape runs, the largest interior interface-area-gradient magnitude divided by the largest rim value is at most `5.74e−15` at the initial and final frames; the maximal final interface z-range is `2.41e−16`. The nearly planar interface geometry makes area locally a boundary observable. Pressure coefficients themselves depend on the global surface.

The raw initial near-band area-rate sums divided by the corresponding physical area are, for control versus shape, respectively: `0.000391` versus `−0.004747` (16), `0.000467` versus `−0.020576` (32), and `0.000196` versus `−0.031208` (64). These area averages depend on the lumping and band sampling above. Each rate is normalized by its own initial contact area, then divided by the band's physical surface area; these are not physical stresses.

## Instantaneous force–mobility decomposition

For the initial matched shape/control pairs, let `H` be each interface-area gradient divided by that path's own initial interface area. The exact midpoint identities separate `Δ(H·v)` into `ΔH·mean(v)` and `mean(H)·Δv`, and split `Δv` into patch-gradient, pressure and inverse-friction changes. The total shape/control initial rate is `−0.010981`, `−0.022698` and `−0.045145` for 16, 32 and 64 sectors respectively. About **99.2–99.3%** of each signed rate contrast is in the velocity-change term; the remainder is due to the change in `H`.

| Sectors | Two free-surface gradient terms / total | Interface-gradient term / total | Pressure-coefficient term / total | Pressure-geometry term / total | Inverse-friction-change term / total |
|---:|---:|---:|---:|---:|---:|
| 16 | +1.676 | −0.520 | +0.063 | −0.228 | +0.0023 |
| 32 | +1.566 | −0.506 | +0.031 | −0.103 | +0.0040 |
| 64 | +1.530 | −0.509 | +0.0155 | −0.0497 | +0.0049 |

The fractions are signed and need not sum to one because they cover only the velocity-change part; large terms cancel. In this algebraic decomposition, the changes in surface gradients dominate the changed rate, and changing inverse friction between these two initial conditions contributes less than 0.5% of the total. This **does not mean friction is unimportant across mesh sizes**: the force terms are themselves multiplied by the mean inverse friction and the meshes sample different geometries. Nor does it establish what would happen if any one tension or force were independently changed. Later frame splits are stored alongside initial splits; the same analysis cannot be used as a causal intervention.

An exploratory inspection found mean rim-node speeds in the shape runs of `0.00603`, `0.00896`, `0.01768`, compared with `0.00446`, `0.00198`, `0.000922` in the controls, at the three resolutions. These numbers motivate a fixed-surface force/metric refinement study but are neither a convergence rate nor a biology claim. Normal/tangential motion statistics are descriptive because a unique free-surface normal does not exist at the shared rim: the declared scale-relative normal criterion excludes roughly 5.6–8.2% of physical area in the shown control and shape starts and ends.

## Numerical checks and limits

All 12 reconstructed paths pass source hashes, upstream audited-path gates, the current physics hash, finite arrays, force/velocity identities, finite differences, and trapezoidal area-rate checks; all nine paired area-change checks pass. Maximum finite-difference scaled error is `3.18e−10`, maximum force/velocity identity residual `3.91e−14`, and maximum midpoint-identity residual `1.06e−16`. The largest paired quadrature discrepancy is `1.56e−6` for the 64-sector shape effect, within its predeclared 2% tolerance. Trapezoidal agreement is a reconstruction check, **not** evidence of timestep convergence. The old path audit covers sampled accepted frames, not collisions between them.

The saved arrays and result are in `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/rim-localization-v1/`; the result SHA-256 is `ed9231412ec695bd0d387f05de7ce9fdca6ed548f2c71606d98935f83b75d54a`. The [runner](../benchmarks/rim_localization.py) and focused tests preserve the registered calculation. An [independent saved-array audit](../archive/study-reviews/2026-11-15-smooth-young/rim-localization-independent-audit-v2-20261115.json) reconstructed all 12 paths and all nine paired decompositions: maximum reconstructed-field difference was `7.98e−14`, and maximum midpoint-split discrepancy was `3.24e−15`. The v2 audit also independently checks initial finite differences. Its scan across all control/shape saved frames also found maximum interior interface-area-gradient norm `2.31e−16`, while maximum rim-node norms were at least `0.039`, `0.078`, and `0.156` at 64, 32, and 16 sectors respectively. The audit confirms the planar-observable limitation as well as the recorded arithmetic.

The next targeted mechanics question is whether the amplified rim velocity persists when the *same geometrical surface* is represented with nested meshes, and how it changes under a physically justified regularization or friction law. Such a test must distinguish geometric sampling from newly available degrees of freedom and must not tune an acceptance threshold to obtain a passing result.
