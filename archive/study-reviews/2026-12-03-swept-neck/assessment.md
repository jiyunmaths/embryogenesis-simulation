# What happens to the last wet opening after unloading?

**Exact accounting for the water swept by both moving walls resolved the chamber budget. The flow measured inside the narrowing slit still depends on where it is measured.** All four calculations reached 16 synthetic seconds. No calculation produced a complete hydraulic seal. Refinement left one wet transverse sample at each end and made the aperture smaller. The physical fate of the last opening remains unresolved.

![End aperture, pressure-driven port flow and the error at independently measured interior sections](flow_and_aperture.png)

One synthetic three-cell junction supplied every starting state. The numerical comparisons below do not represent independent embryos. The right panel shows the largest relative discrepancy among the independently sampled planes. Very small late end flows magnify relative differences. Absolute rates and the absolute tolerance are reported alongside them.

## Did the volume and flow measurements agree?

- **Chambers.** All four runs met the original independent chamber tolerance at every step. The largest difference between the end-port and middle-section inventory calculations was 4.8e-11 µm³. The allowed difference was 0.002 µm³ throughout this study. The maximum relative total-water residual was 7.9e-12. On the finest grid, interpolation changed the initial total volume by -2e-06 µm³. The initial chamber volumes themselves were held fixed.
- **Mesh sections.** Measured flux and the exact volume change of each intervening slab agreed. The largest cumulative mismatch anywhere across all four runs was 9.5e-11 µm³. This verifies the implementation of a balance required by the new pressure constraints.
- **Independent halfway sections.** The same measurements between mesh planes missed the 2% cumulative-volume criterion in every run. On the finest mesh the worst discrepancy was 0.00312 µm³ (3.12% of the audit scale) at x = -0.583 µm, t = 7.700 s. No rates were reconstructed by assuming those planes conserve water.

For the stationary 1 Pa probe there is no storage change. At 7.6 s every run agreed across sections within 5%. By 8 s every run failed at least one independent halfway section. On the finest mesh, the worst discrepancy was near an end. This means that the end-port response to a fixed pressure can be measured on a given mesh, while the same solution still gives inconsistent local velocities in the residual slit.

## Did the last opening close by 16 s?

| End subdivision and timestep | Wet samples at L / R | End areas L / R (µm²) | End rate under 1 Pa (µm³/s) | Largest halfway error (µm³/s) |
|---|---:|---:|---:|---:|
| Original, 0.025 s | 1 / 1 | 4.68e-05 / 4.5e-05 | 1.78e-10 | 8.7e-10 |
| ×2, 0.025 s | 1 / 1 | 7.43e-06 / 7.13e-06 | 5.76e-12 | 3.5e-11 |
| ×3, 0.025 s | 1 / 1 | 2.57e-06 / 2.47e-06 | 8.3e-13 | 5.67e-12 |
| ×2, 0.0125 s | 1 / 1 | 7.45e-06 / 7.15e-06 | 5.78e-12 | 3.55e-11 |

The finest calculation retained a face-connected wet path. The largest remaining end gaps were 0.00011 and 0.000108 µm. Going from ×2 to ×3 end refinement reduced endpoint conductance by a factor of 6.94. Halving the timestep on the ×2 mesh changed endpoint conductance by only 0.36%. The port areas missed the 5% spatial convergence criterion. The finest end rate, 8.3 × 10⁻¹³ µm³/s, fell below the registered 10⁻¹² µm³/s numerical floor, while the largest independent halfway discrepancy was 5.67 × 10⁻¹² µm³/s. No dry triangle of positive area formed on any mesh, neither chamber emptied and the exterior seal was intact. The simulated route remained connected, but a single remaining sample cannot resolve a physical slit width or a closure time.

## What the extra pressure test tells us

On the **same finest geometry** at t = 16 s we also constrained the halfway measurements and independently probed both quarter planes of every slab. The end rate changed by 0.0001011%. The greatest departure at a quarter plane was 1487.4% of the end rate. Its absolute value was 1.24e-11 µm³/s (absolute floor 10⁻¹²). At 7.6 s the largest quarter-plane departure had been only 0.72%. Adding another constrained section can leave the port estimate nearly unchanged while moving the local discrepancy to an unconstrained plane. The separate manufactured transverse plug produced no path and only roundoff flow. [Frozen diagnostic](frozen_protocol.md) · [Rates on every quarter plane](frozen_checks.json)

**Next test.** On the archived nearly closed shape, compare a locally conservative 3D flow discretization against a narrowing channel with a known solution and a true plug. Require agreement on unfitted sections as well as the end rate. Then adapt the mesh to the moving contact line until several transverse samples span the last opening and its area converges, or until a resolved dry barrier appears. Keep quantitative biological drainage and the multicell transfer gated.

[Registered protocol](protocol.md) · [Equations and reproduction](method.md) · [All sections and numerical gates](verification.json)
