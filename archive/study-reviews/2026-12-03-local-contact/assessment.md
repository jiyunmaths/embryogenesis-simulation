# Does local wall contact stop water passing between the pockets?

A wall touching at one end of the synthetic three-cell junction can leave a conducting route around it. Contact at individual mesh vertices, a continuous dry surface patch, hydraulic disconnection and loss of the outer tissue seal are four distinct observations. The first occurred during release. None of the four full trajectories produced the other three by second 16. Late quantitative through-flow remains unresolved.

![Initial local wall contact as the smallest wet section contracts, conductance under a fixed test pressure, and the separate chamber-volume check](unloading.png)

The dots mark first contact on each mesh. The two horizontal lines in the conductance panel mark 0.1% and 0.01% of each run's starting conductance. In the right panel the 2% line is the original independent chamber-volume tolerance. All times are synthetic. The meshes are repeated calculations on one fixture.

## What happened during unloading?

The four calculations resumed from the saved end of loading at 7 s. Before any new contact, reconstructed chamber volumes, cumulative transfer and all three fluxes agreed with the original wet-mesh traces within 1.3 × 10⁻¹³ in their respective units. Once two walls met, the new solver allowed the opposed vertices to coincide while fluid continued to move elsewhere. The comparison uses the same finite chambers, smooth exterior support and viscosity as the [previous pressure and support controls](../2026-12-03-pressure-wall/assessment.md).

| Original run | First contact bracket (s) | Conductance at 7.5 s (% of initial) | First sample below 0.1% / 0.01% (s) | Largest chamber discrepancy (µm³) |
|---|---:|---:|---:|---:|
| Coarse, 0.025 s | 7.700–7.725 | 2.94 | 7.90 / 8.25 | 0.01231 |
| Middle, 0.025 s | 7.475–7.500 | 2.95 | 7.80 / 7.90 | 0.01336 |
| Fine, 0.025 s | 7.425–7.450 | 3.01 | 7.80 / 7.90 | 0.01352 |
| Middle, 0.0125 s | 7.4875–7.5000 | 3.13 | 7.80 / 8.00 | 0.00717 |

Each reported flow threshold was confirmed on the following probe. At 7.5 s the original fine mesh had one dry vertex, a narrowest wet section of 0.143 µm² and a middle section of 0.650 µm². The stationary 1 Pa test carried 0.0231 µm³/s between the chambers. During actual wall motion water was also being expelled from the shrinking neck. Its integrated middle-section flow was 0.0900 µm³ toward the left chamber since release. These two observations answer different questions.

Contact remained confined to the end sections. At 16 s the fine mesh had 44 newly dry vertices, 22 at each end. A single wet transverse sample still contributed to each end aperture. The middle section remained 0.454 µm², while the narrowest section was only 0.0000443 µm². None of the four meshes lost the exterior seal or ran out of water. None produced a dry wall triangle of positive area. **The forecast of a finite dry patch at 7.5 s was not supported.** No material tensile reaction was needed to hold already dry vertices. The test imposes sticking once a vertex touches and does not establish a rewetting law.

The fully open manufactured geometry reproduced the original fixed-wall 3D solver. A marginal contact, a dry patch, and a side passage around a partial blockage all retained positive through-flow. A complete transverse plug split the fluid into two bodies and both end rates were below 7 × 10⁻¹⁸ µm³/s under 1 Pa. That control shows the topology and probe can register an actual disconnection.

## Why the original water audit failed

The relative total water error stayed below 1.5 × 10⁻¹⁶, changing the mesh preserved volume to within 4.5 × 10⁻¹⁶ µm³, viscous dissipation stayed positive, and the virtual-work residual stayed below 1.7 × 10⁻¹². These checks can all pass while the two chambers exchange the wrong amount. Independently integrating the left and right port velocities gave discrepancies of 7.17–13.52% of the audit scale over the four runs. The allowed discrepancy here was 0.002 µm³ per chamber. The discrepancy appeared before the first dry vertex. The original spatial comparison passed the registered quantitative checks at 7.5 s. Halving the clock missed the conductance tolerance at 7.5 and 7.6 s.

A diagnostic repeated the three refined calculations to 7.5 s. On the fine mesh the combined signed chamber error was 0.0241000 µm³. Independently measuring the swept volume missed by an initial-rate update gave the same number within 2 × 10⁻¹³ µm³. After accounting for that term, the two chamber errors were +0.0001573 and −0.0001573 µm³. On the middle mesh they were about ±0.00103 µm³ on both clocks. Thus most of the error arose from simultaneous changes in width and height over a finite step. The smaller equal-and-opposite discrepancy remains in how the middle-section flux partitions water between the sides. This decomposition leaves the original scores unchanged.

[Registered protocol](protocol.md) · [Method, array columns and reproduction](method.md) · [Full numerical checks](verification.json)

## Shorter release steps on the same starting geometry

The [short clock diagnostic](short_clock.md) held the 0.025 s middle-mesh *starting state* exactly fixed. Release steps of 0.00625, 0.003125 and 0.0015625 s gave maximum chamber discrepancies of 3.95%, 2.49% and **1.77%** of the audit scale through 7.5 s. Only the last passed at every step. All three left a small positive gap at 7.5 s. The estimated stationary conductances were respectively 3.22%, 3.27% and 3.29% of the starting value. This changes the classification of contact at exactly 7.5 s on this mesh, even though a pressure difference drives comparable flow. [All three results](short_comparison.json)

There is a second limit that halving the clock cannot remove. With walls held fixed and no sources, flux should be identical at every axial section. The two end ports agreed to roundoff, but at 7.6 s the middle-section velocity integral on the original fine mesh exceeded the end rate by 25.8%. On the original middle mesh it was 31.7% lower. At 7.8 s it even had the opposite sign on that mesh. The registered conductance is the port response. Interior rates near occlusion need a locally conservative flow discretization or an independently verified flux reconstruction before they are used as a quantitative drainage law.

## The matched check at 7.6 s

The added [7.6 s comparison](near_contact.md) was registered after the short middle run had changed the classification at 7.5 s. Each spatial mesh used its own original loaded state. The table retains both observation times.

| Mesh and release step | First contact (s) | Dry interior sites at 7.5 / 7.6 s | Conductance at 7.5 / 7.6 s (% of initial) | Worst chamber discrepancy through 7.6 s (% of audit scale) |
|---|---:|---:|---:|---:|
| middle, 0.0015625 s | 7.507812–7.509375 | 0 / 1 | 3.289 / 1.409 | 1.981 |
| fine, 0.003125 s | 7.462500–7.465625 | 1 / 2 | 3.334 / 1.410 | 1.788 |
| fine, 0.0015625 s | 7.467187–7.468750 | 1 / 2 | 3.358 / 1.424 | 1.103 |

At 7.6 s each run showed local contact and positive end-to-end flow. None showed a dry triangle. 3/3 met the chamber audit at every step. The two-mesh and two-clock checks at that time passed all registered quantitative tolerances. At exactly 7.5 s the two spatial meshes disagreed on whether first contact had occurred. The evidence supports contact coexisting with an open route during unloading. The precision of the first-contact time is limited by the spatial mesh.

**Next test.** Advance the fluid using the actual volume swept by the moving walls and check conservation independently at each section of the neck. Refine the last open aperture at each end before assigning a late drainage rate or calling the channel closed. Hold the competing-pocket and 64-cell studies until those checks pass. This fixture supplies no experimental estimate of junction wetting, adhesion or reopening.

[Matched short runs](near_comparison.json) · [Spatial and clock comparisons](near_refinement.json) · [Water-error decomposition](budget_diagnostic.json)
