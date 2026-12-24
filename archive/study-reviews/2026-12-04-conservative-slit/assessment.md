# Does the last slit at t=16 carry a reproducible flow?

**The locally conservative solver makes independent interior sections agree. It does not settle whether the walls physically seal.** Refinement of the fluid on the same saved walls raised the computed end flow. Refinement that let the contact line move during unloading reduced the end area and the flow. These two tests address different uncertainties.

![Agreement of the two solvers at the same interior cuts, fixed-wall conductance refinement, and independently evolved end apertures](sections_and_slit.png)

## Independent interior measurements

On the original t=16 threefold end-refined geometry, the new 3D velocity field gave **3e-13 µm³/s** under a 1 Pa pressure difference. Across 48 independent planes, the largest difference from the mean port rate was 2.47e-18 µm³/s (0.000823%). No pressure or flux constraints were placed at the measurement planes. At the exact same 16 halfway cuts used previously, the largest discrepancy fell from **682.7% to 0.000817%**. The frozen geometry, head and viscosity were unchanged. Each relative error uses its own solver's mean end rate.

The fine straight and narrow elliptical ducts were within 1.67% and 1.50% of their analytical flow rates. The prescribed solution on the taper improved from 5.44% error to 2.73% with refinement. Reversing the open-duct pressure reversed the rate and zero pressure gave zero flow. The full plug had two disconnected bodies and only roundoff flow. The bypass stayed connected. These controls check the method in geometries where the answer is known. They supply no calibration of a biological closure threshold.

## Refining the fluid while keeping the saved wall fixed

| Local bisections | Tetrahedra | End rate under 1 Pa (µm³/s) | Change from previous |
|---:|---:|---:|---:|
| 0 | 16,776 | 3.004e-13 | — |
| 1 | 17,150 | 4.623e-13 | +53.9% |
| 2 | 18,358 | 5.348e-13 | +15.7% |
| 3 | 22,988 | 6.955e-13 | +30.0% |
| 4 | 40,974 | 1.008e-12 | +44.9% |

The two port areas stayed at 2.573e-06 and 2.469e-06 µm². Total fluid volume was unchanged to numerical precision. All five meshes preserved the same connected polyhedron. The last two rate increments missed the 5% fixed-shape target. The last estimate lies just above the inherited numerical reporting floor of 10⁻¹² µm³/s. The first lies below it. Crossing that floor during remeshing does not show an opening or a closure.

## Refining the contact line while the walls can move

The two new grids began wet at t=7 and ran through t=16 using the previous moving-wall equations. Their newly inserted wall vertices were free to touch. Each resulting endpoint was probed with the new stationary solver. The refinement factor below is the subdivision at the two port edges relative to the original grid. The first three shapes are saved endpoints, and the last two were evolved for this test.

| End refinement | Independently wet samples L / R | End areas L / R (µm²) | Conservative end rate under 1 Pa (µm³/s) |
|---:|---:|---:|---:|
| ×1 | 1 / 1 | 4.68e-05 / 4.5e-05 | 6.18e-11 |
| ×2 | 1 / 1 | 7.43e-06 / 7.13e-06 | 2.07e-12 |
| ×3 | 1 / 1 | 2.57e-06 / 2.47e-06 | 3e-13 |
| ×6 | 1 / 1 | 4.29e-07 / 4.12e-07 | 1.16e-14 |
| ×9 | 1 / 1 | 1.52e-07 / 1.46e-07 | 1.76e-15 |

At ×9, each port still had one independently wet transverse sample. On going from ×6 to ×9, the left and right end areas fell by 64.7% and 64.7%, and the end rate fell by a factor of 6.62. Neither the three-sample requirement nor the 5% convergence requirement was met. No transverse dry barrier appeared. A progressively smaller slit is compatible with closure in a refinement limit, but it establishes neither that limit nor a finite closure time.

The chamber-volume checks of the two new moving runs remained below 2.4e-11 µm³. Their inherited moving-flow solver still missed its independent halfway-cut volume tolerance (maximum 3.15% against 2%). The new stationary flow solver never supplied traction during these trajectories. These are numerical results in one synthetic three-cell junction. Measurements of contact-line motion, a wetting law or a molecular-scale cutoff were not supplied.

**Next decision.** Local conservation has passed its test on fixed walls. Before treating an end rate as physical, resolve the concentrated pressure drop on the unchanged endpoint with refinement directed along the slit. Then couple the qualified fluid traction to contact-line motion and test a stated, independently bounded wetting or closure law. Further interpolation of an already frozen slit cannot establish an actual seal.

[Registered protocol](protocol.md) · [Methods and reproduction](method.md) · [Numerical results](verification.json) · [Matched halfway planes](matched_half.json)
