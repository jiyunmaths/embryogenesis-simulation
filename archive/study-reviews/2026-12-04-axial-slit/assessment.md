# Does the flow through the fixed t=16 slit pass the two-refinement test?

**Yes.** The first consecutive passing changes were +3.96% and +2.56%. The latter gave 1.2239e-12 µm³/s under 1 Pa.

The wider refinement covered at least 85% of the marking weight in each half and changed the flow by a further +4.94%, giving **1.2843e-12 µm³/s**. It passed the same 5% comparison.

![Pressure variation near the two ends, port flow and percentage change with refinement](pressure_and_flow.png)

## What changed with refinement

| Axial level | Tetrahedra | Mixed unknowns | Flow under 1 Pa (µm³/s) | Change |
|---:|---:|---:|---:|---:|
| 0 | 40,974 | 299,532 | 1.00798e-12 | — |
| 1 | 47,296 | 343,786 | 1.09261e-12 | +8.396% |
| 2 | 60,751 | 437,971 | 1.14786e-12 | +5.056% |
| 3 | 89,455 | 638,899 | 1.19335e-12 | +3.963% |
| 4 | 128,790 | 914,244 | 1.22390e-12 | +2.561% |
| 5 (broader) | 303,823 | 2,139,475 | 1.28431e-12 | +4.935% |

The denominator is the preceding mesh’s flow. The second update narrowly missed 5% and was counted as a failure. Every update split selected elements along their axial span. Both port areas stayed at 2.572891e-06 and 2.469011e-06 µm². The total wet volume stayed at 0.738363842 µm³. The independently reconstructed mesh remained a single face-connected region with positive oriented element volumes and unchanged exterior area.

The verifier integrated the saved velocity on both ends and 48 interior planes on every mesh. The worst disagreement across all levels was 4.24e-05% of the net flow. On the broadest mesh it was 4.75e-06%. Viscous work agreed with the work from the imposed pressure difference to within 2.99e-05% on every mesh.

## Where the pressure falls

The flow-weighted pressure near the two ports approached the same interior value from opposite directions. At sections just 0.03531 µm in from each end of the 2 µm slit, the remaining difference was 0.000596 Pa. The area-weighted difference there was 4.57e-07 Pa. Both measures place the pressure variation near the two narrow ends. Since the boundary conditions prescribe normal traction, the pointwise or mean port pressure need not equal the applied reservoir value.

The fine mesh still has individual discontinuous pressure values ranging from -80.9 to 70.6 Pa. We have checked the integrated flow. We have no comparable convergence result for those pointwise pressures or local wall tractions. Two small successive changes are an operational mesh test and do not bound the error against the continuum solution.

## What this says about closure

All meshes subdivide the same saved wet polyhedron. Its small finite port areas are inherited. This test gives a rate for that geometry only. Whether the contact line closes during unloading still requires independently refined moving walls and a stated wetting or closure law. The near-wall traction also needs a separate comparison before it can drive contact-line motion.

## Resource and reproduction record

The regular two-change test finished within the original 130,000-tetrahedron ceiling. The memory forecast for the broader mesh exceeded the registered 34 GiB ceiling. Storing the factors on disk reproduced the known level-3 flow with a relative difference of 1.6e-11. The same assembled equations and the full 85% mesh were then solved using 7.34 GiB peak resident memory and 26.98 GiB of temporary factors on the data drive.

[Registered test](protocol.md) · [Conditional resource extension](extension.md) · [Matched storage control](storage_control.md) · [Methods and reproduction](method.md) · [Independent flow checks](verification.json) · [Pressure measurements](pressure_audit.json)
