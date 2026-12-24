# Pressure opened a dry seam and the receiving pocket retained water

At the original 0.80% free-swelling setting, the nominal pressure-driven wall model opened a passage between the pre-existing pockets in **both histories**. The fixed walls stayed closed. Water crossed the new slit and the receiving pocket remained larger than its matched fixed-wall control through t=30, after the geometric passage had closed. These outcomes agree at both timesteps.

| History, original confinement | Qualified open interval, model time | Net water through the slit (% dry embryo volume) | Tagged water in receiver at t=30 (% dry volume) | Receiver larger than fixed-wall control at t=30 (% dry volume) |
| --- | --- | ---: | ---: | ---: |
| 1314 | 18.020–18.335 | 0.00135 | 0.00119 | 0.00168 |
| 1315 | 18.160–19.413 | 0.00899 | 0.00530 | 0.01038 |

These are the finer-clock readouts. The qualified aperture includes the minimum width, area, two wet reservoirs and enclosure margin. A smaller remaining passage persisted to t=26.71 in 1314 and t=19.44 in 1315. Tagged water identifies the volume that actually came from the original donor via the new slit. At t=30 the receiver held about 88% and 59% of the water tagged by the respective transfers. The receiver's total volume gain includes subsequent changes in ordinary bath and network exchange.

## How confinement and compliance changed the result

- At original confinement, the nominal wall passed both histories. The stiffer wall passed in 1314, with a much narrower passage lasting 4.91 model units. It did not open in 1315, whose initial pocket footprints were farther apart.
- Applying the stricter 0.50% free-swelling setting to the archived 1314 water amounts added 9 model pressure units at startup. The nominal wall opened strongly and drained the donor rapidly, losing the qualified aperture after 0.035 model time units. The stiffer wall kept its opening for 0.265 and passed the retention criterion. That stiffer tight-confinement setting stayed closed in the 1315 replication.
- Preconditioning the water to 0.50% free swelling throughout the preceding replay removed the pressure jump. In 1314 the starting donor was then about 0.000939% of dry embryo volume, already below the wet cutoff of 0.001%. Local motion let some water pass through a small slit, but it did not yield a qualifying interval with two wet pockets. The initial fluid inventory matters alongside pressure and compliance.
- The brief imposed pulses produced finite transfer at both native pressures, validating the geometric opening control. Their transferred volumes were smaller than under continuing pressure-driven motion.

## Numerical and model scope

The local wall degree of freedom is driven by pressure work on the already-wetted faces, transmitted elastically to the dry seam. At the original confinement, it experienced a positive load at t=18 while the slit area was still zero in both histories. The storage of the emerging neck is debited from both adjacent pockets. The rest of the embryo retains its archived geometry, pump, resource field, and ordinary hydraulic exchange. This is an uncalibrated, reduced local model. It tests a route for connected transfer and retention at the closest pairs.

There were 36 runs, with independently replayed fixed-wall controls matching in all ten comparisons. Opening and pass verdicts agreed across both clocks for every paired condition. The nominal native-pressure net transfer changed by at most 0.15% between the clocks across the two histories. The largest water, solute, or passive-tag balance error was 3.7×10⁻¹⁴ in model units, and the geometric water partition closed within 2.3×10⁻¹⁶. The thin-slit estimates use a prescribed path length of 0.02 embryo radii. The area-averaged gap at peak area can reach about 0.008 radii, so the rate precision across clocks is narrower than the uncertainty in the hydraulic and material assumptions.

[Registered local test](protocol.md) · [Native-pressure replication](native_repeat.md) · [Numerical and conservation checks](verification.json) · [Aperture and retention plot](pressure_opening.png)
