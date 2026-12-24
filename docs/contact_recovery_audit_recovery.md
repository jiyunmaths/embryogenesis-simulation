# Contact-recovery radius audit correction

The fourteen original integrations are complete. The original audit rejected
one fine-clock tangent baseline because its recorded per-step minimum radius
exceeds the minimum observation radius by 5.154e-9 voxels. That audit compares
different numerical representations. This separately recorded correction does
not change a simulation, its inputs, or a physical acceptance threshold.

## Cause and corrected comparison

The worker initializes its minimum with the effective initial observation, then
updates it from `sim.volumes()`: float32 occupancy arithmetic on visible phase,
summed in float64. Observation radii instead use float64 occupancy on visible
phase plus its precision carry. Promoting the visible field before occupancy is
also different from the native worker calculation.

Reconstruct native radii from every saved post-start checkpoint, with exactly
the worker's dtype and arithmetic order. The accumulated minimum must not exceed
any of those native radii, or its effective initial seed, by more than the
original 1e-12 consistency allowance. Keep all original effective-observation
checks, the four-voxel safety limit, and the per-step extrema limits. The other
extrema comparisons use exactly the original maxima across all observations.
No discrepancy-dependent tolerance is introduced.

Native fields were not saved at every step or every observation. The corrected
consistency comparison covers the available checkpoints; it does not reconstruct
unsaved per-step radii. Effective observations throughout the trajectory and the
worker's accumulated native extrema remain separately required.

## Execution and preservation

An additive adapter loads the pinned reviewer unchanged and replaces only its
radius-extrema comparison. All checkpoint reconstructions, source/output hashes,
paired clocks, full late-window field comparisons, high-core checks, and physical
equilibrium/recovery/energy screens run under the original definitions. The
coordinator must be idle and all fourteen workers complete. The expected original
radius-only audit failure is required before recovery.

The new audit is initially saved outside the production root. It records hashes
of its code, tests and this document, plus all original results and artifacts.
Original artifact bytes and pinned inputs must remain unchanged through the
review. Publishing the new result must preserve the failed `review.json` and
the original `status.json` bytes, and identify the separately corrected audit.
Numerical acceptance cannot turn a failed physical screen into a passed one.

The regression suite reproduces the mixed-representation failure, checks exact
native reconstruction, rejects genuine extrema contradictions and safety-limit
violations, and retains the existing recovery and stationarity tests. This is
postprocessing only; no trajectory is resumed or extended.
