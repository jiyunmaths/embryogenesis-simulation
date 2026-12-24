# Exploratory bonded-doublet pilot with exact time carry

This follow-up is **not blind**: in the previous pilot, both 0.01-cap paths
stopped at time 2.25 after an accepted interval of 5.329e-15, while the
0.02-cap paths reached 20. That stop reflected the prior integration clock's
roundoff remainder, not evidence of contact collapse. The original pilot and
its outputs remain unchanged.

Repeat the same four initial meshes and tension/clock-cap conditions using
`PhysicalClock`, which carries the exact rational sum of accepted floating
intervals. A solver trial is committed only after the clock validates its
actual accepted interval. There is no clock snapping, tiny-step waiver, or
change to the energy, volume or mesh-quality guards. Every committed step is
journaled with its exact physical-time numerator and denominator; a rejected
clock transaction leaves the previous state in place.

The simulation horizon is 40, observations are 0.25 apart, and each path
stops after 10,000 accepted steps or immediately after a recorded accepted
step below 1e-8. At most two single-thread workers run. The append-only
checksummed journal, memory limitations and interruption boundaries are the
same as in the [prior pilot](curved_contact_force_pilot.md). It records initial,
accepted and final/stop states, as well as all attempts. The final NPZ is
written for completed and handled partial paths. Source and input hashes are
checked before and after; the output directory must not already exist.

This is still one exploratory, bonded, fixed-topology doublet. The pilot does
not implement contact creation or detachment, certify intersections, or add
biological validation. The longer horizon and altered clock are prospective
follow-up choices informed by the v1 result, not prespecified blind evidence.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 PYTHONPATH=. \
  python benchmarks/curved_contact_force_clock_pilot.py \
  --output /mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/curved-contact-force-clock-pilot-v2 \
  --workers 2
```
