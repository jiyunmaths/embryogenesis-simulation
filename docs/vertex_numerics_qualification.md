# Clock and collision component qualification

The [registered component test](vertex_numerics_qualification_protocol.json)
addresses two numerical problems found in the complete four-cell recovery
panel. It does not test new biological hypotheses or relax the remaining
mechanical acceptance requirements. This is one reused engineered preparation
with fixed contacts and zero developmental histories.

## Physical time and observation time

The old stream advanced its clock with `time = time + accepted_dt`. Each
floating-point addition rounds. Across 72,664 accepted steps, the saved
intervals therefore summed to 180 + 1.27552e-10 even though the displayed final
time was 180. Changing the final reduction to `math.fsum` cannot repair the
intervals that the solver actually used.

[PhysicalClock](../embryo/vertex_clock.py) retains the exact dyadic sum of the
solver's binary floating-point intervals. Its displayed time is the correctly
rounded value of that sum. New requests use the exact physical remainder to
the next observation. An observation is complete when the displayed time
equals the target; its signed physical remainder carries into the next window.
The accumulator never resets to an observation time and never rewrites a
solver-returned interval. Both the native addition and the accumulated display
must advance; the accumulated display must not cross the observation.
Invalid or rejected trials leave the immutable clock unchanged.

Exact physical time, its representation error, accepted intervals and clock-only
serialization are recorded separately. A serialized clock is not a complete
mechanical checkpoint. The new accumulated-endpoint correction differs from
the old optional endpoint snap; the new policy performs no snaps. Older
clock-audit rules and failed results are preserved in their original archives.

Two independent long-sequence checks support this change. In a 75,601-interval,
720-observation schedule, the old interval-sum error is 2.40901e-10 and fails
the unchanged 1e-10 gate. The new error is -2.43522e-21. A separate 90,001-step
check also passes. Exact residuals survive observation boundaries, and resumed
clock sequences match uninterrupted sequences. These are synthetic numerical
checks, not new mechanical trajectories.

## Exact intersections and legal shared geometry

[The intersection helper](../embryo/vertex_intersection.py) interprets each
stored IEEE coordinate exactly. Integer orientations distinguish parallel,
coplanar and nonparallel planes; rational intervals resolve ambiguous plane
cuts. A shared vertex or edge is allowed only when the entire intersection
lies within that actual shared simplex. A shared ID never supplies a blanket
exemption. Distinct-ID touching and true crossings are nonlocal intersections;
strictly positive gaps remain gaps. Invalid or exactly degenerate triangles
raise an error.

The per-frame cache replaces the **entire narrow phase** over every candidate
from the existing bounding-volume hierarchy (BVH). It does not merely remove
old reported flags, which would retain any false negatives in the old
predicate. Static regression reclassifies all 35 reported pairs as legal
shared-vertex contacts, while adversarial tests retain genuine tiny crossings
and coplanar overlaps. A separately implemented edge/plane and edge/edge oracle
finds no disagreements. Exhaustive packed/seeded fixtures contain 76 genuine
nonlocal pairs; none is missed. A coarse 360-face saved snapshot checks all
64,620 pairs, using exact AABB separation where possible, and agrees with the
candidate and BVH.

Two finest-mesh snapshots cost 0.277/0.291 seconds with the exact cache and
unchanged BVH, compared with 0.334/0.383 seconds for the old predicate in this
small benchmark. This is not a whole-simulation speedup estimate. Neither
snapshot tests nor the predicate itself certify motion between saved states.

## Paired short mechanical probes

Six matched conditions use meshes 6, 9 and 12 at refined caps 0.016, 0.004 and
0.0025. Each mesh starts once from its prepared geometry for three time units
and once from its saved time-170 geometry for two. Both branches use local
clock origin zero. The native frozen stream and its clock-only derivative use
the same frozen forces, constraints, friction, controller, mesh maps and every
physical/representation guard. Twelve numerical paths are executed in total.

All twelve paths complete in 24.63 seconds with peak RSS 215.92 MiB. All six
actual first solver calls match bit for bit in their returned coordinates and
physical records. Maximum corresponding-vertex displacement is 6.605e-15 of
the reference length, below the prospectively declared 1e-9 limit. Maximum
relative energy/area/volume differences are below 2.34e-15, against fixed
1e-10 limits. All six accumulated-clock interval sums meet the original
1e-10 duration gate. Every accepted, attempted and mesh-map difference is
retained, together with hashes of all journals and map files.

The fine native paths contain ten and six extra intervals below 1e-10 near
observation boundaries; the accumulated-clock counterparts contain none.
Their summed durations are only 5.33e-14 and 3.20e-14. This explains their
different step counts without implying a changed force law.

The independent saved-array audit passes. Every accumulated clock row agrees
with an independently rebuilt exact interval sum. All 22 native/candidate map
triplets pass the unchanged physical, work and representation checks; maximum
patch surface RMS per map is 1.0073e-4 reference lengths, below the 5e-4 limit.
Exact classification finds zero nonlocal intersections in all 66 candidate
observations and all 66 native/candidate map states. The audit takes 32.51
seconds with peak RSS 110.21 MiB. The scoped unit/regression suite passes 174
tests, including seven future-workflow admission guards. Neither these saved
states nor the scalar clock schedules certify a full physical time-180 run.

The clock and collision components therefore pass their declared tests.
General mechanics remains unqualified:
rim-force balance, finer-mesh settling and one fitted-angle spatial trend
still fail in the original full panel. No older failure is overridden.
Next priority is to diagnose those spatial force and settling errors using
the existing saved trajectories before another full recovery repeat.

Registered study root:
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/vertex-clock-collision-qualification-v1/`.

The [final receipt](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/vertex-clock-collision-qualification-v1/analysis/final_assessment_2026-11-09/receipt.json)
joins static, long-clock and independent short-probe evidence. Top-level
`joint_assessment.json` is the authoritative completed component result;
`status.json` retains the earlier physical-stage pending flag as hashed
historical evidence.

The reusable [workflow](../benchmarks/vertex_numerics_qualification.py) also
contains execution-admission guards that reject another attempt before it can
replace completed/failed status, and require the pinned frozen executable.
These guards were added to the live workflow after the first short pilot;
that pilot's frozen workflow remains unchanged and its actual launched path
is recorded. They change no clock, force, mapping or acceptance equation.
