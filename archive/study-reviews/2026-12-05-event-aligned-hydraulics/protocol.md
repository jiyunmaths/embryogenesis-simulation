# First-event tracing and event-aligned hydraulic replay

Use the same history-1314 t=43 checkpoint and ten recorded moving-geometry intervals through t=48 as the common-state refinement. Keep the 256-interval slit mesh, all physical parameters, the water-constrained native slit solver, counted water/salt films, persistent liquid identity and unlimited stronger donor-only external supply.

First trace fixed hydraulic clocks 0.005, 0.0025, 0.00125 and 0.00015625. Verify their full trajectories against the previous replay before using the instrumentation scientifically. Record native slit opening, wet-pocket membership, film wetting and active donor changes, along with actual external input and its film-export and native-loss-replacement contributions. Locate the earliest differing event on common time intervals. A trace alone does not establish that the first differing event causes the eventual large discrepancy.

Then use rollback trial steps to locate changes in the wet-pocket, native-slit-open, conducting-film and donor sets. Split a proposed step when its endpoint changes one of these discrete states, until the transition is bracketed to an absolute time tolerance. Align exactly with the fixed geometry and route-ranking boundaries. Accept no unaccounted trial sources: rejected/probe steps must roll back fluid, films, slit modes, source ledgers, adaptive routes and numerical counters, with recording deferred until acceptance.

Initial maximum steps are 0.005, 0.0025 and 0.00125, with event-time tolerance 1e-6 and a bounded 200,000 accepted steps per branch. If an event budget is exceeded, report failure rather than bypassing event alignment. Compare one repeated maximum step with event tolerance halved to check event-location sensitivity. Do not alter donor thresholds, closure laws or production parameters to obtain passing outcomes.

Score the same liquid compartment above 80% of total liquid at all accepted observations and geometry boundaries through t=48, clearance at least 0.01, no exterior wet crossing and no native slit rejection. Check native/external water and salt budgets, film charge/release, and rollback reproducibility. Report all passing and failing runs. Quantitative convergence requires shrinking discrepancies on common observation times and between final full amount vectors; a passing binary gate alone is insufficient.

This remains a conditional hydraulic replay with prescribed moving geometry and biochemical inputs. Cap walls, force/pumping attachment, inherited corridors and liquid/cell excluded volume retain their previous approximations. No de novo cavity-formation claim follows.

## Trace-informed event interpretation, before adaptive outcomes

The first three verified fixed-clock traces show divergence immediately after the t=43.5 geometry update. The film rule seeds a finite 5 nm capture layer independent of dt, and the updated hydraulic network lets the next layer seed at the following call. Resolving one jump per finite time step therefore makes invasion speed depend on call frequency. No native shared neck is open in these traces.

The event-aligned interpretation will compose these existing zero-time film-capture/route-update maps at one physical time until the film bank and free state stop changing, or report that closure fails. All water and salt needed to fill the layer is still charged to pocket owners, and zero-time updates may add no external water or salt. This changes the timing interpretation of the existing instantaneous seed rule; it is not claimed to be a purely algebraic refactor or a calibrated physical invasion time. Do not replace the seed threshold or smooth donor switching.

Bound zero-time closure at 128 iterations, with inventory update tolerance 1e-12 model units. Record all closure iterations and conservation residuals. If this bound fails, stop that branch and report the lack of a resolved hybrid event. Otherwise apply rollback endpoint-event substeps as above. Event localization remains an empirical endpoint guard test, not a certificate excluding two crossings within one substep.

## Operational chattering diagnostic

The first two pilot workers agreed through t=44 but spent more than two CPU minutes within the following half-unit interval without a progress checkpoint. They were interrupted to add progress and event-density logging, not scored as completed runs. Relaunch the same four registered branches. Report a numerical chattering failure if, among 64 consecutive localized event brackets spanning at most 0.001 model time, one identical wet/native/film/donor guard changes at least 32 times. Save that cluster and its node/edge mapping. This is a bounded solver diagnostic, not proof of physical impossibility or a license to suppress those events. Log progress every 1000 accepted steps. All completed branches still use the original 80% gate.
