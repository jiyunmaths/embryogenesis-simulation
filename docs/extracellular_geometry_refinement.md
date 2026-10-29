# Dense division geometry and regulatory replay refinement

## Decision fixed before execution

Resolve the failed [recorded-geometry replay](extracellular_geometry_replay_assessment.md)
without changing its chemical preparations, theta=0.5, E=0.1 V, calibrated
exchange coefficient, 12-unit horizon, solver tolerances or accuracy limits.
History 1101 remains the only developmental history; two mechanics clocks and
all chemical repeats are nested numerical comparisons. The prior failure stays
failed and its output folder is never overwritten.

## Stage 1: record geometry on the existing GPU paths

Restore the accepted zero-partition-noise 16-cell checkpoints at physical t=258,
with dt=0.001875 and 0.0009375, respectively. Use the unchanged optimized
InheritanceGpu mechanics, PyTorch arrays/matrix operations and custom CUDA
spatial kernels. An observer subclass records compact volumes, cell IDs,
conductances/transport, chemical states and polarity every 0.075 units, and
immediately before and after every actual abscission. It changes no equation,
material coefficient, RNG draw, division schedule or numerical backend tag.
Run the two paths sequentially on the registered GTX 1080 Ti. Save compact
records rather than duplicate full-field checkpoints.

Before each full replay, an eight-step same-start observer-versus-original
comparison must be bitwise identical, including both numerical correction
arrays and RNG state. Reload the original start afterward. Every original
0.3-unit observation and all 16 event audits must reproduce exactly. At t=270,
compare the full state with the accepted split checkpoint, including phase
fields, phase/chemical corrections, attributes, lineage, timers and RNGs.
Keep the original every-step physical checks. Any reproduction or physical
failure stops progression to chemistry. Original source/input hashes and
observer source hashes are recorded before execution.

## Stage 2: separate sampling from missing event graphs

One replay follows each recorded graph on an interval with fixed active cells.
Each interval starts at the measured post-division graph and ends at the
measured pre-division graph; interpolation never smooths across a division.
The event's before/after cell IDs select the correct graph limit at its timestamp.
This is a declared change from inferring event graphs across coarse snapshots.
It retains the old linear interpolation within each interval, conservative
volume anchors, daughter fractions and amount transfers. Small abscission volume
residuals remain normalized by the previously declared conservative convention
(maximum relative adjustment <1e-7).

Compare recorded spacings 0.075 and 0.15 on the refined mechanics clock, keeping
all event graphs in both. Also retain a 0.3-spacing event-aware reference to
separate denser sampling from the newly observed graph jumps. Compare that
reference with the old unanchored 0.3 result as a diagnostic, not an equivalence
gate: the missing event graphs were the assumption being tested.

For both mechanics clocks and both near-uniform/patterned starts, run moving
geometry at spacing 0.075 and its division-only frozen-geometry control.
The same fine frozen N/G/F preparation is used in both clocks. Moving paths
use continuous Radau/BDF amount references and midpoint geometry steps
0.01875, 0.009375, 0.0046875. Division-only controls use continuous references
and a separate frozen-16 solve; repeat midpoint control grids only if a new
discrepancy warrants them. The 0.15/0.3 references use Radau and BDF. These are
12 CPU jobs, with four workers after geometry has passed reproduction checks.

## Unchanged gates and reporting

- Solver max-log discrepancy <1e-5; positive finite states, no clipping.
- Event A/B/Q/V/E/q/U budgets <1e-10 relative; independent concentration
  equations <1e-5 max log and ligand source-minus-loss balance <1e-8 relative.
- Finest midpoint-step max-log error <0.001 against its continuous reference.
- Division-only versus frozen-16 max-log discrepancy <1e-5.
- Original versus refined mechanics clocks: common-sample max-log error <0.01.
- 0.075 versus 0.15 spacing: common-sample max-log difference <0.01.
  Report 0.15 versus 0.3 separately as a coarser diagnostic, not a substitute
  for the finest sampling gate. Preserve both sides of division in saved paths.

Keep the same common 0.15-unit observations, event observations and observational
profile thresholds. Report continuous trajectories and all failures. No parameter,
horizon, threshold or accuracy-limit adjustment follows from an unfavorable result.
A separate concentration-equation/budget audit is required before numerical
acceptance. Automatic execution stops on incomplete or inconsistent geometry;
completed chemical failures are reviewed rather than silently rerun.

Passing would qualify this bounded replay under a contact-network extracellular
proxy, not the physical transport closure, biological commitment, developmental
generality or chemistry-to-mechanics feedback. More histories and true coupled
development remain separate decisions. A final assessment is generated only
after the geometry and chemical saved-data audits finish.
