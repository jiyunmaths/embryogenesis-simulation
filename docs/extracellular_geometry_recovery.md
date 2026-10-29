# Dense geometry replay: interpolation recovery

The registered GPU recording completed successfully at both clocks. All original
observations and division audits match, and both complete endpoints are bitwise
equal. No GPU path needs to be rerun.

The CPU stage stopped in the two stride-four moving diagnostic cases. The
original attempt, its ten completed results, logs, protocol and source snapshots
are retained under `extracellular-geometry-refinement/chemistry` on data4.

The failure was reproduced at elapsed time 2.251874999999984, at the end of an
interval starting at 2.1009374999999864. An edge decreases from
0.006647945758532522 to exactly zero. Slope-form linear interpolation produced
-8.673617379884035e-19 at that endpoint, triggering the nonnegative-conductance
guard. Both recorded endpoints are valid.

The repair evaluates the same linear interpolation as a convex combination of
the endpoints. It does not clip conductances. Time overshoot is accepted only
within eight floating-point epsilons scaled by the epoch's time magnitude;
larger extrapolation is rejected. Volume interpolation and amount equations
are unchanged. A regression test uses the actual failing edge and also checks
roundoff-sized versus substantive time extrapolation.

All twelve CPU jobs will be regenerated in the separate `chemistry-recovery`
directory, using four workers and unchanged geometry, preparations, model,
clearance split, horizon, timestep/snapshot grids and acceptance limits. The
recovery protocol pins the original attempt's files, unchanged source files,
corrected adapter and new recovery/test sources. The independent concentration
audit remains unchanged and reconstructs graph interpolation with `numpy.interp`.

This is an implementation recovery, not a new biological experiment or a change
to the [registered acceptance criteria](extracellular_geometry_refinement.md).
The prior sparse replay's scientific failures remain failures.
