# Fixed-iteration volume retraction: saved-trial replay protocol

Registered before replay. This bounded algorithmic test addresses the strict
iteration-metadata disagreement in the fixed-bond midpoint audit; it does not
reclassify that audit, simulate a new trajectory, or qualify opening events.
The previous data and failure are immutable.

For all 12 previously audited paths, reconstruct every half and full volume
retraction input from saved coordinates and velocities. Apply exactly two
full Newton updates with the existing consistent metric and volume gradients.
There is no residual-dependent early stop, no line search, and no tuned
threshold. Reject nonfinite results, a singular solve, failed mesh quality,
or final maximum relative volume error above the existing 2e-13. Record both
updates and compare with the original saved endpoint/midpoint. Require maximum
coordinate difference <= 1e-11 model lengths, and report the maximum and
distribution, not bitwise identity. The test uses only the already small,
near-constraint midpoint trials; it does not establish a general-purpose
Newton basin.

Independently reconstruct both updates for every saved trial with separate
geometry and metric assembly. Compare all coordinates <= 1e-11, independently
assembled final volumes <= 2e-13, sampled mesh quality >= 0.15, interface
quality >= 0.5, and exact fixed update count. Confirm original data hashes
against the earlier producer result. Save failures, per-case maxima, trial
arrays, configuration, source and input hashes in a new output directory;
never overwrite original outputs. Source and input hashes must match before
and after. Use one worker, single-thread BLAS, with 6 GiB address space and
300 seconds per case. This assesses reproducible update count only, not bitwise
cross-platform reproducibility. The unchanged moving work/energy gate of
1e-6 and geometry gate of the earlier simulation are not re-evaluated as a
new dynamic run. A fully independent moving trajectory and work audit would be
required before adopting this method for scientific simulations.

Unit tests cover trial errors on both sides of the old 2e-13 boundary,
including immediately adjacent representable values and exact zero, plus
nonfinite inputs, invalid quality, and singular constraints; fixed update
count must not depend on this old boundary.
