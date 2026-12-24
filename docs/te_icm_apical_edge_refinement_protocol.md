# Halve the timestep for the two upper-edge apical inheritance doses

Run histories 1311–1315 at dt = 0.015625 with 31.75% and 33.25% maternal polarity inheritance. Use the same live model, paired marker rule, exact-16 time window from t = 6.75, and t = 7.5 endpoint as the [cutoff ladder](te_icm_apical_cutoff_protocol.md). Recompute an equal-inheritance prefix at this timestep and check lineage addresses and birth times. Compare each earlier-born daughter against its same-dose dt = 0.03125 record.

Report every qualifying daughter by history and lineage address. Report the saved-sample and positive-duration within-step events separately, with paired dwell duration during the exact-16 stage and total low-YAP duration since birth while exposed. Use the existing exponential readout interpolation and mark any right-censoring. The finer step is an audit of these two doses, with no dose or horizon expansion.

The existing runner is called with its dose tuple set to `(.3175, .3325)` and `refined.STEP` set to `.015625`. The resulting registration records those overrides.
