# Fixed-iteration volume retraction: saved-trial replay

The [registered replay](fixed_iteration_retraction_protocol.md) tests a
candidate retraction, separately from the previous strict audit. The old
2e-13 stopping threshold produced four disagreement cases between independent
volume summations even though their coordinates agreed closely. The new
candidate always takes exactly two full Newton updates and then checks the
unchanged 2e-13 final volume tolerance and mesh-quality guards. A fixed count
avoids the old stopping decision; it does not promise bitwise agreement or
guarantee a general convergence basin.

All 12 cases and 3,584 saved half/full trial inputs completed and passed the
producer gates. Maximum producer final relative volume error was 3.35e-15,
and the largest coordinate difference from the previously saved retraction
was 8.14e-14 model lengths. All prior producer source and array hashes matched.
The 18 focused unit/regression tests include old-threshold-adjacent inputs,
failed geometry, insufficient correction, and singular constraints.

The [independent saved-data audit](../archive/study-reviews/2026-11-16-fixed-iteration-retraction/independent-audit.json)
reconstructed all 3,584 trials with separately assembled volumes, gradients
and friction matrices and passed all 12 cases. The largest independent
coordinate reconstruction difference was 1.56e-15 model lengths, and the
largest independent final relative volume error was 4.79e-16. This is a replay
of inputs from old paths, **not a new integrated trajectory**. It cannot establish the
candidate's time-step convergence, work/energy budget, or robustness under
future perturbed conditions. It does not repair the previous audit's strict
metadata failure or address event detection, detachment, or transport. The
mechanics model and friction remain uncalibrated.

Data are at `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/fixed-iteration-retraction-replay-v1/`.
