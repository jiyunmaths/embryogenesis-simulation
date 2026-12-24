# Scoped passive-mechanics CPU acceleration

The active thin-interface contact-calibration panel uses one-cell and two-cell passive mechanics. It does not use the GPU. An explicitly selected Numba stencil can fuse the repeated array passes and parallelize independent voxel slabs. This qualification does not authorize use in dividing, signaling, polarity-dependent or feedback-dependent developmental simulations.

## Bounded timing results

The tests ran while the two original calibration workers and full-path qualification replays were active. Eight measured steps were taken per mode on the actual production grids, with compilation excluded. These are local, contention-dependent timings, not whole-study speedups.

| Grid | Original mechanics (s/step) | Numba 1 thread | Numba 2 threads | Numba 4 threads |
| --- | ---: | ---: | ---: | ---: |
| 120³ | 0.808 | 0.146 (5.52×) | 0.129 (6.26×) | 0.110 (7.32×) |
| 160³ | 1.927 | 0.350 (5.51×) | 0.281 (6.85×) | 0.227 (8.49×) |

Compilation took about 2.8 seconds. Per-step finite/volume checks and periodic full diagnostics remain unchanged; they reduce the end-to-end benefit. Four threads improve the measured kernel by roughly 17–24% over two threads while doubling the requested CPU cores. Two workers with two Numba threads each are the selected resource target on the six-physical-core CPU. BLAS libraries remain single-threaded to avoid oversubscription.

The kernel uses `parallel=True`, `fastmath=False`, float32 intermediate roundings, float64 force and precision carry, and the reference face-flux order. NumPy retains the original volume reduction and attraction product. Buffer-shape, alias, passive-state and fixed-configuration guards reject unsupported changes.

## Qualification and handoff

All 61 kernel, adapter and dispatcher tests passed; 19 additional tests check the qualification publisher. Equality here means exact floating-point values checked by NumPy, rather than a tolerance test or a claim about signed-zero byte representations. Short production-grid comparisons gave exactly equal phase-field and precision-carry values at the eight-step endpoints. Full-path replays on both production grids must also reproduce the completed reference endpoints, all 41 diagnostic observations, and per-step extrema exactly before the Numba adapter may start a scientific case.

The additive handoff monitor pauses only the original coordinator, allowing its current worker processes to finish. It resumes the original coordinator if qualification fails, is cancelled, or times out before transfer. Once qualification passes and the old workers finish, it checks every completed artifact, transfers the coordinator lock, and starts only previously unstarted paths. It never resumes a partial case or overwrites a completed case. The scientific protocol, its 314 pinned inputs, numerical gates, and independent final audit remain unchanged. The execution amendment explicitly records the changed numerical implementation.

Original service: `embryo-contact-force-20261107.service`.
Handoff/accelerated service: `embryo-contact-numba-handoff-20261107.service`.
Data root: `/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/contact-force-20261107`.
Original setup metadata retains the reference worker wording; `backend.json` and `execution-amendment.json` record the actual implementation selected for each new case.
New runtime records: `handoff-request.json`, `handoff-status.json`, `execution-amendment.json`, `execution-status.json`, and each new case's `backend.json`. Final audit: `review-execution.json`.

Source and evidence are in [the benchmark directory](../archive/benchmarks/2026-11-07-passive-numba/). The qualification is limited to the exact scientific protocol and source hashes recorded there. Do not treat the short-kernel speedups as an ETA or as qualification of the developmental GPU backend.

The completed 120³ full replay reproduced all endpoint values, 41 observation records and per-step extrema exactly. Its wall time was 490 seconds versus 692 seconds for the historical reference worker (1.41×); this is a contention-dependent diagnostic-replay comparison and excludes writing the large replay NPZ artifacts. It is not a sixfold whole-job gain. The 160³ full replay also passed every comparison: 1,017 seconds versus 1,806 seconds for the historical reference worker (1.78×). Both replays include 1,600 steps and 41 observations. The source-pinned qualification passed, and the automatic handoff subsequently completed: 26 original cases were preserved and ten Numba cases plus the independent audit finished in 48.26 minutes, at 17:00:43 America/New_York on 2026-11-07. All 36 case gates and all 18 timestep comparisons passed. See [the completed scientific assessment](contact_calibration_assessment.md).
