# Identity high-source launch receipt

The independently reviewed protocol was launched using this command in the
repository root. The output directory was newly created and never overwritten.

```sh
ulimit -v 6291456
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 PYTHONPATH=. IDENTITY_EXTERNAL_TIMEOUT_SECONDS=600
timeout 600s /home/sji/miniforge3/envs/deeplearning/bin/python -m benchmarks.stage_response.identity_high_source_ramp --output /mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/identity-high-source-ramp-v1 --workers 2
```

`timeout` is an external wall-clock stop, and the process limit is inherited
by both workers. On interruption, the completed case files remain in the new
output folder and the study cannot qualify without a complete result receipt.

The registered post-failure diagnostic used the same per-process and thread
limits and `timeout 120s` for module
`benchmarks.stage_response.identity_high_source_budget_diagnostic`, writing
`identity-high-source-budget-diagnostic-v1` on the same data4 benchmark drive.

The full-panel numerical refinement used the same inherited limits and source,
with module `benchmarks.stage_response.identity_high_source_ramp_refine` and
output `identity-high-source-ramp-refinement-v1` on data4. It was registered
only after the worst-path diagnostic reproduced the old failure and showed a
smaller residual at tighter tolerances. The numerical acceptance limit was not
changed.
