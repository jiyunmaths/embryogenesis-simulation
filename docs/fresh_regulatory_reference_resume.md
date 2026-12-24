# Resume of the fixed CPU reference ladder

On 30 October, the coordinator and all workers were absent, while the saved
status still reported twelve of sixteen integrations completed. There was no
recorded Python exception or successful completion. The cause of interruption
is unknown. Four refined-geometry, stricter-tolerance cases have only progress
files, with no completed reference arrays. The twelve completed cases remain
available with their recorded hashes.

Resume **only those four cases**, using the original pinned equations, inputs,
initial state, solver/tolerance/maximum-step settings and acceptance thresholds.
Each incomplete case restarts from the initial zygote state because no intermediate
solver checkpoint was saved. Archive its incomplete folder and the stale status
before restarting; do not overwrite completed cases. Four CPU workers run the
remaining cases. No GPU simulation is repeated. A separate saved-array review
is queued after all sixteen results are assembled, whether comparisons pass or
fail. No cohort or other scientific test follows automatically.

The completed comparisons already constrain the interpretation. All 28 pairwise
comparisons for the fine geometry pass, with maximum log discrepancy 6.832e-6.
For the refined geometry, the strict-tolerance BDF maximum-step comparison is
2.386e-5, above the unchanged 1e-5 gate. Thus **the original fixed recovery ladder
cannot receive full acceptance**, regardless of the four unfinished results.
Completing its finest reference settings is a bounded diagnostic needed to
determine whether tighter references agree and what further accuracy check is
justified. Do not silently discard the failing strict setting or promote a
finest-only subset to acceptance. The completed review will report that failure
explicitly.
