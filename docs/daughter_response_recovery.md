# Daughter-response recovery: importable worker dispatch

The [original attempt](daughter_response_review.md) stopped before its first
independent control-reference integration. Python could not serialize a function
from a dynamically loaded audit module. Preserve that failed attempt and every
original source and result. This recovery changes process dispatch and output
location; it does not change numerical functions or scientific settings.

An importable Python module supplies worker entry points for the independent
reference and frozen-response tasks. Each entry point calls the corresponding
original function inside the spawned process. Narrow executor adapters replace
only the function sent across the process boundary. Both original coordinator
and audit source files remain unchanged. Real spawned-process regression tests
execute the original Radau/BDF reference group and frozen-response integrations,
compare saved arrays exactly with serial execution, and verify failure propagation.

The new data4 directory is `studies/daughter-response/worker-recovery`. It
references verified completed data through file symlinks in new directories:
the 72 daughter cases, both no-feedback/no-division GPU paths, and their
snapshots. The failed run's metadata and files are hash-pinned. New references,
the two remaining combined-feedback GPU paths, and the mother assay write only
inside the recovery directory. No previously completed GPU trajectory or
daughter integration is repeated.

Execution order:

1. Verify provenance, unchanged protocol and reused-file targets/content.
2. Complete the original paired-clock and independent reference checks for
   the two reused no-feedback controls.
3. Run both remaining combined-feedback controls with their original GPU
   prefixes, exact checkpoint continuations and physical/chemical checks.
4. Complete their paired-clock and independent reference checks.
5. Run the original 72-case mother screen with eight CPU workers, then produce
   the registered mother–daughter comparison.
6. Verify original and recovery input pins again before reporting completion.

Only storage/provenance metadata can differ from the original protocol. Families
30 and 23, daughter side zero, the twelve-unit horizons, ±20% ligand pulses,
0.01 response floor, solver tolerances and all numerical acceptance limits stay
fixed. The full study remains one reused history, 1101. PyTorch and the existing
custom CUDA kernels execute the sequential GPU paths on the designated GTX1080Ti.
No new history, stronger pulse, extended window or moving challenge is launched.

```bash
python archive/study-reviews/2026-10-29-daughter-response/recovery.py prepare
python archive/study-reviews/2026-10-29-daughter-response/recovery.py run
```

Preparation refuses an existing recovery directory; execution refuses a previously
started attempt. Any new failure is retained separately and stops downstream work.
