# CPU checkpoint export without retired GPU dependencies

The CPU snapshot exporter now validates complete historical producer records
without importing the retired whole-generation GPU adapters. The change is
limited to reading accepted checkpoints; it does not change chemistry,
mechanics, division arithmetic or GPU execution.

## Dependency boundary

Previously, `regulatory_context.export_checkpoint` imported the whole-generation
adapters to obtain their expected provenance. Those imports depended on
untracked study modules and could load or compile a CUDA library. A clean
tracked-source export could therefore fail even though snapshot decoding was
a CPU operation.

[The historical registry](../embryo/regulatory_export_provenance.py) now holds
the two complete producer records verified against the original adapters and
four saved history-1203 checkpoints before the exporter was changed. Every
nested source hash, binary hash, compiler flag, adapter hash and scope remains
part of the required equality check. Unknown or modified producers are
rejected; a checkpoint cannot approve its own signature. New producers require
a separately reviewed registry update.

The registry uses only the Python standard library. The existing installed
PyTorch CPU state decoder and its amount, correction, clock, identity and
budget checks are unchanged. These historical signatures identify the accepted
producer; they do not prove that the current checkout reproduces that GPU
backend or permit a mechanics restart.

## Verification

Thirty-six scoped tests pass across the new registry tests and existing
context/checkpoint tests. Every nested producer field is mutation-tested.
The original exporter first reproduced four frozen snapshots from 32-cell
no-division and 64-cell division checkpoints, at fine and refined clocks.

The candidate was then checked in an isolated source directory containing only
the 236 Python package files from HEAD `c675555`, plus the three explicitly
intended files. Isolated Python ran with an empty executable search path and
without workspace output directories or kernel caches. All four exports agree
exactly, including a separate signed-zero-sensitive canonical-value check.
No legacy study adapter was imported, CUDA library loaded, GPU initialized,
compiler called or scientific integration performed.

The intended files are
[the exporter](../embryo/regulatory_context.py),
[the registry](../embryo/regulatory_export_provenance.py) and
[its tests](../tests/test_regulatory_export_provenance.py).
This verifies a concrete source change. It does not claim that the old HEAD or
remote repository already contains the new helper.

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 CUDA_VISIBLE_DEVICES= \
  python -m pytest -q tests/test_regulatory_export_provenance.py \
  tests/test_regulatory_context.py tests/test_regulatory_checkpoint.py
```

## Archived evidence

`/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/regulatory-export-portability-v1/`
contains the original failure, pre-change baseline snapshots and producer
records, candidate receipts, exact source manifest, a compact candidate-source
bundle and the audit scripts. It references the original checkpoint paths and
hashes instead of duplicating the large simulation arrays. The archive manifest
checks every copied file. Original failures and historical studies remain
unchanged.
