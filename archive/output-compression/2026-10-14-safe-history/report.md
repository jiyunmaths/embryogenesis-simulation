# Lossless historical output archive — 14 October 2026 UTC

Completed on October 13 at 23:09 America/New_York. Archived 631 historical files from completed studies as 357 unique lossless Zstandard blobs. Exact duplicate checkpoint files share an archive blob, not a writable checkpoint inode.

- Original files: 12.519 GiB.
- Archive payloads: 5.044 GiB.
- Net file-content savings: **7.475 GiB** (8,026,371,447 bytes).
- Data-drive free space immediately afterward: **137.239 GiB**; this changes as the active simulation writes.

All fresh-zygote study directories were excluded. Recursive protocol traversal found 287 protocols and 7,846 protected paths; all 7,657 existing protected regular files retained their original device/inode/size/mtime/mode/link-count signatures. Selected files were not in this protected set. The active maintenance protocol hash is unchanged. Raw simulation values, precision, historical failures and scientific acceptance decisions were not changed. A failed study's duplicate files remain recoverable, not discarded.

Every unique payload was fully decompressed and checked against its original SHA-256 before originals were removed. A durable recovery manifest was written before each removal. Restore checks included corruption rejection, refusal to overwrite a changed file, original timestamp restoration, independent file inodes and a real archived checkpoint reconstructed into temporary storage.

Archive location:

`/mnt/data/Documents/Python/embryogenesis-simulation/output/.compressed-archive/2026-10-14-safe-history/`

Keep this payload directory and its manifest together. A manifest copy is also stored with the payloads; the repository copy is [manifest.json](manifest.json). This archive has its own manager; the older relocation-aware wrappers do not manage this new archive.

## Restore before reusing historical data

Run from the project root:

```bash
# Verify all compressed blobs against the original hashes.
python archive/output-compression/2026-10-14-safe-history/manage.py verify

# Restore one study's archived files to their original paths.
python archive/output-compression/2026-10-14-safe-history/manage.py restore outputs/phase-carry-redistribution-response

# A single original filename is also accepted.
# Restore all 631 files (requires 12.519 GiB additional space):
python archive/output-compression/2026-10-14-safe-history/manage.py restore
```

Existing matching files are skipped. Changed existing files are never overwritten. Restoration preserves exact file bytes, permissions and modification time; the compressed archive remains available. Archived studies must be restored before rerunning analyses or historical hash audits that need these files. There is no transparent compressed-file reader in the simulation.

## Selection by study

- `output/studies/development-control-qualification`: 21 files.
- `output/studies/development-time-diagnosis`: 3 files.
- `output/studies/moving-pulse-time-amount-response`: 108 files.
- `output/studies/moving-recipient-amount-response`: 230 files.
- `output/studies/repeated-development-gpu-qualification-v2`: 3 files.
- `outputs/attribute-development-parallel-smoke`: 6 files.
- `outputs/attribute-development-smoke`: 6 files.
- `outputs/attribute-finite-reservoir`: 6 files.
- `outputs/cell-response-exchange`: 12 files.
- `outputs/dense-geometry-replay`: 4 files.
- `outputs/development-refinement`: 5 files.
- `outputs/exchange-response-histories`: 4 files.
- `outputs/fate-memory`: 2 files.
- `outputs/feedback-long`: 1 files.
- `outputs/feedback-long-smoke`: 1 files.
- `outputs/feedback-polarity-ablation`: 1 files.
- `outputs/feedback-survival`: 1 files.
- `outputs/feedback-survival-validation`: 1 files.
- `outputs/geometry-replay`: 4 files.
- `outputs/neighbor-context`: 20 files.
- `outputs/parameter-robustness-moving`: 4 files.
- `outputs/phase-carry-redistribution-response`: 188 files.
