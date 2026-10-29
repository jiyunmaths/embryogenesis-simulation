# Additional historical archive — 14 October 2026

Completed at 07:18 America/New_York. Archived **144 files** as **108 unique lossless blobs**, including 36 groups of byte-identical checkpoints.

- Original contents: 12.224 GiB.
- Compressed payloads: 5.975 GiB.
- Additional savings: **6.249 GiB**.
- Combined savings with the preceding safe-history archive: **13.725 GiB**.
- Data-drive free space immediately afterward: **137.491 GiB**.

All formation and maintenance study data remain in place, including the newly completed maintenance results awaiting independent review. All 7,657 existing protected files retain their device/inode/size/mtime/mode/link-count signatures. No Python simulation process was running at preflight. Older completed qualification studies are now eligible for archiving only where files are not referenced by the recursively traversed protocol dependency set. Failed numerical evidence is preserved losslessly, never reclassified.

Every unique archive was decompressed and SHA-256 checked before originals were removed. Each removal follows a durable recovery manifest entry. The packing and restoration logic is unchanged from the preceding tested manager except for allowing older fresh-history qualification studies while retaining hard exclusions for formation and maintenance. Protected-path and traversal tests pass.

Payload directory: `/mnt/data/Documents/Python/embryogenesis-simulation/output/.compressed-archive/2026-10-14-qualification-duplicates`. Keep its manifest and blobs together; a manifest copy is stored with the payloads and in this repository.

## Restoration

Run from the project root. Historical analyses needing archived files must restore them first; the simulation does not transparently read the archive.

```bash
python archive/output-compression/2026-10-14-qualification-duplicates/manage.py verify

# Restore a study, or pass one exact original file path instead.
python archive/output-compression/2026-10-14-qualification-duplicates/manage.py restore output/studies/fresh-zygote-mature-clock-fix

# Restore all files, requiring 12.224 GiB in addition to the retained archive.
python archive/output-compression/2026-10-14-qualification-duplicates/manage.py restore
```

Exact original bytes, permissions and modification times are restored. Matching existing files are skipped; changed files are never overwritten. This dated archive uses its own manager, not the older relocation wrapper.

## Archived files by study

- `output/studies/development-control-qualification`: 25 files.
- `output/studies/development-space-refinement`: 6 files.
- `output/studies/development-time-diagnosis`: 5 files.
- `output/studies/fresh-zygote-control-completion`: 12 files.
- `output/studies/fresh-zygote-mature-clock-fix`: 72 files.
- `outputs/parameter-robustness-moving`: 12 files.
- `outputs/polarity-robustness`: 12 files.
