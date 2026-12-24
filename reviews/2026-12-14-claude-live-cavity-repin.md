# Re-pin of `embryo/live_cavity.py`, 14 December 2026

Written by Claude, 14 December, 23:20. Decision by the user the same evening: keep Codex's edit and re-pin.
Machine-readable copy: [2026-12-14-claude-live-cavity-repin.json](2026-12-14-claude-live-cavity-repin.json).

## What changed

- **File:** `embryo/live_cavity.py`, edited by Codex on 14 December at 18:11.
- **Old hash:** `7b5844ce386a1a8750bea2f9607e6c5c1cfcc36906abb5298f70037e3c032f49`
- **New hash:** `a561cc525ef28fac403292492a9cce558a5050be7af99968c671d1cfb3871c12`
- **Change:** `run()` gained three keyword-only arguments, `restart`, `capture` and `after_division`, all `None`
  by default, in about 30 lines. No other function changed.
- **Old copy:** kept unchanged in Codex's source archive at
  `output/benchmarks/mouse-blastocyst-paired-v1/source/embryo/live_cavity.py` on the data drive (hash verified).

## Evidence that the default behaviour is unchanged

| Check | Result |
|---|---|
| `tests/test_live_cavity.py` with `LIVE_CAVITY_FULL=1`, new file | 10 passed, including exact reproduction of the archived 5 December reference |
| Lead configuration, history 1314, CPU, step 0.125, zygote to time 11 (40 cells, cavity open): old file against new file in separate processes | All 88 snapshots (31 fields each) and the conservation checks are exactly equal |
| Diff of the two files | Only `run()` differs; the new branches are entered only when an argument is given |

Not checked:

- GPU runs are not bitwise repeatable, so there is no exact GPU comparison. My GPU runs started after the edit
  repeat earlier ones exactly through 32 cells and in ICM size and fates afterwards.
- The new restart, capture and after-division paths themselves. Codex exercises them in its own studies.

## Rule

A source check that finds the new hash where a registration recorded the old hash for `embryo/live_cavity.py` is
to be read as matching. The registration files are unchanged; nothing was rewritten.

## Registrations covered (42)

All registrations from 10 December 08:30 to 13 December 22:27 recorded the old hash:

cavity-growth-rescue-v1, cavity-interface-memory-v1, inner-cells-v1, polar-inheritance-v1, oriented-division-v1,
inner-mass-retention-v1, inner-cluster-v1, sealed-outer-layer-v1, lumen-sign-v1, te-icm-readout-v1,
te-icm-asymmetric-inheritance-v1, te-icm-partial-inheritance-v1, te-icm-partial-inheritance-refinement-v1,
te-icm-apical-cutoff-v1, te-icm-apical-cutoff-substep-v1, te-icm-apical-edge-refinement-v1,
seal-contractility-v1, guided-division-v1, outer-thinning-v1, polarity-sign-swap-v1, guided-sign-v1,
trophectoderm-layer-v1, trophectoderm-matched-secretion-v1, trophectoderm-layer-v2, fgf4-source-location-v1,
trophectoderm-normal-source-replay-v1, fgf4-location-controls-v1, fgf4-own-signal-v1,
trophectoderm-normal-source-replay-fine-v1, inner-expulsion-pilot-v1, trophectoderm-pump-seal-v1,
inner-expulsion-timing-v1, inner-retention-volume-v1, inner-expulsion-hold270-v1, inner-expulsion-resume270-v1,
inner-expulsion-deflation-v1, early-clock-lineage-v1, early-clock-division-v1,
engulfment-retention-qualification-v1, engulfment-threshold-v1, engulfment-retention-delayed-v1,
inner-retention-growth-relax-v1.

Also on the old hash, through its source manifest: mouse-blastocyst-paired-v1.

## Not covered

- Twenty-two registrations from 6 to 10 December recorded earlier versions of the file (twenty different hashes).
  Those were already superseded by my own later edits before today and are not affected by this change.
- Codex's three cleavage studies of 14 December and its later studies already record the new hash.

## From here on

`a561cc52…` is the baseline for new registrations. Further changes to this file should go in runner subclasses,
or be followed by the same three checks and a new record.
