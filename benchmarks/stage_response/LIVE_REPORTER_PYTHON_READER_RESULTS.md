# Python live-reporter reader: extraction passed, kinetic fitting not yet qualified

Date: 2026-11-08. The MATLAB installation blocker is resolved for **processed-data
extraction**. All nine untreated NG files (seven identifiers, with two short/long
pairs) pass structural and saved-array consistency checks. This is neither an
independent MATLAB comparison nor biological validation of our model.

[Protocol](LIVE_REPORTER_PYTHON_READER.md),
[earlier acquisition assessment](LIVE_REPORTER_QUALIFICATION_RESULTS.md).

## Reader and verification

Used [mat-io 1.0.2](https://github.com/foreverallama/matio) in a temporary venv,
with pandas 2.3.3 and h5py 3.15.1 installed there. Existing NumPy 2.4.0 and SciPy
1.16.3 were inherited read-only. Wheel hashes, dependency versions and input
hashes are recorded. The production environment was unchanged.

The explicit `NodeProperties` table provides column names, row count and data.
Raw MCOS columns match the reader's converted table exactly. Graph connectivity
comes from named `Underlying.Ir` and `Underlying.Jc` arrays, interpreted as
zero-based compressed sparse adjacency. This interpretation is supported by
pointer bounds, symmetric reciprocal entries, absence of duplicate/self edges,
exact agreement with the separately stored edge-table row count, and temporal
lineage consistency. See MathWorks' [Ir](https://www.mathworks.com/help/matlab/apiref/mxgetir.html)
and [Jc](https://www.mathworks.com/help/matlab/apiref/mxgetjc.html) descriptions;
those document sparse-array conventions, not an independent specification of
this internal graph class. Do not generalize this decoder to arbitrary graphs.

All available node columns and original connectivity arrays are retained in
plain NPZ files without object pickles. Every saved value round-trips exactly,
including NaNs. The reader's empty converted edge table loses its row count;
we therefore use and verify the raw table's `nrows` metadata instead. No
edge attributes exist in these nine files.

The first extraction attempt failed on all files because the converted `Name`
column contained singleton string arrays rather than scalar strings. Its result
and pinned source are preserved. Version 2 unwraps those singleton strings
explicitly and rejects ambiguous/nontext names. No scientific gate was relaxed.
**23 tests pass**, including malformed connectivity and string-container cases.

A separate saved-array audit uses SciPy sparse matrices, connected components
and breadth-first predecessor trees. It verifies 630 final-frame ancestry paths
across the nine files, rehashes 38 downloads, 42 registered input-pin entries and
18 exports. These paths share ancestors and include overlapping recordings;
**630 is not an independent sample size**. The audit is independent of the
extraction path-walker, but still starts from the same reader's decoded arrays.

## What the recovered data show

| Recording | Node observations | Edges | Root lineages | Division nodes | Final-frame paths | Raw N/G spacing |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| NG-1 short | 5,855 | 5,842 | 13 | 58 | 70 | 60 min |
| NG-1 long | 11,126 | 11,113 | 13 | 101 | 92 | 60 min |
| NG-2 short | 5,303 | 5,295 | 8 | 57 | 65 | 30 min |
| NG-2 long | 6,513 | 6,505 | 8 | 65 | 66 | 30 min |
| NG-3 | 5,967 | 5,956 | 11 | 55 | 66 | 30 min |
| NG-4 | 5,316 | 5,307 | 9 | 56 | 56 | 30 min |
| NG-5 | 5,713 | 5,705 | 8 | 65 | 71 | 60 min |
| NG-6 | 3,099 | 3,083 | 16 | 51 | 67 | 60 min |
| NG-7 | 5,251 | 5,235 | 16 | 64 | 77 | 60 min |

Nodes here are cell observations at particular frames, not distinct cells.
All graphs have unique IDs, no multiple parents, at most two daughters and
no gaps in their temporal edges. Every final-frame path reaches the first
recorded frame with a node at each intervening frame. Some tracks terminate
before the last frame; these are retained and are not assumed to be cell death.
Early-terminal counts are 1/22 for NG-1 short/long, 0/7 for NG-2, and
0, 9, 2, 0, 3 for NG-3 through NG-7.

### Raw observations can be separated from interpolation

Finite `Nanog_raw` and `Gata6_raw` values occur every two or four steps on the
15-minute stored grid, matching the paper's reported 30/60-minute marker
sampling. Their masks coincide. Raw values equal the interpolated values exactly
at those rows. NG-4 has 16 scheduled node observations missing both markers;
NG-7 has one. These missing entries remain missing. Histone/centroid missingness
is also retained, including 798 entries in NG-2 long.

Thus a **processed raw-value availability mask is recovered**. It is not an
independently verified microscope acquisition log, and raw fluorescence is not
an absolute protein concentration. No interpolation frames should be counted as
additional measurements. The NG-6 file also contains Sox2 columns; they were
preserved but not used in the N/G assay. Its reporter-preparation metadata should
be checked before combining records. No NGS-named or MEKi file was opened.

### Normalization depends on the recording window

Both short files are exact subsets of the long files in node identity, shared
edges, raw/interpolated reporter values and coordinates. However, normalized
values are not all preserved:

| Shared observations | Max GATA6 normalized difference | Max Histone normalized difference | NANOG normalized difference |
| --- | ---: | ---: | ---: |
| NG-1: 5,855 nodes | 0.209840 | 0.203344 | 0 |
| NG-2: 5,303 nodes | 0.141989 | 0.013735 | 0 |

Each normalized channel is reproduced by min–max rescaling its interpolated
values over that file; maximum disagreement is 1.11e-16. Extending the movie
changes the range and hence earlier normalized values. These differences are
processing effects, not altered biology in the common segment. Future model
fitting must not use full-record normalization as if it were an independent,
time-local concentration measurement or fit-dependent preprocessing.

### Path reconstruction exposes a boundary convention

Normalized reporter and angle trajectories were reconstructed without a final
ICM filter, using `atan(Nanog_norm / (Gata6_norm + 0.01))` as in the author's
helper. Ancestral observations are shared across descendant paths and must be
counted once for inference.

The author's degree-three division shortcut misses divisions at the first
recorded frame when a root already has two daughters: node `024_008` in NG-1
(both versions), and `001_003`, `001_007`, `001_008` in NG-3. Our division flag
uses two forward-time children. The audit records this discrepancy explicitly;
we do not claim bitwise replication of the author's division flags. No internal
timepoint discrepancy was found. The audit initially asserted equality of the
two conventions and failed; replacing that assertion with separate checks of
both definitions preserved the discrepancy rather than altering the data.

Follow-up clarification: the author's `load_dataset.m` manually adds these
first-frame nodes for **stage annotation**. The separate `traverse_tree.m`
helper still uses degree three for its per-trace flags. Thus the discrepancy
does not mean the complete author pipeline omitted the divisions. The subsequent
[raw division benchmark](RAW_DIVISION_BENCHMARK_RESULTS.md) records this distinction.

## Decision and next test

The extraction route is usable for descriptive analysis of the processed data.
Kinetic fitting remains **not started and not qualified**. Absolute scale,
measurement noise, reporter dynamics, preparation comparability and litter
membership are not identified by the extraction checks.

Next register a raw-observation-only, division-aligned descriptive benchmark:
choose one recording per identifier, keep overlap pairs together, establish an
embryo-level calibration/evaluation split before model fitting, and specify a
measurement mapping that does not use future extrema. Resolve reporter metadata
and the first-frame division convention before estimating response times. Treat
previously inspected schema/normalization summaries as development information,
not blind validation. This can constrain which temporal observables are usable
without returning to a broad parameter sweep.

No kinetics were fitted, treated outcomes inspected, original late evaluation
outcomes opened, or simulation backend changed. No job remains running.

## Reproduction and artifacts

Implementation: `probe_live_reporter_matio.py`, `live_reporter_matio_v2.py`,
`run_live_reporter_matio_v2.py`, `review_live_reporter_matio.py` in this directory.
The v1 extraction source/result is retained to document the string-adapter failure.
Tests: `tests/test_live_reporter_plain.py`, `tests/test_live_reporter_matio.py`,
`tests/test_live_reporter_matio_v2.py`.

Data root:
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/saiz2016-stage-response/live-reporter-python-reader-v1/`.
`registration.json`, `install-report.json` and `probe.json` record the environment
and schema probe. Accepted internal-consistency results are under `extraction-v2/`:
`extraction_registration.json`, `result.json`, `review.json`, `plain/`, `traces/`.
Runners refuse to overwrite their output registration. Result SHA256:
`8841759d271168dc5c8718f59aba630d3eaa50c61fc6b3abec12b9b14f82c0ee`.
