# Live-reporter acquisition and schema assessment

Date: 2026-11-08. **Historical acquisition result: acquisition passed; trajectory qualification was blocked.**
The subsequent [isolated Python reader test](LIVE_REPORTER_PYTHON_READER_RESULTS.md)
resolved extraction and passed internal lineage/export checks. The original
blocked inspection artifacts below remain unchanged.
This follows the [registered protocol](LIVE_REPORTER_QUALIFICATION.md) and
[independent-constraint audit](CONSTRAINT_AUDIT_RESULTS.md). No kinetic fitting
or new biological simulation was performed.

## What was verified

At [source revision 4ffe2f2](https://github.com/ddenberg/Cell-Fate-Specification/tree/4ffe2f269d264643dd4a3818dbb731c3343e6546),
downloaded nine untreated NG MAT files totaling 4,849,724 bytes, plus 29 small
author code/license/readme files. All 38 files pass byte-count, Git blob SHA1
and SHA256 checks. Final read-only verification rehashed all downloads and
11 registered input pins. The nine MAT files represent **seven untreated
identifiers**, including short/long versions of NG-1 and NG-2. These are not
nine independent embryos; litter membership remains unidentified.

All nine files are readable MAT containers containing an `MCOS graph` object
named `G_based_on_nn`. SciPy 1.16.3 exposes it as `MatlabOpaque`, without usable
node/edge tables. The initial `whosmat` metadata call failed with
`'NoneType' object is not iterable`; that failure is preserved in `schema.json`.
A separate `loadmat` inspection reads the container successfully. This is a
reader limitation, not evidence of corrupted source files.

MATLAB and Octave were absent from PATH and the standard installation locations
checked. The user subsequently confirmed that MATLAB is not installed on this
machine. These are MATLAB v5
containers, so switching to an HDF5/v7.3 reader is not the indicated solution.
See the official [SciPy reader documentation](https://docs.scipy.org/doc/scipy/reference/generated/scipy.io.loadmat.html)
and [MATLAB graph documentation](https://www.mathworks.com/help/matlab/ref/graph.html).

## Scientific gates still unresolved

| Gate | Current result |
| --- | --- |
| Acquisition and source integrity | Pass |
| Native reporter sampling versus interpolation | Not assessable from exposed fields |
| Lineage integrity, divisions and missing frames | Not assessable |
| NG-1/NG-2 short/long node overlap | Not assessable |
| Untreated reporter trajectory reconstruction | Not assessable |
| Kinetic fitting or evaluation split | Not started |

Reading author code establishes a 0.25-hour **stored frame grid**, not native
marker sampling. The paper describes 30/60-minute marker acquisition and
interpolation onto the 15-minute nuclear grid. A native-sample mask has not
been located or ruled out inside the opaque objects. Do not treat every stored
frame as an independent marker measurement.

The loader includes manually annotated final ICM cells and EPI1 labels. Selecting
trajectories by final ICM membership would be future-informed selection; those
labels cannot serve as initial predictors. The graph traversal helpers also
make ancestry/path assumptions that still require checking against actual nodes
and edges. Helpers were inspected, not executed.

## Prepared conversion and validation

[`export_live_reporter_plain.m`](export_live_reporter_plain.m) is prepared but
**has not run**. It restricts conversion to the nine pinned untreated files,
verifies source hashes, preserves supported node/edge columns, resolves edge
endpoints to indices, writes plain v7 structures and checks the saved payload
round-trip. Unsupported column types stop conversion rather than silently being
dropped. It requires MATLAB graph/table support and a JVM; its MATLAB code still
needs runtime verification.

The Python reader/validator in [`live_reporter_plain.py`](live_reporter_plain.py)
has eight passing synthetic tests. They exercise the plain-array contract,
duplicate IDs/edges, invalid endpoints, same-frame links and multiple parents;
gaps and missing reporter values remain visible. These tests do **not** establish
real-dataset lineage integrity, native sampling or successful MATLAB conversion.

With a suitable MATLAB runtime, add this benchmark directory to its path and call:

```matlab
export_live_reporter_plain( ...
  '/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/saiz2016-stage-response/live-reporter-qualification-v1/source', ...
  '/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/saiz2016-stage-response/live-reporter-qualification-v1/plain-v1')
```

The destination must not exist. Next validate the real exports, reconstruct
untreated trajectories, compare overlapping versions and establish native-sample
provenance. A separate embryo-level split must be registered before fitting or
treated-response analysis. If no graph-capable runtime is available, plain
node/edge exports from the authors are the alternative; no author was contacted.

No treated MEKi arrays or NGS arrays were downloaded/opened. Original late-stage
evaluation outcomes remain unopened. No software installation, license use or
production-model change occurred. No job remains active for this test.

## Follow-up: route without MATLAB

Following the user's confirmation, a documentation-only search identified
[`mat-io`](https://github.com/foreverallama/matio) as a candidate: it documents
MAT v7 reading and access to MCOS property maps, including table conversion.
It has not been installed or tested on these files; generic MCOS support does
not establish correct reconstruction of this particular graph serialization.
The separate [`mcos-decoder`](https://github.com/bozdemir/mcos-decoder) package
documents groundTruth bounding-box extraction only, so it is not a demonstrated
graph reader for this dataset.

Next evaluate a pinned `mat-io` version in an isolated reader environment before
resorting to external plain-array exports. Require explicit node/edge property
mapping, source integrity, lineage checks and overlap comparisons; parsing
success alone is not scientific qualification. Preserve the original blocked
inspection result and register any new extraction attempt separately. No package
installation or execution was performed in this documentation follow-up.

## Artifacts

Data root: `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/saiz2016-stage-response/live-reporter-qualification-v1/`.
Acquisition pins, manifest, initial metadata failure, inspection pins and current
assessment are retained in `registration.json`, `download_manifest.json`,
`schema.json`, `inspection_registration.json` and `result.json` respectively.
Final verification SHA256 of `result.json`:
`535cf1ca2ad159a42286a416f3bb22abf0be50f54cff3c8bc23bc8f1ea2e98df`.
