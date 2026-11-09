# Isolated Python MCOS reader qualification

Follow-up to the preserved live-reporter acquisition test, authorized by the
user's request to perform the proposed reader test after confirming MATLAB is
unavailable. The earlier no-install acquisition scope remains historical; this
separate test allows an isolated reader environment only. Do not modify the
production simulation environment or previously pinned inputs/results.

Use mat-io 1.0.2 (CPython 3.12 Linux wheel SHA256
b40d22dc6f06eda471ddf52d4876677cb4d5ca3faeb8b7f901f940cd95b42471).
Record dependencies and download hashes. Read only the nine previously acquired,
hash-verified untreated NG files. Never execute author MATLAB scripts. Keep NGS,
MEKi and original late evaluation outcomes closed. No fitting or simulations.

First inspect explicit MCOS properties and table metadata. Stop graph extraction
if node order or edge endpoint encoding cannot be justified from those fields.
Do not guess topology from array proximity. Preserve all available node columns
and report unsupported fields. For an extractable graph, cross-check raw MCOS
properties against the reader's table conversion, export to a plain array
container, and check exact round-trip values including NaNs. This is an internal
consistency check, not independent agreement with MATLAB.

Run the existing unique-ID, endpoint, frame, ancestry and gap validator without
relaxing its gates. Retain individual file failures rather than repairing or
excluding them. Inspect missingness and native-sample metadata; interpolation
must not be counted as native observation. Compare short/long versions by shared
IDs and edges, keeping each pair one embryo identifier. Record counts/differences,
not a presumed prefix relationship.

Report parsing, structural validation and scientific usability separately. If
possible reconstruct untreated traces from actual graph paths using the author's
normalized reporter fields. Descriptive path reconstruction does not establish
independent observations, reporter-to-concentration calibration, or kinetic
identifiability. If native sampling remains unknown, kinetic fitting stays
unqualified. Stop with an assessment and a concrete next step.
