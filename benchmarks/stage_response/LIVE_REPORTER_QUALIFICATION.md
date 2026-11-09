# Live NANOG/GATA6 dataset qualification, before kinetic fitting

Use the author repository `ddenberg/Cell-Fate-Specification` pinned at
`4ffe2f269d264643dd4a3818dbb731c3343e6546`, using the inventory verified by the
independent-constraint audit. Start with all nine NG MAT files (seven untreated
embryo identifiers, with short/long versions for NG-1 and NG-2). Exclude NGS and
MEKi MAT files at this stage. Download only those files and the small author
MATLAB helper scripts; do not execute downloaded code or fetch microscopy images.
Verify Git blob identifiers and record SHA256 checksums. Original Saiz 2016 late
outcomes remain unopened. No kinetic fitting, simulated intervention, fate
classifier training or treated-trace scoring belongs to this test.

Qualify storage/schema first. Inspect public MAT variables and whether graph
nodes/edges, frame IDs, reporter values and native-observation masks can be read
without loss. MATLAB opaque objects are not numerical arrays; never infer
unreadable graph topology from storage order. If exact extraction is blocked,
record the blocker and preserve files rather than inventing a converted dataset.

For readable graphs, check unique node IDs, finite reporter values, frame
consistency, edge endpoints, forward-time acyclicity, parent and daughter counts,
and gaps. Count track segments, divisions and missingness per embryo. Do not
silently repair ancestry or drop failures. Verify the author's quarter-hour
nuclear time grid and distinguish it from native 30/60-minute reporter sampling.
An interpolated trace is not a set of independent native observations. If the
file/code does not identify the native frame mask, mark physical response-rate
inference unqualified, even if plots can be reconstructed.

Compare NG-1 and NG-2 short/long versions using shared node identifiers and
reported fields. Quantify exact agreement and differences; do not assume the
short version is a prefix of the long one or count them as independent embryos.
Do not use final fate labels as initial predictors. Manual final-ICM annotations
may support a descriptive reconstruction but introduce future-information
selection and must be identified. No inference of independent litters from
embryo names alone.

When available, reconstruct untreated reporter traces and division alignment
from native fields, matching author formulas. Report numerical reconstruction
separately from biological interpretability. Normalize only for visualization;
do not equate fluorescence and model concentration. Before subsequent fitting,
register an embryo-level calibration/evaluation split with overlapping versions
kept together. Metadata/schema checks may use all untreated files; any inspected
summary used to select a model is developmental information, not blind validation.

Stop after a reproducible qualification report with explicit pass/fail/not
assessable gates and a concrete next action. No automatic software installation,
MATLAB license use, author contact, arbitrary smoothing, or simulation sweep.
