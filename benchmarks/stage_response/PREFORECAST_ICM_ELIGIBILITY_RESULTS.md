# Preforecast ICM membership is not established for the current cohort

Date: 2026-11-08. **The provenance audit is complete, but no usable preforecast
ICM annotation was verified for the 201 development events.** This does not mean
there are zero ICM cells. Their compartment membership at the required forecast
times remains unknown under the qualification rule. Keep the all-lineage
fluorescence benchmark; do not relabel it as an ICM-specific model test.

[Audit contract](PREFORECAST_ICM_ELIGIBILITY.md),
[annotation/data specification](PREFORECAST_ICM_ANNOTATION_REQUEST.md).

## Source evidence

The pinned MATLAB trace helper explicitly sets `Traces.ICM_flag` by comparing
terminal node IDs with `final_ICM_names`. The plotter applies that flag to the
entire ancestral trace. Thus it indicates eventual ICM contribution, not measured
compartment occupancy of each earlier cell. The reverse-propagation helper also
traverses from labeled nodes toward their ancestors. These are legitimate
retrospective lineage-analysis operations; they are not appropriate substitutes
for a forecast-time eligibility measurement.
[Trace helper, pinned revision](https://github.com/ddenberg/Cell-Fate-Specification/blob/4ffe2f269d264643dd4a3818dbb731c3343e6546/utils/compute_Traces.m),
[plotter](https://github.com/ddenberg/Cell-Fate-Specification/blob/4ffe2f269d264643dd4a3818dbb731c3343e6546/plots/plot_overlaid_ICM_traces.m).

The paper describes manual ICM/TE identification using position and reporter
signal. Its availability statement offers data and reanalysis information on
request. Neither statement establishes a timestamped, future-independent ICM
annotation for our forecast mothers.
[Kim-Yip et al., Methods and resource availability](https://pmc.ncbi.nlm.nih.gov/articles/PMC12406577/).

The complete pinned repository inventory contains additional annotation candidates.
We checked the code that uses them rather than assuming they were absent:

| Candidate | Verified provenance | Decision for NG-2/4/5/7 |
| --- | --- | --- |
| MATLAB `final_ICM_names` | Terminal membership is applied to whole traces | Reject as preforecast occupancy evidence |
| `sox2_vs_nanog/stack10s/ICM_at_frame_124.csv` | Named frame-specific annotation; optional Python code traces it to terminal descendants | Recording crosswalk and information used for annotation unverified; no transfer |
| `sox2_vs_nanog/stack10t/ICM IDs.docx` | Adjacent MAT file has exactly the same Git blob as NGS-2 | Outside the selected NG development cohort; annotation contents not inspected |
| Separate `phenotypes.csv` files | Python code consumes called phenotypes for lineage grouping | Filename/code do not establish contemporaneous ICM membership; values not opened |
| Development node columns | Reporters, centroids and node IDs; no current-frame ICM field | Insufficient to qualify membership |

The intermediate annotation code is disabled by default. If enabled, its
frame-specific input may be useful for an appropriately matched later task;
the presence of downstream terminal tracing does not invalidate the original
annotation itself. What is missing here is verified recording identity, timing
and evidence that the call did not use later images. We did not inspect its cell
assignments, use final fates, or expand into the NGS cohort.

No full image stacks with the searched microscopy extensions occur in the pinned
Git tree. This is an inventory statement about that revision, not evidence that
the authors lack images or that no external repository could contain them. The
stale repository README is not used as an availability verdict. New inspection
was limited to code, inventory, saved schema metadata and event identifiers.

## Concrete annotation worklist

Created a blank record for each existing forecast mother, preserving exact node
IDs and frames from the frozen event ledgers. No cell was assigned a new label.

| Development recording | Candidate mothers | Forecast-frame range |
| --- | ---: | ---: |
| NG-2, t1–202 | 64 | 39–194 |
| NG-4, t1–160 | 22 | 12–149 |
| NG-5, t1–176 | 61 | 13–168 |
| NG-7, t1–136 | 54 | 30–126 |
| Total | **201** | |

All 201 template labels are `unknown`. **Zero verified annotations is a
coverage limitation, not a biological count.** The worklist is an annotation
request artifact, not a result table. Existing retrospective complete-track
selection remains; resolving compartment eligibility alone would not make this
a fully prospective sample.

The validation helper distinguishes a provenance-qualified TE observation from
an eligible ICM observation and rejects unknown or unverified calls. It requires
the matching recording, node and forecast frame, current-frame image evidence,
no images after the forecast, a verified identity mapping and biological review.
This is a check of declarations, not automated validation of the images or the
annotator's blinding. Older annotations and inherited labels require a separately
justified persistence model and are not silently accepted.

## Decision

This closes the current source audit. The next input needed is a verified
current-frame annotation table or suitable development-only image data and
their node mapping. A concrete request/annotation specification is prepared;
no message has been sent. Do not run another GRN fit on terminal-selected cells
or invent a centroid threshold to bypass this missing information.

Once annotations are available, review their provenance and uncertainty,
register the eligible cohort, and recompute constant continuation on exactly
those events. Then specify prehistory-only model initialization. If such
annotations cannot be obtained, this dataset can continue to support all-cell
empirical fluorescence forecasting, while an ICM-specific mechanistic test
requires another suitable dataset or an explicitly different model scope.

## Verification and artifacts

Fifteen synthetic provenance-gate tests pass. They cover future-image leakage,
terminal/inherited labels, wrong recording/node, stale annotations, unknown
compartments and missing evidence/review. Eight source files match their pinned
Git blobs; 22 input hashes pass. All 201 worklist identifiers/frames were
reconstructed against the original ledgers, then output/input hashes were
rechecked separately. This is software/provenance verification, **not an
independent biological annotation review**.

Data root:
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/saiz2016-stage-response/icm-eligibility-audit-v1/`.
Contains registration, result/review, the blank `annotation_worklist.json`, and
two verified author-code snapshots with their download manifest. The result hash:
`fac7043bce2bbaec61b83e2f59fc2e80d6464cebf4b3f77f66879a5294136013`.

No fluorescence arrays, phenotype/ICM annotation data files, treated outcomes or
reserved arrays were opened. Source code contains terminal annotation literals;
their assignments were not extracted or applied. No new empirical scores,
kinetic fits, cohort selections or GPU runs were produced. No job remains active
from this task.
