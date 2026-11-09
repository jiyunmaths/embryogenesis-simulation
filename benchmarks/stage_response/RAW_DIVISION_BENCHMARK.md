# Raw-observation, division-aligned benchmark v1

## Question and scope

Can the processed recordings support a reproducible measurement of reporter
change around division, without interpolated observations, full-movie extrema,
future fate labels or replicated ancestral observations? This is a descriptive
measurement benchmark, not a fit of chemical kinetics or proof of identity.
Register this document, configuration, implementation, tests and input hashes
before executing the new descriptive summaries. Preserve prior reader results.

## Recordings and split

Use the longest available recording for each identifier, based on coverage only:
NG-1 t24–240; NG-2 t1–202; NG-3 t1–162; NG-4 t1–160; NG-5 t1–176;
NG-6 t76–160; NG-7 t1–136. Short versions stay linked to the same identifier and
are not extra replicates. No NGS-named, MEKi or original late-evaluation files.

NG-6 is quarantined from primary summaries pending explanation of its extra
Sox2 columns. The paper identifies it as a dual-reporter cross; file provenance
for those columns remains unresolved. Do not infer genotype from column names.

For the other six identifiers, stratify by the already verified raw sampling
interval (30/60 minutes). In each stratum sort identifiers by ascending SHA256 of
UTF-8 `raw-division-v1|<identifier>`; reserve the first, assign the other two to
development. This gives development NG-2, NG-4, NG-5, NG-7 and evaluation NG-1,
NG-3. The rule uses no new effect estimates. Four development embryos and two
evaluation embryos are small groups; litter membership is unknown.

Only development arrays may be opened in this test. Reserved files may be hashed
for integrity, but no new aligned effect, plot or model score may be computed.
These are reserved for future model evaluation, **not pristine blind data**:
prior schema, sampling, normalization and path checks inspected all recordings.
A future model/scoring protocol must be frozen before evaluating them.

## Acquisition and quality metadata

The paper reports nuclear-mask mean reporter intensity, 15-minute nuclear frames
and 30/60-minute reporter acquisition. It assigns NG-6 to the dual-reporter
cross, and flags focus/orientation problems at NG-3 frames 55–70 and NG-4 frames
80–120. See [Kim-Yip et al., STAR Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC12406577/).

The pinned author loader excludes NG-4 frames 75–125 when finding normalization
extrema. Our conservative quality interval is the union, 75–125 inclusive; for
NG-3 use 55–70. Do not repair these raw values or estimate corrections. Exclude
an event from primary summaries if its complete requested window intersects a
quality interval. Retain it, reasons and available samples in the event ledger.
This rule is metadata-driven and fixed before this benchmark's effect readout.

Author loader manual additions already recover root divisions for stage labels;
its separate trace helper retains the degree-three shortcut. Use two forward-time
children to identify divisions, including first-frame roots, without borrowing
manual final-stage/fate assignments. First-frame divisions lack prehistory and
will fail primary window eligibility, rather than being silently dropped.

## Unique observations and event alignment

The canonical observation table has one row per `(embryo, node ID)`, including
missing raw values and quality flags. Never use `*_interp`, `*_norm`, final-ICM
lists or terminal-cell back-propagation to construct the benchmark. No pooling
of short/long versions. Retain early-terminating tracks without naming their cause.

An event is a mother with two forward-time children. Set elapsed time zero at
the last observed mother frame. The division is bracketed between that frame
and the first daughter frame, normally 15 minutes later; zero is an alignment
convention, not the exact cytokinesis instant. Use physical hours (0.25 per
frame), not lineage-dependent stretched pseudotime.

Follow the mother's own segment backward until its birth/root, excluding its
parent's division node. Follow each immediate daughter's segment forward up to
its next division node or termination, without entering grandchildren. Primary
window: mother's [-2,0] hours and daughters' (0,2] hours. Require the mother
segment and both daughter segments to cover the full requested window. Finite
samples only: at least two mother measurements per channel, and at least one
measurement from each daughter in each bin (0,1] and (1,2] hours. Require positive
mother baseline. Record all failures, missingness and boundary exclusions.

## Measurement mapping and summaries

For event e and marker m, fix baseline B(e,m) as the median of finite mother
raw intensities in [-2,0]. The displayed change for an observed value F is

$$
R_{e,m}(t) = \frac{F_m(t)-B_{e,m}}{B_{e,m}}.
$$

This is relative fluorescence change, not a concentration change. No min–max
normalization, automatic background subtraction, learned threshold, smoothing,
interpolation or inferred degradation constant. B uses only predivision values.
A hypothetical later observation model F = beta + alpha * reporter + noise
needs independent restrictions on offset, gain and reporter response; these
parameters are not fitted here. Relative fluorescence removes a constant
multiplicative gain but not additive background or reporter maturation.

Within each daughter and hour bin take the mean of its finite relative values;
then average the two daughter means equally. Store early, late and late-minus-
early changes for NANOG, GATA6 and Histone. Histone is a descriptive companion,
not a validated correction for optics or cell-cycle effects. Pair a division in
primary N/G summaries only when both channels meet all gates. Histone availability
does not select the N/G cohort. Per-embryo primary summary is the median across
eligible division events; report every embryo separately and an equal-embryo
mean of those medians, with number of contributing embryos. No pooled-cell
p-values, population confidence intervals or biological success threshold.

Event windows can reuse a node across nearby divisions; canonical raw rows remain
unique, and the event-reference ledger records every reuse. Do not treat events,
daughters, frames or shared ancestors as independent replicates. The unit of
reporting is the embryo recording; known related litters would need grouping.

## Gates and next decision

Synthetic tests must reject invalid ancestry and verify baseline causality,
sparse missing observations, first-frame censoring, quality-window intersection,
unequal daughter sampling, gain/background behavior and split/duplicate rules.
A separately coded saved-data audit reconstructs selected rows and all event
summary values from canonical observations and segment IDs; verify source/output
hashes and reserved-file access list. No kinetic or simulation launch follows.

If development events are available, freeze the descriptive benchmark and use
its measurement limitations to design one small training-only observation-model
comparison. First evaluate identifiability and simple predictive baselines;
reserve NG-1/NG-3 until hypotheses, predictions and acceptance criteria are fixed.
If coverage is insufficient, report the fixed-window failure without tuning the
window using the reserved embryos. NG-6 provenance remains a separate question;
no author messages are sent by this task.
