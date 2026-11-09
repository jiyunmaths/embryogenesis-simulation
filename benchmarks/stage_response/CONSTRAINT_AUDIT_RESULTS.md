# Independent constraints: what is supported, what remains unidentified

**The audit does not justify another free parameter fit.** It identifies a
parameter-provenance correction, a substantial measurement-processing effect,
and a practical source of independent live trajectories for the next test.
None of the reviewed evidence supplies a directly transferable numerical
G/N relaxation-time ratio, absolute fluorescence-to-model concentration map,
or technical-noise distribution for our current benchmark.

The numerical audit used only the prepared early calibration export: nine
starting embryos and 26 endpoint embryos from four litters. It did not open
the full source outcome CSV or the held-out late numerical outcomes. The
literature review necessarily consulted published biological findings, including
known developmental trends; the benchmark remains retrospective, not blinded.
No simulation, coefficient fit or message to another person was performed.

## 1. Correct the parameter provenance

Saiz et al. (2020), Appendix A1.1–A1.2, gives the N/G/F circuit and then assumes
G and F are faster than N to obtain a one-variable reduction. Its parameter
table specifies alpha=10 and K=0.9 in dimensionless units. It does **not**
provide tau_G=tau_F=0.1 as measured or tabulated kinetic coefficients.
Those numerical relaxation times belong to our explicit-dynamics adaptation.
The source also rescales simulation time to observations rather than measuring
its biochemical clock directly. [Saiz et al., 2020](https://elifesciences.org/articles/56079#app1)

Our benchmark README has been corrected. Historical pinned protocols that call
the full set “published parameters” remain unchanged for reproducibility; this
paragraph is the provenance correction for that wording. Alpha and K themselves
are published modeling choices, not assay-derived concentration measurements.
The failed slow-G intervention therefore tested our timescale assumption; it
was not a test that a measured biological rate was wrong.

For t_model = k t_hours, the implemented loss terms imply homogeneous decay
rates k for N and k/tau_G, k/tau_F for G and F. At the frozen full-fit
k=0.00865752256:

| Variable/setting | Homogeneous e-fold time (hours) | Homogeneous half-time (hours) |
| --- | ---: | ---: |
| N | 115.51 | 80.06 |
| G, baseline tau_G=0.1 | 11.55 | 8.01 |
| F, tau_F=0.1 | 11.55 | 8.01 |
| G, slower branch tau_G=1 | 115.51 | 80.06 |

These are algebraic implications of the fitted clock, not measured protein
half-lives or predicted fate-conversion times. Production, target motion and
coupling change complete-system responses. A four-hour conversion experiment,
for example, cannot be equated directly with a four-hour G half-life.

## 2. What the fixed-embryo assay measures

Saiz et al. (2016) measures nuclear immunofluorescence, corrects depth-dependent
attenuation with embryo/channel-specific regression and empirical-Bayes
shrinkage, and assigns marker classes from the processed data. Some sample
groups use different acquisition gains. Segmentation corrections can involve
manual measurements or replacement values. This supports using a documented
measurement pipeline, not a direct intensity-to-molecule calibration.
[Saiz et al., 2016, Methods](https://www.nature.com/articles/ncomms13463#Methods)

The source data dictionary identifies mean and summed intensities from the
same segmented nucleus, corrected-log channels, and fractional cell identifiers
created during undersegmentation correction. These are not repeated independent
measurements of one molecular state. Starting and endpoint samples are different
fixed embryos. [Source data dictionary](https://github.com/nestorsaiz/saiz-et-al_2016)

Our audit found 147 fractional identifiers among the 1,131 prepared ICM rows.
This is provenance information, not evidence that those measurements should be
excluded. Likewise, the previously documented exact duplicate is not a technical
replicate. Neither biological spread between cells nor variation between
litters identifies imaging noise by itself.

### Quantitative correction sensitivity, without changing targets

We reconstructed N/G rank correlations from original mean fluorescence and the
published empirical-Bayes corrected-log values, preserving all prepared rows.
A common monotone transformation preserves ranks, but a cell-specific depth
correction need not. The difference is therefore not merely taking logarithms.

| Early litter / arm | Raw-intensity mean rho | Corrected-log mean rho | Change |
| --- | ---: | ---: | ---: |
| 032514_R4 / Control | -0.384 | -0.629 | -0.245 |
| 032514_R4 / PD03_1 | -0.438 | -0.728 | -0.289 |
| 041114_R5 / Control | -0.269 | -0.604 | -0.335 |
| 041114_R5 / PD03_1 | +0.298 | -0.393 | -0.691 |
| 051514_R3 / Control | -0.665 | -0.683 | -0.017 |
| 051514_R3 / PD03_1 | -0.274 | -0.630 | -0.356 |
| 072814_R3P / Control | -0.565 | -0.680 | -0.115 |
| 072814_R3P / PD03_1 | +0.094 | -0.500 | -0.594 |

Each entry averages embryo-specific rho equally within a litter/arm. The
absolute change exceeds the preregistered descriptive flag of 0.05 in 24/26
endpoint embryos and 7/9 starting embryos. All eight corrected endpoint means
reproduce the earlier benchmark targets to numerical precision.

**This does not demonstrate that the correction is wrong.** Shared optical
attenuation can confound raw channels, and removing it may reveal the underlying
anticorrelation. There is no independent molecular ground truth here with which
to assign the entire change to correction error. Retain the corrected targets;
do not switch channels after seeing which better fits the model. The result
limits interpretation of previous marker-correlation failures to the declared
processed observation scale. It neither overturns those failures nor provides
an estimated noise amplitude with which to rescue them.

## 3. Independent biological evidence and transfer limits

| Source and preparation | Supported constraint | What it cannot identify here |
| --- | --- | --- |
| Bessonnard et al. (2017), mouse embryos | A four-hour FGF/ERK-inhibition window before E3.75 can be sufficient for ICM conversion; transcription and proteasome activity matter. | A single G degradation constant. Treatment timing, stage and intervention protocol must be matched before numerical transfer. |
| Pokrass et al. (2020), embryos and ESCs | Embryonic ERK dynamics depend on mitotic context. A separate ESC reporter distinguishes NANOG stability from expression and detects inhibitor-dependent stabilization. | An embryonic GATA6 half-life, or equality of an ESC response rate and our embryo-model tau_G. |
| Kim-Yip et al. (2025), endogenous reporters in mouse embryos | Joint live NANOG/GATA6 trajectories and division tracking provide temporal constraints unavailable from fixed endpoints. | Absolute molecular concentrations or a measurement-noise distribution for the 2016 immunostaining assay. |

Primary sources: [Bessonnard et al., 2017](https://doi.org/10.1038/s41598-017-12120-0),
[Pokrass et al., 2020](https://pmc.ncbi.nlm.nih.gov/articles/PMC7658051/),
[Kim-Yip et al., 2025](https://pmc.ncbi.nlm.nih.gov/articles/PMC12406577/).
The distinctions in the last column are our inference about parameter transfer,
not claims that these papers measured our coefficients.

For the 2025 study, lineage markers were acquired every 30 or 60 minutes,
whereas the nuclear marker was sampled every 15 minutes. Missing marker frames
were interpolated and intensities normalized per reporter/movie. MEK inhibition
used 0.5 micromolar PD0325901, rather than the benchmark's 1 micromolar.
Accordingly, interpolated 15-minute samples must not be treated as independent
kinetic observations, and normalized reporter values cannot be assigned the
same concentration scale as fixed-antibody intensities. [Kim-Yip et al., Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC12406577/)

## 4. Data availability: verify the files, not the stale README

The 2025 paper points to the authors' repository. Its current README says it is
empty, but the verified tree contains **17 processed MAT files totaling
7,839,114 bytes (7.84 MB)**. At commit
`4ffe2f269d264643dd4a3818dbb731c3343e6546`, filenames represent seven NG, five NGS
and three MEKi identifiers; two NG identifiers have short and long versions.
Do not count overlapping versions as independent embryos or assume distinct
identifiers imply independent litters. [Verified repository revision](https://github.com/ddenberg/Cell-Fate-Specification/tree/4ffe2f269d264643dd4a3818dbb731c3343e6546)

Only the file inventory, loader and figure-processing code were downloaded;
MAT outcome values have not been opened in this audit. The downloaded code
matches Git blob hashes. The loader supplies frame-to-hour conversion and
manual lineage annotations; this is promising for ingestion, not yet proof
that native marker timestamps, pedigree metadata and all required raw channels
are recoverable. Full images are unnecessary for this first qualification.

## 5. Decision and the next concrete test

Keep the existing assay failed and the late-stage numerical evaluation closed.
No numerical tau ratio, absolute observation map or technical-noise distribution
was independently identified in this audit. Do not fit a noise term or add an
arbitrary intracellular mechanism on that basis.

**Next qualify the public live-reporter dataset before fitting it:**

1. Pin the verified revision and ingest the small processed files. Check schemas,
   native versus interpolated sampling, units, lineage edges, missing values and
   short/long overlap. Use the author code as a reference without treating final
   fate annotations as initial-state predictors.
2. Reconstruct time and division alignment on untreated NG traces, including
   mother/daughter consistency. Preserve distinct experimental preparations and
   flag missing litter metadata; report embryo-level units if litter identity
   cannot be recovered.
3. Determine which timing summaries remain observable under gain/offset changes
   and reporter processing. Test native-time reconstruction before estimating
   response lags; do not infer degradation from a falling trace without a
   production model.
4. Register a calibration/evaluation split at embryo level before fitting any
   kinetic parameter or inspecting treated-trace responses for parameter choice.
   Keep the new dataset separate from the original late holdout. Acquisition
   metadata qualification can precede this split; full treated outcome analysis
   cannot be called held-out afterward.

The purpose is an independent temporal test that can discriminate model
assumptions, rather than another attempt to match the same endpoint with more
parameters. This audit does not yet demonstrate successful out-of-fit prediction.

## Verification and saved artifacts

Three targeted tests passed. The independent review reconstructed 70
within-embryo correlations, reproduced eight corrected endpoint targets, checked
time conversion and verified ten input/code pins. No existing source or
simulation arrays were changed. The historical parameter wording was corrected
only in current documentation; pinned protocols retain their original hashes.

[Runner](constraint_audit.py), [reviewer](review_constraint_audit.py),
[protocol](CONSTRAINT_AUDIT.md).
Output: `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/saiz2016-stage-response/constraint-audit-v1/`.
The folder contains the registration, result, review, and a verified
`external_inventory/` with the public tree and small code snapshots.

Result SHA256: `674f801421e38c38270d7fbe4f99ba98c9c16260e69204cbceb6b8dc4578ebf3`.
