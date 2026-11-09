# First experimental prediction benchmark

**Target:** predict the change in epiblast-marker-positive fraction after
1 micromolar PD0325901 treatment begun at the mouse 90–120-cell stage, using
no response outcomes from that stage for fitting. The >120-cell stage is a
secondary test. This is an ICM regulatory benchmark, not a human-compaction test
or validation of whole-embryo mechanics.

## Why this outcome

[Saiz et al. (2016)](https://pmc.ncbi.nlm.nih.gov/articles/PMC5120222/) supply
single-cell measurements, lineage classifications and litter/treatment metadata.
Their [analysis repository](https://github.com/nestorsaiz/saiz-et-al_2016) allows
embryo-level reanalysis. This challenges the project's identity objective:
retaining a profile under a conflicting signal is more informative than simply
forming two profiles. A lineage marker class alone is not proof of functional
identity. These experiments measure population response, not tracking of the
same cells before and after treatment.

## Split fixed before extracting response summaries

Use the corrected `Regime` column, not the suffix in an experiment identifier:
several litters were retrospectively restaged. Use the author's `Identity.km`
classification, retain DP and DN in the ICM denominator, and never substitute
manual `Identity` when a class is missing. Exact duplicate source rows are kept
in the published-row estimate and removed in a separately reported sensitivity;
conflicting rows with the same embryo/cell ID stop extraction. Preparation found
one exact repeated row in calibration embryo `051514_R3_P2` (cell 7.9). This
source ambiguity must not be silently treated as an independent cell or silently
cleaned away. The published classification pipeline
was applied across the source dataset; this is not a newly blinded measurement
pipeline. Do not refit fluorescence clusters using benchmark outcomes.

- Calibration: R5 (32–64 cells) and R3 (64–90 cells), matched Control/PD03_1
  endpoint litters, plus their available untreated starting littermates.
- Evaluation: R4 (90–120 cells), primary; R6 (>120 cells), secondary. Their
  controls, starting littermates and response outcomes stay out of fitting.
- Exclude from calibration any collection date represented in evaluation.
  Litters without both endpoint arms are recorded but not included in the
  matched-effect estimate. R1, washout experiments and other drugs are excluded
  from this first test; they cannot become replacement targets after a failure.
- Keep actual `Tt_length` (including 20/24/29-hour early experiments), rather
  than substituting nominal regime durations. Total embryo stage is not ICM
  cell count. There is no mapping of 32 simulated ICM cells to a 32-cell embryo.

The preparation command publishes calibration data and evaluation metadata only.
The complete published source remains readable on disk, so this is a procedural
separation, not secure blinding. The published trend and prior exploratory
failures are known. Call the eventual result **retrospective out-of-fit
prediction**, never prospective experimental discovery.

## Measured quantity and scoring

For each embryo, p_EPI = EPI/(EPI + PRE + DP + DN). The primary effect is the
within-litter difference between the mean treated and mean control embryo
fractions, averaged equally across litters. Cells are nested measurements, not
replicates. Report numbers of embryos, litters and collection dates. Bootstrap
whole litters, preserving the two arms; also resample collection dates because
some litters share a date. The small number of clusters limits inference.

Require frozen predictions for every included control and treated embryo before
scoring. They may depend on treatment duration and stage metadata but not on
held-out marker outcomes or endpoint ICM counts. Predict the control as well as
the intervention: subtracting the observed held-out control would leak an outcome.
The scorer refuses altered source or protocol hashes. A new model/version needs
a new prediction file; once evaluated, these data are development feedback and
cannot be described as untouched for subsequent revisions.

Report, separately:

1. Primary effect error <=0.10 in fraction units (10 percentage points), and
   endpoint arm mean errors <=0.10, declared before opening outcomes. This is
   a practical accuracy budget, not an experimentally established equivalence
   margin; show the full errors and intervals.
2. Whether the primary discrepancy's entire 95% litter-bootstrap interval lies
   within +/-0.10; report inconclusive if uncertainty is too broad. Repeat by
   collection date and do not claim population validation from a few clusters.
3. Whether mean absolute effect error across the two stages improves by >=0.05
   over zero-effect, age-independent-response and exposure-duration-only
   baselines. The constant response uses the latest calibration stage R3's mean
   effect; the duration-only baseline is linear least squares on the four
   calibration litter effects versus actual hours, with effects clipped to
   [-1,1]. Improvement is a separate
   test of useful stage prediction, not a condition for numerical correctness.
4. The secondary stage, all intermediate fractions where a valid observation
   model exists, and any failures; no replacement history or tolerance changes.

No successful prediction has been produced yet. An accurate constant baseline
would not establish a mechanistic explanation.

## Calibration work, before releasing evaluation outcomes

Keep full evolving ligand dynamics. Use an ICM-only CPU model first, with no
phase-field mechanics or inferred contact areas. Calibrate a physical time scale,
an effective signaling inhibition at 1 micromolar, untreated initial-state and
measurement mappings using calibration litters only. Use leave-one-litter-out
and collection-date checks inside calibration. A fixed complete-blockade setting
is not an estimated drug-dose response. Do not adopt the exploratory 4-hours per
model-unit assumption as measured calibration.

First try the existing kinetics with one parameter set across early stages.
The published reduced model uses alpha=10 and K=0.9; our explicit-dynamics
adaptation chooses tau_G=tau_F=0.1. The latter are assumptions, not published
measured rates; see the [parameter-provenance audit](CONSTRAINT_AUDIT_RESULTS.md).
Any
refitting must be recorded, bounded and selected on calibration data alone;
freeze the fit specification before optimizing. Propagate uncertainty in initial
conditions, timescale, inhibition and observation thresholds to predictions.
If parameters are nonidentifiable or calibration fails, report this and stop
before evaluating the late data. Only then consider one explicitly documented
intracellular stabilization mechanism, without an imposed fate lock or a
stage-specific coefficient fitted to late outcomes. A candidate must fit the
calibration data before expensive moving or dividing simulations.

This dataset confounds stage with treatment length. Predicting its held-out
outcomes cannot by itself identify intrinsic maturation versus slower responses;
report this even if the model beats the duration baseline. Published statements
about extended-exposure controls without available measurements do not supply
an additional quantitative test.

The immediate deliverable is the qualified data split and a structural baseline
check. It is not permission to tune until the held-out result agrees. Complete
this single benchmark before adding cohorts, mechanics sweeps or new endpoints.

## Structural check of the unchanged model

With perceived signal S=0 at fixed volumes, existing equations give

$$
N_i(t)=\alpha+[N_i(0)-\alpha]e^{-t},\qquad
G_i(t)=G_i(0)e^{-t/\tau_G}.
$$

Thus finite starting differences cannot maintain a G-high state indefinitely
under complete blockade. This holds irrespective of the exchange graph while
ligand itself continues to evolve. It is a limit of the present equations,
not a prediction that 1 micromolar PD0325901 achieves exactly S=0 or that a
finite 15/20-hour experiment has reached this limit. The executable check uses
the existing full-ligand RHS and compares with these exact expressions.

Run from the repository root with the project's Python environment:

```
python benchmarks/stage_response/benchmark.py prepare
python benchmarks/stage_response/benchmark.py structural-check
python benchmarks/stage_response/benchmark.py score --predictions predictions.json
```

Data and generated tables go to the configured data4 benchmark directory.
No GPU job, developmental history or production-model change is needed.

## Preparation status (2026-11-08)

The source is pinned at commit `7d97303703c40fa754c37990fab3049690e57cff`.
Only calibration outcomes have been summarized. The prepared split contains:

| Role | Stage at treatment | Endpoint embryos | Litters | Collection dates |
|---|---|---:|---:|---:|
| Calibration | 32–64 cells | 12 | 2 | 2 |
| Calibration | 64–90 cells | 14 | 2 | 2 |
| Primary evaluation | 90–120 cells | 13 | 3 | 2 |
| Secondary evaluation | >120 cells | 8 | 2 | 2 |

Nine untreated starting littermates are also available within calibration
litters. Two otherwise eligible early litters share evaluation collection dates
and are excluded. One exact duplicate cell row changes the affected calibration
embryo's EPI fraction by 0.00813 on deduplication; both estimates are retained.
All exclusions are saved, including missing matched-control litters.

The full-ligand structural check matches exact N/G trajectories to within
9.83e-10 with Radau and BDF; ligand accounting errors are below 8.54e-16.
This is numerical verification of a limiting case, not a successful prediction.
At preparation, no model had been fitted and no late response score had been
computed. Production solvers and pinned study sources remained unchanged.

## First calibration outcome

The [conditional early calibration](CALIBRATION_RESULTS.md) is complete and
fails the training and omitted-litter accuracy criteria. It also exposes flaws
in the intensity-to-state conversion and soft classification rule, so it is not
a clean rejection of the regulatory mechanism. Two full-trajectory reference
comparisons fail, while the candidate's endpoint-fraction rejections reproduce
with independent solvers. All late response outcomes remain unused.

The [bounded observation-bridge test](OBSERVATION_BRIDGE_RESULTS.md) now passes
starting-sample label reconstruction and omitted-litter transfer: maximum
fraction error 1.92 percentage points and balanced accuracy 99.72%. Nine bounded
mappings preserve the labels but give different concentrations; no absolute
scale or cultured endpoint mapping is identified. This motivated the subsequent
conditional early time/drug calibration reported below, with uncertainty explicit.
Do not carry the old fitted clock or drug strength forward as biological measurements.
With only two primary evaluation collection dates, even a later successful
result would be pilot evidence requiring an independent dataset.

## Bounded response outcome

The [new early response calibration](BOUNDED_RESPONSE_RESULTS.md) has completed
with all nine bounded mapping families. Numerical endpoint checks pass; the
training, omitted-litter and sensitivity gates fail. Omitted-litter effect MAE
is 26.31 percentage points, worse than the duration-only baseline's 13.78.
Raising the endpoint N threshold by 10% moves one fitted fraction by 54.38
points. This motivated the cultured endpoint observation check below.
This failure does not prove that every continuous
parameterization of the circuit fails; the registered grid and observation
assumptions bound the claim. All late outcomes remain unused.

## Endpoint marker classification

The [control-trained endpoint marker check](ENDPOINT_OBSERVATION_RESULTS.md)
passes held-litter binary criteria: 98.81% balanced accuracy in controls and
96.59% in treated embryos, with maximum litter arm/effect error 4.30 percentage
points. A joint two-marker centroid comparator also passes. These methods
classify measured profiles; they do not predict responses from initial states.
The classes are reproducible, while absolute model concentration cuts remain
unidentified. Close the classifier audit. The late outcomes stay closed.

## Joint-marker structure

The [frozen joint-marker check](JOINT_MARKER_RESULTS.md) finds perfect inverse
ordering in the model (rho=-1) versus weaker experimental associations. Seven
evaluable litter/arm comparisons all exceed the registered discrepancy budget;
one treated comparison is inconclusive because of near-ties. The registered
global status remains inconclusive. Equal-cell-count sensitivity preserves the
seven discrepancies. This is a structural limitation of the deterministic
shared-ligand assay, with technical noise uncalibrated, not an automatic rejection
of the full spatial model. The [completed transient feasibility test](TRANSIENT_FEASIBILITY_RESULTS.md)
now refines clock/reception and includes earlier transients. None of 119,070
full-data candidates satisfies the joint constraints; all four omitted-litter
fits fail despite qualified reference trajectories. Omitted effect MAE improves
to 11.62 percentage points versus 13.78 for the duration baseline, which does
not clear the individual error gates. Rank is now a fitting target. The
[completed saved-data diagnostic](TRANSIENT_DIAGNOSTIC_RESULTS.md) finds a
within-litter conflict in two of four litters even with independent sampled
parameters. G remains substantially transient, and loss of rank agreement
does not explain every failing litter. The [fixed-setting G-response intervention](G_RESPONSE_INTERVENTION_RESULTS.md)
now shows that slower G improves seven of eight correlation comparisons but
worsens every fraction comparison. The joint discrepancy rises from 1.7845 to
8.1161 despite passing numerical gates. The [completed constraint audit](CONSTRAINT_AUDIT_RESULTS.md)
finds no directly transferable numeric timescale or observation-noise model,
and documents strong depth-correction sensitivity in existing marker ranks.
A verified public live-reporter repository contains 7.84 MB of processed data.
Its [reader and lineage qualification](LIVE_REPORTER_PYTHON_READER_RESULTS.md)
and [raw division benchmark](RAW_DIVISION_BENCHMARK_RESULTS.md) are complete.
Constant continuation remains the reference after the
[shared-offset candidate](DIVISION_ADJUSTMENT_LOEO_RESULTS.md) failed development
acceptance. The [live observation contract](LIVE_OBSERVATION_CONTRACT.md) defines
the model-to-fluorescence equations and [verified synthetic checks](LIVE_OBSERVATION_CONTRACT_RESULTS.md).
The [preforecast ICM audit](PREFORECAST_ICM_ELIGIBILITY_RESULTS.md) did not establish
eligibility from the available annotations. A [concrete annotation/data specification](PREFORECAST_ICM_ANNOTATION_REQUEST.md)
and blank worklist are prepared; no request has been sent. Experimental use still
requires that input and explicit initialization/observation assumptions. All-cell fluorescence performance must
not be relabeled as ICM-specific regulatory prediction. The original late outcomes
and reserved live evaluation arrays remain closed.

The [completed synthetic identifiability test](SYNTHETIC_IDENTIFIABILITY_RESULTS.md)
matches complete short prehistories and finds different compatible futures under
unknown single-trace optics. Its independent solver audit passes. Known-optics
controls do not prove uniqueness. The [joint shared-calibration comparison](SHARED_OPTICS_IDENTIFIABILITY_RESULTS.md)
is also complete: diverse trajectories constrain the found near-exact envelope
more than repeated copies, but practical-budget ambiguity remains. These bounded
synthetic panels are closed; empirical inference needs the ICM eligibility and
observation-error inputs. No experimental arrays were used in either test.
