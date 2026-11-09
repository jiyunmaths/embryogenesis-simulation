# Raw division benchmark: development-only measurement test completed

Date: 2026-11-08. The registered raw-observation benchmark is implemented and
passes its numerical audit. **201 eligible divisions in four development embryo
recordings** support descriptive measurement; they do not establish biological
kinetic parameters, causal effects of division or successful model predictions.

[Protocol](RAW_DIVISION_BENCHMARK.md), [fixed configuration](raw_division_config.json).

## Split and observation rules

Longest recording per identifier; no short/long duplication. The deterministic
sampling-stratified split assigns NG-2/4/5/7 to development and NG-1/3 to later
evaluation. NG-6 is quarantined pending explanation of its extra Sox2 fields.
The paper identifies NG-6 as a dual-reporter cross, so those columns alone cannot
establish an additional reporter genotype. No author was contacted.
[Source methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC12406577/).

The two reserved embryos were previously inspected for schema, normalization
and lineage consistency; they are **not pristine blind data**. No new aligned
response or prediction score was computed for them. No reserved or quarantined
array was opened in this test or its review; input file hashes were checked.
Original late evaluation outcomes and treated recordings remain closed.

Each canonical observation row is unique by embryo and node ID. Only raw N/G
and Histone values are used, with no interpolation, full-movie extrema,
background correction or final-fate filtering. Relative fluorescence is
`(raw intensity - mother's predivision median) / mother's predivision median`.
This baseline uses only the two-hour predivision window. The two daughters have
equal weight despite differing numbers of available observations.

Elapsed zero is the last mother frame, with division bracketed by the first
daughter frame 15 minutes later. We measure the first and second postdivision
hours separately. Full mother/daughter segment coverage and sufficient native
observations are required. First-frame divisions remain in the event ledger but
lack the prehistory needed for primary inclusion. Both primary markers must pass.
No pooling across descendant traces or endpoint-ICM selection is performed.

## Coverage and descriptive results

| Development embryo | Recorded divisions | Eligible divisions | NANOG hour 2 minus hour 1 | GATA6 hour 2 minus hour 1 |
| --- | ---: | ---: | ---: | ---: |
| NG-2 | 65 | 64 | +2.99% | +0.43% |
| NG-4 | 56 | 22 | +10.63% | +3.84% |
| NG-5 | 65 | 61 | +2.25% | −0.41% |
| NG-7 | 64 | 54 | +1.53% | −0.67% |

Percentages are **median paired changes, expressed as a percentage of each
mother's raw baseline**. They are not percentage increases relative to hour 1,
protein concentration changes, or differences between separately computed medians.

NANOG's median second-hour signal exceeds its first-hour signal in all four
recordings. GATA6's direction varies across recordings. Histone's corresponding
medians are −16.22%, −10.36%, −6.04% and −5.46%. These channel-dependent changes
show why reporter response, cell-cycle context and optics cannot be collapsed
into a chemical degradation constant. They do not identify which mechanism is
responsible. No nondividing matched control or experimental perturbation was
included, so the association is not a causal division effect.

The equal-embryo means of these event medians are +4.35% for NANOG, +0.80% for
GATA6 and −9.52% for Histone. Report the four embryo values alongside them;
250 events, 201 eligible events, daughters and frames are not independent units.
No population confidence intervals or cell-pooled significance tests were used.
Litter membership remains unidentified.

Of the 49 ineligible events, 29 intersect the registered NG-4 quality interval
(frames 75–125), four lack full mother coverage and 16 lack full daughter
coverage. These counts have no overlap in this execution. All events and reasons
are retained. No missing value was filled. The quality rule was fixed from the
paper/loader before effect readout, not selected to improve agreement. Full-window
requirements condition the result on observed continuation; the accepted subset
does not represent all divisions or all embryonic cell types.

The canonical tables contain 22,793 node observations across the four recordings.
No node is reused between event observation windows in these data; the code
nevertheless records reuse explicitly for future inputs. Ancestry still makes
events within an embryo dependent.

## Validation and interpretation limits

Thirteen synthetic tests cover split integrity, invalid ancestry, sparse missing
values, predivision-only baselines, equal daughter weights, multiplicative gain
versus additive offset, first-frame censoring, quality-window boundaries and
segment termination at the next division. A separate implementation reconstructs
all 250 event windows, inclusion decisions and response metrics from saved raw
observations and graph segments. Maximum absolute metric disagreement is
1.11e-16. It verifies 15 pinned inputs and eight output artifacts.

A source-code clarification to the prior reader report: the author's loader
manually adds first-frame divisions for stage annotation, while its separate
trace helper still applies the degree-three shortcut. This benchmark uses two
forward-time daughters. It does not silently change the author's stage labels
or claim that the entire published pipeline omitted those divisions.

Relative raw fluorescence is affected by additive background and reporter
maturation; its magnitude is not a measured GRN state. There is no fit of gains,
offsets, response times or kinetics here. Whole-recording/mixed-lineage summaries
are not an ICM-specific fate assay. Extraction, protocol consistency and usable
coverage have passed; biological calibration has not.

## Next decision

Keep NG-1/3 reserved. The next cheap, development-only test should compare two
fixed forecasting baselines: continuation of the mother's baseline signal versus
extrapolation of her predivision trend. Use only predivision observations for
predictions, equal daughter/embryo weighting, and score both first- and second-hour
responses. Register scores and handling of sparse trends before running. This
will test whether there is a temporal prediction problem beyond ordinary signal
continuation before introducing mechanistic fitting. A baseline win would not
identify a gene-network mechanism; an eventual model must improve on these
baselines with its observation model fixed before reserved-embryo evaluation.

NG-6 metadata reconciliation remains separate. No GPU simulations, kinetic
parameter sweep, treated-array access or new environment installation occurred.
The development computation took 0.33 seconds; no job remains running.

## Artifacts

Data root:
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/saiz2016-stage-response/raw-division-v1/`.
Registration/config/input hashes, canonical NPZ observations, per-embryo event
ledgers, `result.json` and `review.json` are preserved. Runners refuse overwrite.
Implementation: `raw_division.py`, `run_raw_division.py`, `review_raw_division.py`.
Tests: `tests/test_raw_division.py`.
Result SHA256:
`7c1881441265ab373f25f9de067900f69310b946188207110b1a0ae63d180e0c`.
