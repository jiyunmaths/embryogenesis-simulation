# Shared postdivision offsets do not improve forecasts consistently

Date: 2026-11-08. **Numerical audit passes; the registered development gate fails.**
A reporter/hour adjustment learned from three embryos and applied to the fourth
barely improves average joint error, worsens two embryos and increases NANOG
error overall. Keep constant mother-baseline continuation as the reference.
This result does not justify a universal division correction or a change to
the biological regulatory kinetics.

[Registered protocol](DIVISION_ADJUSTMENT_LOEO.md),
[configuration](division_adjustment_config.json),
[preceding nondividing control](NONDIVIDING_FORECAST_CONTROL_RESULTS.md).

## Model, cohort and scoring

The forecast is raw mother baseline multiplied by one plus a shared offset for
each reporter and each postdivision hour. For each omitted embryo, the offsets
are weighted medians of relative daughter fluorescence in the other three.
This minimizes training absolute error under equal embryo, event-within-embryo,
daughter and within-bin observation weights. Two offsets per primary reporter
are learned; Histone is fitted separately as a companion. No slopes, clipping,
kinetic fitting or future-extrema normalization are added.

All 201 eligible divisions in NG-2/4/5/7 are retained, using the original
mother baselines, native observations, quality masks and two-hour windows.
Reporting units are **four embryo recordings**, not 201 independent biological
replicates; litter metadata are unavailable. Each held-out embryo contributes
one quarter of the aggregate. These are development folds: earlier summaries of
all four embryos motivated this candidate, so this is not independent validation.

Errors below are mean absolute fluorescence residuals as percentages of each
event's mother baseline. Improvements are constant minus adjusted error, in
percentage points, not relative percent changes.

| Endpoint | Constant error | Adjusted error | Improvement |
| --- | ---: | ---: | ---: |
| NANOG | 8.318% | 8.497% | −0.179 points |
| GATA6 | 6.268% | 6.010% | +0.259 points |
| Joint N/G | **7.293%** | **7.254%** | **+0.040 points** |
| Histone, companion | 9.613% | 9.332% | +0.281 points |

| Omitted embryo | Divisions | Constant joint error | Adjusted joint error | Improvement |
| --- | ---: | ---: | ---: | ---: |
| NG-2 | 64 | 4.940% | 5.375% | −0.436 points |
| NG-4 | 22 | 12.209% | 11.938% | +0.271 points |
| NG-5 | 61 | 5.898% | 5.524% | +0.374 points |
| NG-7 | 54 | 6.127% | 6.177% | −0.050 points |

Joint error in hour 1 changes from 7.156% to 7.083%; hour 2 from 7.431% to
7.424%. Mean signed joint bias decreases in magnitude from −1.748% to −0.514%,
but improved average bias does not establish reliable absolute-error improvement.
All constant and adjusted predictions are positive.

## Learned offsets and decision

Each pair below is hour 1 / hour 2, expressed as percent of mother baseline.
Offsets were estimated without the named embryo's observations.

| Omitted embryo | NANOG offsets | GATA6 offsets | Histone offsets |
| --- | ---: | ---: | ---: |
| NG-2 | −0.406 / +3.365 | +2.623 / +3.437 | +3.704 / −1.129 |
| NG-4 | −0.993 / +0.790 | +2.183 / +2.228 | +3.742 / −1.749 |
| NG-5 | −2.109 / +0.244 | +1.465 / +1.759 | +5.217 / −1.282 |
| NG-7 | −1.662 / +1.584 | +2.350 / +2.884 | +3.986 / −3.017 |

The prespecified gate requires lower aggregate joint MAE, no embryo's joint
MAE increased, and neither primary reporter's aggregate MAE increased. Only
the first condition passes. The gate is a development consistency rule, not
a significance test; no population-level claim follows from four recordings.

The earlier division-associated excess extrapolation error therefore does not
translate into a useful **shared additive relative offset** under this test.
It does not rule out conditional division effects, altered variability or
other observation models. Nor does it distinguish cell-cycle physiology,
segmentation, reporter behavior and gene regulation. Histone's modest gain
cannot rescue the primary N/G gate and is not a normalization prescription.

Keep the constant reference and the negative adjustment result. Do not select
only GATA6, change thresholds or add parameters on these results and then call
the same folds an independent confirmation. Before any next mechanistic forecast,
specify how its cell-state variables predict the measured raw fluorescence and
freeze that comparison against the constant reference. The current result alone
does not identify a GRN parameter change. Reserved evaluation remains unopened;
no further simulation or evaluation run was launched.

## Verification and artifacts

Twenty-six targeted tests pass: thirteen adjustment tests and thirteen unchanged
baseline tests. They cover known offsets, equal hierarchy weights, excluded
embryo leakage, gain invariance, invalid inputs and prediction independence from
target values. A separate audit reconstructs all 201 events, twelve reporter
fits, twenty-four weighted-loss minimizer certificates, and **10,874 point
predictions** from canonical raw observations and frozen event indices. Constant
predictions are identical to the earlier forecast ledger. The maximum score
discrepancy is 5.55e-17, within the registered 1e-12 tolerance; learned offsets
and predictions agree exactly. All registered input and output hashes pass.

Only NG-2/4/5/7 canonical arrays were opened. NG-1/3 remain reserved (their earlier
schema exposure remains disclosed), NG-6 quarantined, and original late outcomes
and treated recordings closed. The run took 0.45 seconds; no job remains active
from this test.

Data root:
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/saiz2016-stage-response/division-adjustment-loeo-v1/`.
Contains registration, four forecast ledgers, `result.json` and `review.json`.
Result SHA256:
`8cf81964261a9fdda645a17753d580baa2dbd9459b004ef84c82c5d1f5b02629`.

Reproduction (the runner refuses to overwrite its registered output):

```bash
python -m pytest -q tests/test_division_adjustment.py tests/test_division_forecast.py
python benchmarks/stage_response/run_division_adjustment.py
python benchmarks/stage_response/review_division_adjustment.py
```
