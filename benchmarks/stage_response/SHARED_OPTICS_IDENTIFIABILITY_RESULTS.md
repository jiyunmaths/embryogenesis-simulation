# Shared calibration pools information from different cell histories

Date: 2026-11-08. **The 16-case synthetic comparison is complete and its independent
audit passes.** Shared optical calibration can markedly narrow the *found*
near-exact forecast envelope when cells have different trajectories. Repeated
identical trajectories preserve unobservable directions. All shared conditions
still admit >1% forecast separation within the illustrative 1% prehistory budget.
Thus this improves the inference design without establishing uniquely determined
experimental forecasts.

[Registered protocol](SHARED_OPTICS_IDENTIFIABILITY.md),
[configuration](shared_optics_identifiability_config.json),
[previous isolated-trace test](SYNTHETIC_IDENTIFIABILITY_RESULTS.md).

## What changed

Jointly fit four/eight synthetic cells using the existing full N/G/F circuit,
self reception and affine instantaneous fluorescence. Each cell has its own
unknown initial N/G/F. A common unknown clock is present in both models; only
the gain/background equality constraints change between shared and cell-specific
optics. No intercellular chemical coupling is added. This is information pooling,
not a new biological signaling mechanism.

Use diverse trajectories or identical copies, and two/three hourly observations
per reporter over the original two-hour prewindow. The first four diverse cells
are retained in the eight-cell condition. Fixed coefficient bounds are identical
across models and counts. The background caps 60/20 are synthetic choices, not
measured biological restrictions.

Shared fits have 3n+5 unknowns; cell-specific fits have 7n+1. Shared candidates
are explicitly embedded in the latter search, so every found shared candidate
is included in the less constrained comparison. All fit ledgers were frozen and
hashed before future calculation.

## Main result: diversity supplies information that copies do not

For a matched target comparison, the table reports maximum pairwise separation
over the **first four cells**, as percent of each reporter's prehistory baseline.
These are searched feasible widths, not confidence intervals, biological rates,
or errors against experimental truth. The near-exact pre-residual budget is
1e-6 of baseline; the one-percent budget is illustrative, not estimated noise.

| Synthetic group and observations/reporter | Near-exact, cell-specific optics | Near-exact, shared optics | 1% prebudget, cell-specific optics | 1% prebudget, shared optics |
| --- | ---: | ---: | ---: | ---: |
| 4 diverse, 2 points | 25.47% | **14.99%** | 26.14% | **17.78%** |
| 8 diverse, 2 points | 30.84% | **0.01056%** | 38.72% | **4.33%** |
| 4 diverse, 3 points | 0.5809% | **0.000831%** | 4.48% | 4.48% |
| 8 diverse, 3 points | 0.6027% | **0.000596%** | 4.87% | 4.87% |
| 4 identical, 2 points | 12.70% | **6.68%** | 13.14% | **9.76%** |
| 8 identical, 2 points | 21.34% | **6.17%** | 21.34% | **6.37%** |
| 4 identical, 3 points | 1.068% | 0.9626% | 1.77% | 1.73% |
| 8 identical, 3 points | 0.9021% | 0.7074% | 1.52% | 1.52% |

The strongest matched observation is the two-point diverse condition: adding
four different trajectories narrows the found near-exact envelope on the original
four cells from **14.99% to 0.01056%**. The whole eight-cell near-exact width is
0.01253% with shared optics, versus 41.85% with cell-specific optics. The latter
maximum occurs outside the first four cells, so it must not be mixed with the
matched-target comparison above.

![Found forecast envelopes with shared and cell-specific optics](../../docs/figures/shared_optics_identifiability_20261108.png)

The figure uses the first four cells throughout. The top row has a logarithmic
vertical scale. Dashed lines mark the declared 1% forecast-separation threshold;
bar heights are bounded-search widths, not uncertainty intervals.
[PDF figure](../../docs/figures/shared_optics_identifiability_20261108.pdf).

## Local sensitivity supports the role of trajectory diversity

| Shared-optics condition | Local rank / unknowns, 4 cells | Local rank / unknowns, 8 cells |
| --- | ---: | ---: |
| Diverse, 2 points | 16 / 17 | 29 / 29 |
| Diverse, 3 points | 17 / 17 | 29 / 29 |
| Identical, 2 points | 13 / 17 | 25 / 29 |
| Identical, 3 points | 15 / 17 | 27 / 29 |

Both relative numerical cutoffs give these ranks. Identical trajectories retain
four unobservable local directions with two points and two with three points,
as predicted by the repeated-block rank argument. More copies do not supply
new dynamical diversity in this noiseless control. This does not rule out the
usual benefit of replication for averaging independent experimental noise.

Full local rank in the diverse conditions is compatible with substantial
one-percent-budget forecast disagreement. Rank is a local parameter diagnostic,
not a global or finite-noise predictive guarantee. The independent audit checks
rank ceilings; analytic derivatives and the repeated-rank law also pass tests.
It does not independently certify a global parameter solution.

## Remaining ambiguity and claim limits

All eight shared-optics conditions have a >1% future-separation witness when
prehistory discrepancies up to 1% are allowed. Shared whole-group widths range
from 1.52% to 17.78% under that budget. Calibration sharing alone therefore does
not guarantee sub-percent forecast agreement under this illustrative tolerance.
The maximum pointwise pair separation is a different metric from the empirical
constant baseline's 7.29% mean absolute error; they cannot be compared directly.

The searches are finite and start near the generating parameters. Local probes
use oracle sensitivity directions. Positive witnesses are verified alternatives
within the bounds; absence of a witness is not uniqueness. Equal shared/unshared
widths can occur because embedded shared candidates dominate a limited unshared
search, not because the true feasible sets are equal. Likewise, the three-point
first-four one-percent width rises from 4.48% to 4.87% in the eight-cell search.
This reflects incompletely explored compatible sets, not evidence that extra
observations increase the true feasible region.

The data were generated with exactly shared optics, correct kinetics, known
self reception and a common clock. Actual depth dependence, cell-specific
brightness, maturation or unmeasured signaling context could violate these
assumptions. The result supports a conditional joint-inference design, not
empirical validation of optical uniformity or cell identity.

## Decision

Close this bounded comparison. Use embryo/reporter-shared calibration as an
explicit candidate assumption and retain compatible initial-state/clock
ensembles, rather than selecting a single best-fit state or claiming calibration
must always be measured externally. No larger multistart sweep follows.

The synthetic initialization work now supplies constructive ambiguity tests and
a more informative joint design. Empirical forecasting still needs qualified
forecast-time ICM eligibility and a defensible calibration/error assumption.
Until those inputs exist, prioritize the separate experimental mechanics/contact
scorecard over another automatic synthetic search. If a specific calibration
question later needs testing, register it separately; no calibration ablation,
kinetic fit or reserved-data evaluation is launched by this result.

## Verification and artifacts

All twelve focused tests pass: analytic joint derivatives versus finite
differences, shared/unshared parameter counts, exact signal embedding, repeated
rank law, prehistory-only fitting, bounds/invalid inputs and an oracle-only
end-to-end case. The full run took **24.24 seconds on four CPU workers**.
Of 96 multistart attempts, 84 terminate successfully and twelve reach the fixed
evaluation limit; no integration exception occurs. Eligibility uses verified
pre-residuals, not optimizer termination.

The separate scalar-Radau reviewer audits all **544 candidates**, using **1,956
unique scalar-cell paths**, and verifies all **184 shared-to-unshared mappings**.
Maximum state discrepancy is **1.19e-10** and baseline-normalized fluorescence
discrepancy **1.61e-10**, below the fixed 1e-7 gates. Maximum arithmetic error is
4.34e-19. Source/output hashes, fit-freeze manifest, physical bounds, common
clocks, shared equalities and all nested forecast envelopes pass. An independent
design review checked the interpretation and matched-target reporting limits.

Output:
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/saiz2016-stage-response/shared-optics-identifiability-v1/`.
Contains registration, sixteen fit ledgers, fit-freeze manifest, sixteen forecast
ledgers, result and review. Result SHA256:
`703584cbcf7c30165067aafcf770a4e19375bfa7b04d331b372a22bb595b4bd2`.
No experimental arrays, new developmental histories, production changes or GPU
runs were used. No job remains active from this study.

```bash
python -m pytest -q tests/test_shared_optics_identifiability.py
python benchmarks/stage_response/run_shared_optics_identifiability.py --workers 4
python benchmarks/stage_response/review_shared_optics_identifiability.py
python benchmarks/stage_response/plot_shared_optics_identifiability.py
```

The runner/reviewer refuse to overwrite registered outputs.
