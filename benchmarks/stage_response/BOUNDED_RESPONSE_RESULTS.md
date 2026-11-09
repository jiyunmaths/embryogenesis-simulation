# Bounded early-response calibration: completed, predictive criteria failed

**Correcting the starting-state mapping does not produce an acceptable early
drug-response fit in the registered search.** Numerical endpoint checks pass,
but training, omitted-litter prediction and robustness criteria fail. Later-stage
outcomes remain closed. This rejects the tested model-plus-observation candidates,
not every parameterization of the regulatory circuit.

## Experiment and checks

The [registered test](BOUNDED_RESPONSE.md) retains the full dynamic ligand and
unchanged intracellular equations. It uses nine untreated starting embryos and
26 endpoint embryos from four early litters on four collection dates. The
starting threshold rule is refitted within each training fold. All nine bounded
concentration mappings are carried through the analysis. For each mapping, a
33-by-33 grid covers model time per hour k=0.02–1 and remaining drug reception
r=0.0001–1. Endpoint EPI fractions use the existing hard N/G classifier; no
cultured fluorescence is assumed to share the starting-sample scale.

There are 45 family grids: nine mappings for the full fit and each of four
omitted-litter fits. Shared trajectories supply all candidate time scales,
avoiding repeated integration for each clock. Four CPU processes finish the
grid and selected reference checks in **72.1 seconds**. This is an execution
time, not a measured speedup against a matched alternative implementation.

All **41 targeted tests pass**. Independent Radau/BDF references match the
selected hard endpoint fractions exactly; the largest sampled state discrepancy
divided by alpha is 3.39e-9, below the registered 1e-7 limit. The largest log
discrepancy with the declared 1e-10 floor is 1.96e-8. These checks qualify this
assay's scored endpoints, not arbitrary production trajectories. A separate
review reconstructs all 45 grid minima, 108 reference arrays and the omitted-
litter errors, and verifies all 14 source/input pins.

## Experimental errors

The full-data minimum-MSE fit selects width factors (0.25,0.25), k=0.37606
and r=0.74989. These are grid coordinates, **not measured biological constants**.
Its maximum endpoint-arm error is 13.66 percentage points, and its maximum
treatment-effect error is 26.93 points. Both exceed the 10-point criteria.

Effects below are treated minus control EPI fraction, in percentage points.
Each prediction comes from a fit excluding that litter's outcomes and starting
labels. Units of replication are litters; constituent cells are measurements.

| Omitted litter | Corrected stage | Observed effect | Predicted effect | Signed error |
|---|---|---:|---:|---:|
| 032514_R4 | R3, 64–90 cells | 16.09 | 1.79 | −14.30 |
| 041114_R5 | R5, 32–64 cells | 68.80 | 21.25 | −47.55 |
| 051514_R3 | R3, 64–90 cells | 23.09 | 59.22 | +36.12 |
| 072814_R3P | R5, 32–64 cells | 39.63 | 32.39 | −7.25 |

Only the last omitted litter passes all initial, arm and effect criteria. The
largest omitted-litter endpoint-arm error is 24.52 points. Initial measurement
errors remain small (maximum 1.92 points); the failure arises after dynamics.

| Omitted-litter effect predictor | Mean absolute error, percentage points |
|---|---:|
| Bounded dynamic model, training-selected mapping | 26.31 |
| Duration-only baseline fitted on other litters | 13.78 |
| Mean effect from other litters | 23.09 |
| Zero treatment effect | 36.90 |

These are descriptive comparisons across four litters, not a powered comparison
of predictive methods. Exact endpoint-row deduplication does not rescue the
result: the affected omitted-litter effect error changes from 36.12 to 36.32
points. Both the selected estimates and near-optimal mapping predictions fail.

## Why the endpoint observation rule remains a problem

Changing the endpoint thresholds by only 10% can alter predicted fractions
substantially. In the full fit for treated litter `041114_R5`, raising the N
cut from 7.30420 to 8.03462 changes the mean predicted EPI fraction from 0.83750
to 0.29375: **54.375 percentage points**. The same maximum change occurs at each
of the three tested G cuts.

A post hoc inspection of the saved continuous endpoints explains this jump.
Four of ten cells in one starting-embryo trajectory and eleven of sixteen in
the other have low G and N between those two cuts. Their N medians are about
7.86 and 7.83. The equal-embryo mean of 4/10 and 11/16 is 0.54375. Thus a large
population sits near the imposed N boundary; counting it as an experimentally
measured lineage class is not yet justified. This is an observation-model
limitation, not a numerical instability or evidence that all these cells are
committed EPI cells.

Width selection also changes across omitted litters. Near-optimal clock ranges
often extend to the upper bound k=1, and the reception grid is coarse near
r=0.56–0.75. A narrow set of sampled r values must not be described as an
identified drug potency. In a post hoc feasibility check, none of the 9,801
full-data grid candidates meets all arm/effect criteria; the best worst-case
discrepancy is 21.05 points. This is a statement about the saved grid, not proof
that no continuous-parameter solution exists between its samples.

## Decision

Follow-up: the [cultured endpoint marker check](ENDPOINT_OBSERVATION_RESULTS.md)
now passes control-trained, omitted-litter classification. The experimental
classes are reproducible, but their absolute model concentration cuts remain
unidentified. The failed dynamic predictions above remain unchanged; the next
structural test concerns joint-marker ordering rather than more classifier tuning.

Close this registered test. Keep the late outcomes closed and preserve both
failed response fits. The successful starting-label reconstruction remains
valid within its measurement scope, but it does not qualify the cultured endpoint
observation rule. Do not infer a missing commitment gene or alter the kinetics
solely from this failure.

The next priority is to examine the **endpoint observation assumption** against
early cultured joint NANOG/GATA6 measurements, keeping their fluorescence scale
separate from the starting samples. Determine whether a reproducible marker
rule distinguishes the intermediate profiles responsible for the threshold
jump, and what concentration information those measurements can actually
identify. A later rejection of the kinetics must also account for unresolved
grid resolution. Do not respond with a wider biological parameter sweep or
new developmental histories. A stage-to-initial-state model is still required
before the original metadata-only late benchmark can be attempted.

## Evidence

- [Protocol](BOUNDED_RESPONSE.md), [configuration](bounded_response_protocol.json),
  [runner](bounded_response.py), [tests](../../tests/test_bounded_response.py).
- [Independent review](review_bounded_response.py),
  [post hoc saved-data diagnostic](diagnose_bounded_response.py).
- Results: `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/saiz2016-stage-response/bounded-response-v1/`.
  Includes registration, 45 grids and metadata, five assessments/reference
  archives, status, result, review and diagnostic JSON. About 1.34 MB total.
- Result SHA-256:
  `08af87f416d49e00b82e5bdb11fc5eebd33b111ade2d8c10bcf061fe5fc3468b`.

The runner refuses an existing output directory. Any repeat needs a new
versioned configuration/output path; never overwrite this evidence. No GPU run,
production-model edit, late-outcome scoring or new developmental history occurred.
