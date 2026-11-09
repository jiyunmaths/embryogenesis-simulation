# Observation bridge verified; experimental initialization remains unresolved

Date: 2026-11-08. The [observation contract](LIVE_OBSERVATION_CONTRACT.md) is now
implemented and its synthetic checks pass. **This is mathematical verification,
not experimental calibration or a successful held-out prediction.** The current
two-channel snapshot does not uniquely initialize the full regulatory model.
No experimental observation arrays were opened and no kinetic parameters changed.

## What the comparison would measure

The experimental pipeline measures reporter intensity averaged inside a nuclear
mask, using endogenous NANOG–mCherry and GATA6–eGFP fusions. This motivates a
nuclear concentration-like observation operator; it does not supply an absolute
conversion to the model's N/G activity units.
[Kim-Yip et al., reporter validation and image-analysis methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC12406577/).

The conditional map is intensity = background + gain × bright nuclear amount /
nuclear volume. Its minimal instantaneous approximation replaces bright nuclear
concentration by a constant multiple of modeled N or G. With the existing
mother baseline B, model prewindow median X-ref, and background fraction q,

$$\widehat Y(t)=B\left[q+(1-q)\frac{X(t)}{X_{\mathrm{ref}}}\right].$$

Gain cancels from this relative mapping of a specified trajectory. It does not
cancel from the problem of initializing the nonlinear GRN on its fixed activity
scale. Background also remains: a synthetic 50% state increase gives a 50%
fluorescence increase at zero background, but 25% if background contributes half
the baseline. Those are illustrations, not measured background fractions.

## Three numerical demonstrations

**Division does not require intensity halving.** In an idealized test, mother
amount 20 and nuclear volume 10 partition into daughter amounts 6/14 and volumes
3/7. Both concentrations stay at 2, total amount stays at 20, and both mean
signals stay at 7 for gain 3 and background 1. A real mitotic nucleus need not
satisfy these idealized assumptions. Unequal amount/volume partition is also
covered by the tests. No production division rule was changed.

**The hidden ligand can reverse a forecast.** Using the unchanged full-dynamics
regulatory circuit, identical N=2 and G=0.5 but F=0.5 versus F=4 produce opposite
initial G derivatives. Both cases start at the same synthetic fluorescence
(NANOG 201, GATA6 101). A third case doubles N/G and halves both gains, again
preserving the initial fluorescence, but follows a different trajectory.

| Synthetic case | Initial N, G, F | NANOG change at 2 illustrative hours | GATA6 change |
| --- | --- | ---: | ---: |
| Lower ligand | 2, 0.5, 0.5 | +28.23% | −39.50% |
| Higher ligand | 2, 0.5, 4 | −1.79% | +18.06% |
| Rescaled activity/gain | 4, 1, 0.5 | −0.81% | −55.32% |

This one-cell self-reception example uses an arbitrary illustrative clock of
0.05 model-time units/hour. Its effects are not embryo predictions, fitted rates,
or a biological uncertainty interval. The examples agree at the initial
measurement only; they were not conditioned to reproduce every mother-window
sample. Complete time-series fitting might constrain these choices and requires
its own identifiability test. An instantaneous ambiguity must not be promoted
to a claim of unavoidable full-trajectory nonidentifiability.

## Metadata and population mismatch

The existing extraction metadata for the four longest development recordings
contains raw/interpolated/normalized reporter columns and nuclear centroids.
It has no node column for nuclear volume, background, absolute reporter gain,
FGF/ERK signal, or preforecast ICM membership. This is a statement about the
processed node tables, not a claim that images or other source materials could
never provide the information. Nuclear positions are not measured cell contacts.

The 201-event benchmark deliberately avoids filtering on final fate and therefore
includes all eligible lineages. The N/G/F circuit, however, is an ICM EPI/PrE
comparator. Applying it indiscriminately to that population would mix a model
scope mismatch with prediction error. Selecting lineages using their eventual
ICM location would instead use future information. Neither is an acceptable
silent change. Existing all-cell empirical forecast results remain valid for
their declared cohort and are not reclassified as ICM results.

## Decision and next step

Retain the constant benchmark and the failed shared-offset candidate. Use the
new contract for any future mechanistic forecast. Before fitting, the next
bounded task is to qualify **preforecast ICM eligibility** from existing source
annotations or image-derived information at the forecast time. Do not infer it
from terminal labels or claim a centroid-only heuristic is experimentally
validated. If the necessary information is unavailable, report that limitation
and keep the all-cell task as an empirical fluorescence benchmark; do not
automatically reinterpret it as ICM differentiation.

With a suitable population, register prehistory-only initialization and training
of the observation scale, background, full N/G/F states, reception and clock.
Independent calibration or explicit sensitivity assumptions can replace
unidentifiable coefficients, provided claims remain conditional. Reporter
response assumptions must also be stated. Recompute the constant reference on
any newly registered event cohort and retain embryo-level comparison. There is
no automatic kinetic sweep or reserved-evaluation opening from this test.

## Verification and reproducibility

Fifteen synthetic tests pass, including affine/median mapping, gain/background
behavior, equal and unequal partition, input validation and constant trajectories.
A separate implementation uses scalar equations and Radau to audit DOP853 plus
the production regulatory RHS. Across three cases the maximum state difference
is **7.19e-12**, below 1e-8; maximum algebra error is **7.11e-15**, below 1e-12.
Input hashes, metadata selections, initial derivatives and amount/volume checks
pass. The audit does not use the production observation helper.

Data root:
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/saiz2016-stage-response/live-observation-contract-v1/`.
Files: `registration.json`, `result.json`, `review.json`.
Result SHA256:
`6b3255170c72a6addf72d5bfdacd59c1bd78d415ab429459289ac2c25c9823e7`.

```bash
python -m pytest -q tests/test_live_observation.py
python benchmarks/stage_response/run_live_observation.py
python benchmarks/stage_response/review_live_observation.py
```

The runner and reviewer refuse to overwrite their outputs. No experimental arrays,
new images, reserved/treated outcomes or GPU histories were opened or generated.
The schema audit read an existing extraction report only. No job remains active
from this test. Production model code and previous registered results are unchanged.
