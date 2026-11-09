# Sparse prehistory can leave fluorescence forecasts ambiguous

Date: 2026-11-08. **The registered synthetic search is complete and its independent
numerical audit passes.** With unknown fluorescence calibration, alternative
initializations can reproduce every supplied predivision observation yet predict
different futures. This establishes a limitation of forecasting one isolated
cell from sparse observations under the tested assumptions. It does not establish
failure of joint embryo-level inference or impossibility of experimental prediction.

[Protocol](SYNTHETIC_IDENTIFIABILITY.md), [configuration](synthetic_identifiability_config.json).

## Design

Used the unchanged full N/G/F circuit, self reception and instantaneous affine
fluorescence. Two transient synthetic states were observed over [-2,0] hours at
hourly or half-hourly spacing, with aligned and offset acquisition phases.
The forecast was evaluated at +0.5,+1,+1.5,+2 hours. Initial states refer to -2 h.
There is no imposed biochemical division jump or modeled cytokinesis event.

Known optics leave four unknowns: initial N/G/F and clock. Unknown optics add
two gains and two backgrounds, giving eight unknowns. Eighteen combinations
include sixteen native-schedule cases and two richer-sampling, known-optics
diagnostics. They are nested synthetic scenarios, not eighteen embryos.

Each search used eight fixed starts, including weak-sensitivity directions and
truth-centered perturbations. Unknown-optics searches also attempted 32
alternative state/clock proposals with predata-only affine calibration. The
generating parameters are explicitly labeled an oracle, not a recovered fit.
All fitting ledgers were saved and hashed before forecast calculation.

## Constructive forecast differences

Candidates were accepted by their maximum prehistory residual, scaled by each
reporter's fixed prehistory median. The near-exact budget is 1e-6 of baseline;
the second budget is an illustrative 1%. Neither is a measured noise level.

The table gives the largest **pairwise forecast separation** among found
compatible candidates, as a percentage of reporter baseline. These are maximum
pointwise differences, not average errors or confidence intervals.

| Prehistory schedule | Near-exact: lower ligand | Near-exact: higher ligand | 1% budget: lower ligand | 1% budget: higher ligand |
| --- | ---: | ---: | ---: | ---: |
| Hourly, offset; 2 points/reporter | **25.94%** | **34.68%** | **25.94%** | **52.70%** |
| Hourly, aligned; 3 points/reporter | **1.12%** | **2.11%** | **2.42%** | **4.74%** |
| Half-hourly, offset; 4 points/reporter | 0.00022% | 0.00077% | **10.25%** | **8.13%** |
| Half-hourly, aligned; 5 points/reporter | 0.00011% | 0.00450% | 0.00011% | **4.08%** |

Thus 4/8 unknown-optics native contexts contain a >1% forecast difference among
near-exact fits; 7/8 do within the illustrative one-percent budget. These are
counts of tested contexts, not a biological frequency. Both members of each
hourly near-exact witness pair are nonoracle alternatives. The two-point case
is not merely an ambiguity at a single snapshot: both observed time points and
both reporters are matched. Offset schedules have fewer measurements and a
longer gap before the forecast; their difference cannot be attributed solely
to sampling cadence.

![Compatible sampled histories with different futures](../../docs/figures/synthetic_identifiability_20261108.png)

The figure shows the near-exact two-point witnesses. Black dots are the only
synthetic pre-observations used; dotted lines are generating trajectories.
Blue/red candidates match those observations but disagree between observations
and in the future. Shading starts at the hypothetical division/forecast boundary.
Separation at +2 h is measured 2.75 h after the last offset observation.
[PDF figure](../../docs/figures/synthetic_identifiability_20261108.pdf).

## Parameter uncertainty and controls

For the lower-ligand, hourly-offset case, near-exact candidates have clocks from
0.0383 to 0.2031 model-time units/hour and initial F from 0.263 to 1.450. The
generating values are 0.05 and 0.5. These are searched feasible ranges within
arbitrary declared bounds, not estimated experimental intervals.

Local Jacobians have rank four for two points/reporter and rank six for three
points/reporter, against eight unknowns. Both half-hourly schedules have local
rank eight at both reported cutoffs, but singular values differ greatly. Full
local rank does not exclude practical ambiguity under finite residual budgets.
The independent reviewer checks rank ceilings and saved arithmetic, not a
separate recomputation of the sensitivity spectrum; analytic derivatives also
pass central-difference tests.

With known optics, all searched solutions give agreeing futures (maximum found
separation 3.1e-9 of baseline across ten contexts). Both richer-history diagnostics
recover the four generating state/clock values from all eight starts, with
relative discrepancies below 4.7e-10. This confirms forward/optimizer operation
under favorable conditions. **It does not prove that calibration removes all
one-percent forecast ambiguity:** least-squares searches seek zero residual and
do not exhaustively explore that larger feasible set. No-witness cases remain
bounded negative searches.

At uniform equilibrium, changing the clock over 0.005/0.05/0.5 leaves fluorescence
constant. A parameter may therefore remain unidentified while a forecast is
well determined. Parameter recovery and predictive usefulness are distinct goals.

## Interpretation and decision

Do not treat a single best-fit initialization from an isolated sparse trace as
uniquely determined. Preserve compatible state/observation ensembles and ask
whether the experimental prediction is stable across them. Options include
independent optical constraints, more informative prehistory, or shared
embryo-level calibration across multiple cells.

The last option is particularly relevant: the observation contract assigns gains
and backgrounds at embryo/reporter level, whereas this test uses one cell at a
time. Joint multi-cell information could reduce the ambiguity. The next bounded
synthetic follow-up should test shared calibration, rather than interpreting
the one-cell result as proof that external optical measurements are mandatory.
No larger random-start sweep is justified by these completed witnesses.

Missing forecast-time ICM eligibility remains a separate experimental input.
This synthetic result neither selects a biological cohort nor identifies new
kinetics. It does not open either reserved dataset or qualify a late-MEK response
prediction. All effects are conditional on self reception, fixed kinetic choices,
instantaneous reporters, the chosen synthetic states and the declared bounds.

## Verification and artifacts

Twelve focused tests pass, covering variational/clock sensitivities against finite
differences, oracle reconstruction, two-time affine reconstruction, known-optics
recovery, prehistory-only fitting, fixed scaling, invalid times and equilibrium.
A preflight assertion originally compared absolute fluorescence at equilibrium;
it was corrected before registration to use the declared baseline-normalized
observation tolerance. No registered gate was changed.

The complete run took **47.53 s on four CPU workers**. There were 144 multistart
attempts: 116 terminated successfully, 28 reached the fixed evaluation budget,
and none raised an integration exception. Candidate admissibility depends on
verified residuals, not optimizer termination. Budget exhaustion limits negative
search conclusions and does not invalidate a verified feasible witness.

The independent scalar-Radau audit checks all 18 cases and 187 candidate score
records, independently integrating all 178 oracle/one-percent-compatible
candidates. Maximum state discrepancy is **7.57e-10**, normalized fluorescence
discrepancy **5.70e-10**, below the fixed 1e-7 gates. Arithmetic discrepancy is
2.78e-17. All pinned inputs, fit/forecast hashes and compatible-set envelopes
pass. An independent interpretation review checked the claim limits above.

Output:
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/saiz2016-stage-response/synthetic-identifiability-v1/`.
Contains registration, 18 fit ledgers, fit-freeze manifest, 18 forecast ledgers,
result and review. Result SHA256:
`12a120680c281b5a9960a5502c541e9a120a73279432b8c63aabf6a7adb7c4d9`.
No experimental arrays, reserved outcomes, GPU runs or production-model changes
were used. No job remains running from this study.

```bash
python -m pytest -q tests/test_synthetic_identifiability.py
python benchmarks/stage_response/run_synthetic_identifiability.py --workers 4
python benchmarks/stage_response/review_synthetic_identifiability.py
python benchmarks/stage_response/plot_synthetic_identifiability.py
```

The runner/reviewer refuse to overwrite registered outputs.
