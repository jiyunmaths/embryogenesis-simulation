# At early ages, the 115-minute circuit assay captured persistence of coexpression

At model age 10, 323 cells in 24 independent preparations expressed both NANOG and GATA6. At minute 115, **319 were still double-positive, four fell outside the marker bands, and none scored as single-positive**. Every classified endpoint was GATA6-positive. Consequently, the data cannot tell us whether an hour of ERK activity predicts retention of GATA6 better than the first reading. They also contain no GATA6-only transition to predict. Forty-seven of the 323 cells crossed their preparation’s ERK median during the first hour, so the exposure itself did vary. [Registered protocol](early_circuit_erk_protocol.md) · [Cell-level ERK ranks and marker classes](../archive/study-reviews/2026-11-23-early-circuit-erk/tracks.json)

## Starting both-marker cells at four early ages

The table uses the original clock and fine timestep. The 24 preparations are the same in every row. Each row enrolls only cells that express both markers at that observation’s first frame. The last column counts all endpoints outside the predefined classes, including intermediate marker profiles. These cells have a valid endpoint reading but no binary target label.

| Model age | Initially double-positive | Double-positive at minute 115 | GATA6-only | NANOG-only | Outside bands |
|---:|---:|---:|---:|---:|---:|
| 10 (primary) | 323 | 319 | 0 | 0 | 4 |
| 20 | 280 | 276 | 0 | 0 | 4 |
| 30 | 259 | 257 | 0 | 0 | 2 |
| 40 | 235 | 234 | 0 | 0 | 1 |

The outcome here is a marker profile at minute 115. Two endpoint classifications cannot determine whether a cell briefly crossed a band between them. All enrolled cells started GATA6-positive, so the inclusive endpoint can test retention or loss. It cannot date the onset of GATA6 expression. [Counts, numerical refinement and scores](../archive/study-reviews/2026-11-23-early-circuit-erk/summary.json)

## What did the broader population predict?

Including cells regardless of starting class made a separate, movie-style prediction possible. At age 10, 361 cells had classified endpoints, including 40 NANOG-only cells. Of those 40, 36 were already NANOG-only at the start and four were initially outside the bands. The first ERK rank predicted any later GATA6 expression better than duration in all 24 held-out preparations. The loss was **0.194** for the first reading and **0.278** for duration, a duration gain of **−0.084 nats per cell** (paired 95% preparation-resampling interval −0.093 to −0.075). At ages 20, 30 and 40, the corresponding gains were −0.116, −0.117 and −0.110. The original movie gain was +0.041 (0.011 to 0.074). The movie cohort has no starting marker stain, so it cannot supply a corresponding estimate restricted to initially double-positive cells. [Held-out circuit predictions](../archive/study-reviews/2026-11-23-early-circuit-erk/predictions.json) · [Movie assessment](sustained_erk_gata6_assessment.md)

## Clock and numerical checks

We kept the fixed kinetics, full shared ligand dynamics and original random increments. Each frame ranked all 16 cells before selecting double-positive cells. The nominal clock maps the first 60 minutes to 0.3025 model time units and minute 115 to 0.5775 after rounding. We used the same above-median duration and leave-one-preparation-out scoring as in the age-50 comparison. [Previous circuit comparison](circuit_sustained_erk_assessment.md)

Both timesteps reproduced the absence of single-positive endpoints among the initially double-positive cells at all four ages under the nominal clock. Age 10 had identical enrollment and target-subgroup endpoint labels at both timesteps. At ages 30 and 40, one cell per age changed enrollment under refinement. The direction of the whole-population result was stable.

The slower clock also yielded no single-positive endpoints in the target cohort. Under the faster clock (0.5-hour assumed half-life), two cells in two preparations became NANOG-only at age 10 and two at age 20. The duration gains at these respective ages were −0.00014 and +0.00062 nats. With only two mixed-outcome preparations per age, these estimates offer little evidence about predictive advantage. One initially double-positive cell became GATA6-only at age 30 under this faster clock. A forecast of that class cannot be tested against an independent preparation with a GATA6-only example in training. [All clock scenarios](../archive/study-reviews/2026-11-23-early-circuit-erk/summary.json)

The replays matched their native state and ligand checkpoints exactly at lags one and three. Age-10 bookends agreed with the prior snapshot archive at both numerical levels and all three clocks. A separate decoder checked 9,216 cell windows across repeated ages, clocks and timesteps. An independent solver reproduced 8,012 archived probabilities for the early, duration, combined and minute-60 forecasts, with maximum error below 10⁻⁸. [Independent audit](../archive/study-reviews/2026-11-23-early-circuit-erk/audit.json)

The replay arrays are in `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/early-circuit-sustained-erk-v1/`. To reproduce from the repository root, run

```sh
python -m benchmarks.stage_response.early_circuit_erk replay
python -m benchmarks.stage_response.early_circuit_erk score
python -m benchmarks.stage_response.early_circuit_erk_audit
```
