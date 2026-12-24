# Does the full predictor identify NANOG recovery after swapping ligand near the cutoff?

**Yes. All 19 NANOG-origin cells from histories 1014, 1019 and 1046 recovered NANOG dominance with each of the six ligand levels from history 1013.** This gave 114 recoveries in the 114 primary swaps where the frozen state-plus-ligand predictor and the native-ligand cutoff disagreed. Each of those ligand levels was about 0.058799, above the cutoff of 0.0583522. The cutoff therefore forecast double positivity for every one. The six controls from history 1013 stayed double-positive under their own ligand. The same ligand concentration supported either endpoint depending on the intracellular state the cell started with. [Prespecified test](fresh_cutoff_swap_protocol.md) · [Frozen predictions and cutoff](../archive/study-launches/2026-11-25-fresh-cutoff-swap/registration.json)

We used previously generated independent preparations and made new exchanges. Every target originally expressed NANOG, switched under the high pulse and had settled double-positive just before full GATA6 feedback was restored. Each assigned ligand was held fixed, with noise off. Recovery meant NANOG at or above 80% of its reference scale and GATA6 at or below 10%, with a constant band for the final 25 hourly readings and low drift in all four intracellular variables at the 1111-hour endpoint.

## The cells and their donors

| History supplying intracellular state | Original target cell IDs | Ligand donor history | Recovered / contested swaps |
|---|---|---|---:|
| 1014 | 0, 6, 9, 10, 13, 14, 15 | 1013 | 42/42 |
| 1019 | 0, 3, 4, 6, 7, 11 | 1013 | 36/36 |
| 1046 | 1, 3, 5, 7, 9, 15 | 1013 | 36/36 |

History 1013 supplied ligand from cells 0, 2, 3, 4, 10 and 13. The primary window included 25 targets across four histories. All 468 inter-preparation swaps in this narrow window ended NANOG-dominant. The two forecasts agreed on 354 swaps. They disagreed only in the three directed history comparisons listed above. Every contested assignment used the same ligand-donor history, so the narrow window tested only the prediction of recovery. [Individual assignments](../archive/study-reviews/2026-11-25-fresh-cutoff-swap/primary_disagreements.csv)

## The wider window tested both possible endpoints

Before integration, we specified a primary window of one historical ligand-gap width on either side of the cutoff (0.0574592–0.0592452), and a secondary window twice as wide. Both donors had to fall inside the relevant window. The wider window included the narrow window, with 90 targets from 15 preparations in total. We saved both forecasts for every assignment before running the simulations.

| Disagreement on the fine inputs | Primary swaps | Wider-window swaps | Observed endpoint in wider window |
|---|---:|---:|---|
| Full predictor forecasts NANOG, cutoff forecasts double positivity | 114 | 261 | 261 recovered NANOG |
| Full predictor forecasts double positivity, cutoff forecasts NANOG | 0 | 836 | 836 stayed double-positive |

The full predictor was correct on all 1,097 disagreements in the wider window and both predictors were correct on all 6,455 agreements. The disagreements involved 63 distinct state-donor cells and 30 directed history pairings across 15 preparations. Each history pairing gave the same endpoint for every constituent exchange. Giving each pairing equal weight yielded 100% accuracy on disagreements. Omitting any one history from both roles also preserved that result in the wider window. These 1,097 assignments reuse the same 15 preparations. [History pairs](../archive/study-reviews/2026-11-25-fresh-cutoff-swap/history_pairs.csv) · [All fine assignments and paired coarse outcomes](../archive/study-reviews/2026-11-25-fresh-cutoff-swap/swaps.csv.gz)

![Marker outcomes for every directed pair of histories. The outlined square contains the four primary histories.](figures/fresh_cutoff_swap.png)

## What this validates

The frozen nearest-neighbor predictor transferred to new exchanges involving independently generated preparations in the same circuit. These combinations were close to examples in its old training set. Across the wider disagreement set, the median distance to the nearest training example was 0.0000079 and the maximum was 0.0000414 in five-dimensional coordinates scaled by their training ranges. The test establishes predictive accuracy in this sampled region of the quiet model. Performance on unfamiliar intracellular states, ongoing noise or measured embryo fates remains open.

DOP853 and an independently expressed RK45 calculation agreed on every endpoint class. All 90 native controls reproduced their archived endpoint classes on each panel. No swap ended with unresolved drift or an unclassified marker band. The coarse formation inputs preserved all 114 primary disagreements and outcomes. In the wider panel, 364 of 7,552 swap outcomes changed with formation timestep, all involving history 1028. None of those changes occurred among the original 1,097 disagreements. The full predictor reproduced the changed outcomes when given the coarse checkpoints. [Numerical and scoring audit](../archive/study-reviews/2026-11-25-fresh-cutoff-swap/assessment.json) · [Simulation manifest](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/fresh-cutoff-swap-v1/run.json)
