# Which cells recover NANOG when GATA6 feedback returns?

The concentrations inside a cell and the ligand it receives can each change its response to restored GATA6 feedback. We could separate their contributions by exchanging them between preparations. In independent preparations where concentrations and ligand evolved together, a single measurement of ligand predicted the quiet endpoint just as accurately as measuring all four intracellular variables as well. A separate test with intrinsic fluctuations produced a different outcome. [Protocol](restoration_components_fresh_protocol.md) · [Frozen forecast](../archive/study-launches/2026-11-25-restoration-components-fresh/forecast.json)

## What the exchanges explain

We paired 27 targets from four previously switching histories with 27 targets from four retaining histories. At 169 hours after ligand handoff, we chose each of GATA6, NANOG, receptor and ERK from either partner in turn, then assigned the fixed ligand of one partner. The 16 intracellular combinations and two ligands gave 864 interventions per numerical panel. We restored full GATA6 feedback and followed each target for 1111 simulated hours. A settled endpoint required a constant marker band over the last 25 hourly readings and normalized drift below 1e-6 per model time unit for every intracellular variable.

Exchanging GATA6 alone changed 27 of 108 directional comparisons across all four preparation pairs. Exchanging NANOG, receptor or ERK alone changed seven comparisons each, in one pair each. For the stricter question of reproducing the complete donor transfer in both directions at each ligand level, the best three-component sets each missed seven outcomes. Only the full four-component exchange reproduced every outcome. Both recipient checkpoints agreed. RK45 and DOP853 gave identical classes, as did both formation timesteps. These hybrid states test causal contributions in this circuit. The exchanges do not estimate how often such combinations occur naturally. [All component subsets](../archive/study-reviews/2026-11-25-restoration-components-fresh/components.csv)

## What could be predicted in fresh preparations?

We started 48 independent simulated preparations from 16 identical double-positive cells with shared ligand and intact feedback. At the fine timestep, 40 formed at least two persistent cells in each dominant marker group. The 48-hour high pulse switched all 252 tagged NANOG-origin cells in those preparations to the GATA6-dominant band. At withdrawal the whole tissue supplied the signal for 160 hours. We then held each target at the ligand concentration from its matched single-cell pulse donor, with GATA6 feedback reduced to 25%. By hour 169 after that handoff, 209 targets in 34 preparations met the registered double-positive settling criterion. The other 43, in six preparations, still exceeded the drift cutoff. We recorded all 252 outcomes and scored the conditional forecast only on the 209 eligible targets. [Target records](../archive/study-reviews/2026-11-25-restoration-components-fresh/targets.csv)

| Forecast of the quiet endpoint at fixed ligand | Correct targets | Correct NANOG recoveries | Preparations with every target correct |
|---|---:|---:|---:|
| Frozen intracellular state and ligand | 209/209 | 19/19 | 34/34 |
| Frozen intracellular state alone | 183/209 | 0/19 | 30/34 |
| Frozen ligand alone | 170/209 | 7/19 | 28/34 |
| Always double-positive | 190/209 | 0/19 | 31/34 |

The three frozen predictors used nearest neighbors in the original native and artificially crossed cases. All 19 quiet recoveries occurred in three independent preparations. After seeing the results, we checked a simpler alternative. The midpoint between the highest switching ligand and lowest retaining ligand in the **original native data** was 0.0583522 model units. It correctly classified all 209 new eligible targets, on both timesteps. The same cutoff missed 27 of 54 reciprocal exchanges in the original four pairs. This distinction matters biologically. Ligand can identify which naturally paired preparations switch even though exchanging intracellular concentrations in the simulated cells can change that response at the same ligand level. [Secondary threshold check](../archive/study-reviews/2026-11-25-restoration-components-fresh/posthoc_native_threshold.json)

## What intrinsic fluctuations changed

In copies of the same eligible targets, we restored full feedback or continued the 25% feedback sham. We held each ligand fixed throughout. Paired noisy branches received identical random increments for GATA6, NANOG and receptor during the first 100 model time units after restoration, followed by quiet integration to the common endpoint.

| Feedback after hour 169 | Fluctuations | Settled NANOG-dominant | Settled double-positive | Settled GATA6-dominant | Histories with any NANOG recovery |
|---|---|---:|---:|---:|---:|
| Full | Off | 19 | 190 | 0 | 3/34 |
| Full | On for 100 units | 161 | 47 | 1 | 34/34 |
| Continued at 25% | Off | 0 | 209 | 0 | 0/34 |
| Continued at 25% | On for 100 units | 0 | 209 | 0 | 0/34 |

These are recoveries of the pre-pulse NANOG marker profile under the specified fixed ligand. One noise realization was drawn per target and shared between arms. Including the 43 previously unsettled targets gave 27/252 quiet recoveries and 182/252 noisy recoveries under restored feedback. Both shams ended double-positive in all 252. [Preparation-level results](../archive/study-reviews/2026-11-25-restoration-components-fresh/histories.csv)

## Did the same cells recover when the tissue stayed intact?

We separately pulsed all 16 cells in each of the 40 qualifying preparations, then restored endogenous shared-ligand signaling throughout. Here the established tissue assay adds noise during exposure and for 200 model units after withdrawal, followed by 400 quiet units. Two groups counted as present when at least two cells in each stayed in band across the final 25 model-unit readings and passed the drift cutoff. All four branches started from the same fine-formation tissues.

| Whole-tissue exposure | Fluctuations | Preparations with both groups | NANOG-origin cells back in NANOG | GATA6-origin cells back in GATA6 |
|---|---|---:|---:|---:|
| High pulse | Off | 0/40 | 0/252 | 0/148 |
| High pulse | On | 40/40 | 134/252 | 56/148 |
| Native-signal sham | Off | 40/40 | 252/252 | 148/148 |
| Native-signal sham | On | 40/40 | 252/252 | 148/148 |

All 640 cells settled double-positive after the quiet whole-tissue pulse. With fluctuations, both groups re-formed in every preparation, yet only 53% of original NANOG cells and 38% of original GATA6 cells recovered their original marker. Both shams preserved all originally tagged cells. The focal and intact assays use different ligand and noise schedules. Their percentages answer different biological questions. [All intact-tissue histories](../archive/study-reviews/2026-11-25-restoration-components-fresh/tissues.csv)

![Focal marker counts and intact-tissue recovery in the independent preparations.](figures/restoration_fresh.png)

## Numerical and biological scope

- Direct integration reconstructed archived checkpoints in the two designated histories within 4.1 × 10⁻⁸ normalized concentration and reproduced both quiet endpoints. The fixed-ligand noise update agreed with an independently evaluated one-step calculation to 4.5 × 10⁻¹⁶.
- The coarser formation timestep qualified 39/48 histories. The fine timestep also qualified history 1006. Of 208 tags qualifying on both clocks, seven in history 1028 changed quiet endpoint and one changed noisy endpoint. The full predictor mirrored the coarser simulation's 26 quiet recoveries in four histories. Agreement with a prediction and agreement between timesteps measure different things.
- In the intact 40-tissue panel, both challenge timesteps agreed on every cell's settled class in every arm. The largest ligand budget discrepancy was 5.2 × 10⁻¹² model units.
- These results concern simulated marker profiles in fixed-size preparations under a specified fluctuation law. Independent evidence for embryo fate or transmission to daughters would require observations of those outcomes. The useful prospective discriminator is to cross measured intracellular states and ligand again in fresh histories, particularly near the old native cutoff.

[Complete assessment](../archive/study-reviews/2026-11-25-restoration-components-fresh/assessment.json) · [Raw data manifest](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/restoration-components-fresh-v1/run.json)
