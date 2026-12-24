# Can the frozen predictor recognize recovery from unfamiliar intracellular states?

**At the fixed ligand cutoff, the predictor correctly identified all 136 NANOG recoveries and 309 of 310 double-positive outcomes.** This was a prospective test of perturbations to one NANOG-origin cell from each of 34 independent simulated preparations. Both forecasts and all eligible starting states were recorded before full feedback was restored. The only error was cell 3 in history 1022. After temporary conditioning with 3% higher GATA6 production, it stayed double-positive despite a forecast of NANOG recovery. All 310 cells scored as double-positive stayed in that band at every hourly reading during recovery. [Protocol](distant_state_recovery_protocol.md) · [Sealed forecasts](../archive/study-launches/2026-11-25-distant-state-recovery/predictions.json) · [Primary error record](../archive/study-reviews/2026-11-25-distant-state-recovery/primary_errors.csv)

## How far were the new states from training?

We generated each starting state by letting the circuit relax for 600 simulated hours with reduced GATA6 feedback. In matched copies of each target, we temporarily changed GATA6 production, NANOG production, receptor production or the rate of ERK activation by ±3% or ±8%. Another set received equal and opposite changes to GATA6 and NANOG production. Each target also received a sham with the original production rates. We held each assigned ligand constant throughout conditioning and recovery. On restoration, every condition used identical original kinetics, full GATA6 feedback and quiet dynamics for 1111 simulated hours.

We measured distance to the nearest original training state using GATA6, NANOG, receptor and ERK, each divided by its own training range. The maximum intracellular distance in the previous expanded swap experiment was 0.000044. The new primary sample required a distance of at least 0.10. Of 680 nonsham challenges at the cutoff, 476 started recovery as settled double-positive cells. Another 204 settled in the intermediate marker band during conditioning and fell outside the starting-state definition. Of the 476 double-positive cases, 30 were closer to training than the registered minimum. That left 446 challenges across 34 histories, with distances from 0.108 to 4.92 and a median of 0.863. In 408 cases, at least one starting concentration fell outside its entire training range. All 408 were correctly classified. [Individual starting states, distances and outcomes](../archive/study-reviews/2026-11-25-distant-state-recovery/assignments.csv.gz)

## Accuracy at three constant ligand levels

Each row contains all nonsham states that met the same double-positive and distance criteria at that ligand. Eligibility can change with ligand. Counts refer to repeated challenges to the 34 cells.

| Fixed ligand | Distant challenges | NANOG recoveries identified | Double-positive outcomes identified | Full predictor correct | Ligand cutoff alone correct |
|---|---:|---:|---:|---:|---:|
| 0.0579057 | 448 | 145/145 | 284/303 | 429/448 (95.8%) | 145/448 |
| **0.0583522 (primary)** | **446** | **136/136** | **309/310** | **445/446 (99.8%)** | **136/446** |
| 0.0587987 | 484 | 170/170 | 314/314 | 484/484 (100%) | 314/484 |

At the cutoff, NANOG recall was 100% and double-positive recall was 99.7%. Both exceeded the prespecified 80% criterion. Accuracy averaged equally across histories was 99.8%, with all challenges correct in 33 of 34 histories. The native-ligand cutoff forecasts NANOG for every cell at equality. Always forecasting double positivity would have scored 310/446. No primary endpoint was unresolved. [History-level results](../archive/study-reviews/2026-11-25-distant-state-recovery/histories.csv)

## The errors had a common cause for investigation

All 20 wrong calls across the three distant-state panels were forecasts of NANOG recovery following **3% higher GATA6 production during conditioning**. At the lower ligand level, nine of the 34 cells prepared this way recovered NANOG, while the predictor called 28 recoveries. At the exact cutoff, all 34 stayed double-positive and the predictor called one recovery. At the upper level, both forecast and observation gave zero recoveries. This identifies a particular starting-state preparation and ligand range where the predictor overcalls recovery. The results leave open which intracellular difference determines the boundary within that group.

Distance alone did not order the errors at the cutoff. In the range from 0.10 to below 0.50 the predictor was correct for 123/124 cases. At distances of 0.50 and above it was correct for all 322. Among the unperturbed conditioning shams, it was correct on 34/34 at the lower ligand, 34/34 at the cutoff and 33/34 at the upper ligand. The sham error falls outside the distant nonsham comparison.

![Observed and forecast outcomes at the cutoff and after the conditioning that produced the errors.](figures/distant_state_recovery.png)

## Numerical checks and scope

DOP853 and an independently expressed RK45 calculation agreed on starting eligibility, primary forecasts and every endpoint class. Repeating the test from the same cell IDs on coarser formation inputs preserved primary membership, primary forecasts and all endpoint classes. Each panel reproduced all 34 untouched native controls. The hourly persistence audit reproduced the scored endpoints and followed every qualifying fine-input preparation through the entire recovery window.

The assay tests states reachable by these specified intracellular perturbations in a fixed-ligand model. The 446 primary challenges reuse 34 cells. The result supports prediction under this quiet recovery protocol. Developmental frequencies, recovery under fluctuating ligand and embryo lineage outcomes remain separate questions. [Numerical assessment and strata](../archive/study-reviews/2026-11-25-distant-state-recovery/assessment.json) · [Data manifest](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/distant-state-recovery-v1/run.json) · [Hourly persistence audit](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/distant-state-recovery-v1/hourly.json)
