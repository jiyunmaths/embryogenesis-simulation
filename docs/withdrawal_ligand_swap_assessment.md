# Exchanging the post-pulse ligand trajectory exchanges the target cell’s settled marker state

All 40 preparations passed the reciprocal test in both pulse directions. Each target started the replay with the GATA6, NANOG, receptor and ERK values it had reached at withdrawal. The intervention changed only which ligand trajectory that target perceived. In every crossed case, the target reached the same settled marker class as the corresponding cell that had originally experienced the donor signal. [Frozen protocol](withdrawal_ligand_swap_protocol.md)

| Cell before the pulse | Original pulse exposure of the recipient | Ligand replay after withdrawal | Settled target at +1440 simulated hours |
|---|---|---|---|
| NANOG-dominant, high pulse for 48 h | One cell | Whole-preparation trajectory | 235/235 double-positive |
| NANOG-dominant, high pulse for 48 h | Whole preparation | Matched single-cell trajectory | 235/235 GATA6-dominant |
| GATA6-dominant, low pulse for 24 h | One cell | Whole-preparation trajectory | 142/142 GATA6-dominant |
| GATA6-dominant, low pulse for 24 h | Whole preparation | Matched single-cell trajectory | 142/142 NANOG-dominant |

![The two marker trajectories in each of the four post-withdrawal exchanges.](figures/withdrawal_ligand_swap.png)

## What changed for the same cell?

After the high pulse, a singly pulsed NANOG-origin cell would ordinarily stay GATA6-dominant. Giving it the whole-preparation signal made it revisit NANOG dominance at +25 hours and later settle double-positive. The reciprocal exchange left the whole-preparation pulse target GATA6-dominant, with no hourly return to NANOG. Thus the whole-preparation signal carried both the temporary NANOG excursion and the subsequent loss of dominance.

After the low pulse, a singly pulsed GATA6-origin cell would ordinarily stay NANOG-dominant. Giving it the whole-preparation signal restored GATA6 dominance. Giving the whole-preparation pulse target the single-cell signal instead kept its final state NANOG-dominant. All 142 recipients of whole-preparation ligand first regained strict GATA6 dominance between +114 and +145 hours. None receiving single-cell ligand entered the GATA6 band during the 1,440-hour follow-up. [Cell-paired decisions](../archive/study-reviews/2026-11-25-withdrawal-ligand-swap/targets.csv)

## What the exchange establishes

The paired single-cell and whole-preparation treatments applied the same pulse to the target. Their target checkpoints at withdrawal consequently had nearly identical intracellular states, even as their tissues had developed different ligand concentrations. The exchange tests whether that subsequent difference in input is sufficient to redirect those already switched cells. In this circuit the ligand is the only input from the surrounding cells. Replaying its full history was sufficient in both directions, including when the target's own secretion could no longer alter the input it perceived. The assay leaves open which part of the ligand history is sufficient, and whether a cell starting farther from these checkpoints would follow it.

Each target and donor was matched by pulse direction, preparation, cell ID, timestep and source solver. Each recipient kept all 16 cells and its own physical pool. Its 15 neighbors sensed that evolving pool throughout. The primary replay used cubic interpolation through the stored hourly ligand values. The two own-trajectory controls replayed the original single-cell and whole-preparation signals into their corresponding checkpoint. The two swaps used the very same signals with the opposite checkpoint. Each of the 40 chemical preparations contributed repeated cell targets. The final marker classes are finite-time outcomes in a nondividing model. [Preparation-level outcomes](../archive/study-reviews/2026-11-25-withdrawal-ligand-swap/preparations.csv) · [Prior single-cell high pulse](single_nanog_pulse_assessment.md) · [Prior single-cell low pulse](single_gata6_pulse_assessment.md)

## Replay checks

All 754 own-trajectory controls on the primary fine formation timestep reproduced their archived final class, and all 754 crossed continuations matched the donor class at +1440 hours. These are two replays per tagged cell in each category. The final native classes differed between donor contexts for every target, so all registered cells were informative. Each original pulse had already switched its target into the opposite strict band through the last five pulse readings and each untreated counterpart had retained its original state.

The final outcomes also agreed under DOP853 and RK45 and on the coarser formation timestep (235 NANOG origins and 141 GATA6 origins). In preparation 38, three GATA6-origin targets receiving the whole-preparation ligand re-entered GATA6 dominance at +124 hours on the fine clock and +119 hours on the coarse clock. Their +480-hour settling classifications also differed. All agreed by +960 hours. One additional GATA6-origin target qualified only on the fine formation timestep.

The continuously regenerated donor signals agreed with the archived hourly ligand samples to within 1.61 × 10⁻¹¹ model units. Across both formation timesteps the maximum normalized receiver-state difference between continuous driving and cubic replay was 1.14 × 10⁻⁶. They agreed at every hourly marker classification and all three settling assessments. An additional audit reconstructed the primary 4,524 target, arm and horizon records and checked the focal receptor input used to evaluate drift. In every stored run, the hourly receiver band matched the corresponding donor's archived target band. The maximum normalized difference between the single- and whole-pulse target states at withdrawal was 2.75 × 10⁻¹⁰. These checks explain why the signal swap could be tested without a measurable confounding difference in the starting intracellular state.

The audit entry point also exports the report from the registered scoring functions. It converts NumPy integer comparison counts into JSON integers and verifies the two original CSV tables byte for byte. This resolves a report-writing error after the simulations completed. [Assessment and numerical comparisons](../archive/study-reviews/2026-11-25-withdrawal-ligand-swap/assessment.json) · [Independent trajectory audit](../archive/study-reviews/2026-11-25-withdrawal-ligand-swap/trajectory_audit.json) · [Registration](../archive/study-launches/2026-11-25-withdrawal-ligand-swap/registration.json) · [Data manifest](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/withdrawal-ligand-swap-v1/run.json)
