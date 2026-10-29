# Fresh-history chemical-state exchange: completed assessment

**Exchanged cells remain closer to the donor's chemical state than to their original recipient-context state in all selected pairs, in all three histories and all four endpoint contexts.** Both exact and amount-conserving swaps agree, as do both source timesteps. This is donor-nearer chemistry within an interacting network, not proof that an autonomous cell identity was transferred.

[Registered design](fresh_cell_exchange.md), [saved results](../archive/study-runs/2026-10-14-fresh-cell-exchange/summary.json), [third-solver review](../archive/study-reviews/2026-10-14-fresh-cell-exchange/review.json), [implementation](../embryo/fresh_cell_exchange.py).

## What was done

Start at the accepted physical t=258 endpoints. Freeze volumes and conservative transport; evolve chemistry alone for 960 additional model units. Each of 24 graphs receives six arms: unchanged control, sham, exact two-species concentration swap, pair-amount-conserving swap, and two small amount-conserving perturbations. This gives 144 trajectories nested within **three independent developmental histories**, not 144 independent experiments.

Select one chemically contrasting cell pair per history/context using the registered geometric-context rule before outcomes are computed. The geometric features are volume, transport exit rate and contact degree; eligible pairs have at least median standardized context distance. Use the same selected IDs for the corresponding coarse endpoint. A branch's name describes the mechanical history that shaped its graph; mechanics is not evolving in this experiment.

For each exchanged cell, compare its continuous activator/inhibitor state with contemporaneous donor and recipient states in the unexchanged control. Donor-nearer requires a log RMS distance advantage greater than 0.01 at **every sample in the final 240-unit window**, resolved reference separation, and stationary, locally stable chemical endpoints. It is not a claim of equality to the donor or a discrete fate assignment.

## Results by history

Both cells in every listed pair are donor-nearer under both swap methods and both source timesteps.

| History | Endpoint context | Selected cell IDs | Outcome for both recipients |
| --- | --- | --- | --- |
| 1101 | off | 19, 30 | Donor-nearer |
| 1101 | tension adhesion | 19, 30 | Donor-nearer |
| 1101 | polarity | 23, 24 | Donor-nearer |
| 1101 | full | 23, 24 | Donor-nearer |
| 1102 | off | 21, 26 | Donor-nearer |
| 1102 | tension adhesion | 21, 26 | Donor-nearer |
| 1102 | polarity | 15, 21 | Donor-nearer |
| 1102 | full | 23, 25 | Donor-nearer |
| 1103 | off | 20, 29 | Donor-nearer |
| 1103 | tension adhesion | 20, 29 | Donor-nearer |
| 1103 | polarity | 15, 26 | Donor-nearer |
| 1103 | full | 15, 26 | Donor-nearer |

All exchange endpoints settle to locally stable patterned states. Fine-clock final activator contrasts range from 1.833 to 2.283 in SD(log activator). Neither swap produces uniform collapse in this selected set.

The distance qualification matters: final two-species log RMS distances to donor controls range from **0.0467 to 2.8181**, versus **2.2669 to 5.6713** to recipient controls. Some donor-nearer outcomes are therefore still far from the donor state. The appropriate interpretation is a persistent change to a different patterned network state, not faithful copying of an unchanged cell identity. Other cells can adapt during relaxation; the assay does not hold the surrounding chemistry fixed.

Exact swaps alter total initial chemical amounts by at most 0.2144% in the fine endpoints because cell volumes differ. Conservative swaps preserve those amounts to relative error below 1.7e-16 in the fine endpoints and give the same classifications. Their rescaled initial states are not exact donor concentrations. Reactions subsequently change total amounts in both arms.

Shams reproduce the unexchanged trajectories exactly. Both small perturbations recover the control in every context; the largest fine-clock final volume-weighted log RMS difference is below 9.5e-13. Large exchange interventions therefore access different stable chemical outcomes where the sampled small perturbations return to the original one.

## Numerical checks

Three focused software tests pass, covering amount conservation versus exact transplantation, pair-selection invariance to cell ordering, and classification across the full late window. All twelve coarse/fine comparisons agree. Each of the 144 trajectories is integrated independently with DOP853 and Radau; maximum discrepancy is 5.97e-9 in log concentration, below the unchanged 1e-5 limit.

A separate review implementation reconstructs starts, initial amount changes, stationarity/stability and donor/recipient comparisons from saved arrays. It also reruns all **72 unchanged/exact/conservative trajectories with BDF**, using independently written equations and Jacobians. Maximum BDF discrepancy is 5.97e-9. Pinned code and inputs remain unchanged. This is a third-solver numerical review, not a new biological replicate. Production took 37.0 seconds with two one-thread CPU workers; the review took 10.3 seconds. Original production status is preserved as pending review; scoped acceptance is recorded here and in the assessment JSON.

## Interpretation and next test

Together with small-perturbation recovery, the exchange outcomes support multiple accessible, locally stable patterned chemical configurations on these frozen networks. The original recipient geometry does not uniquely restore the original cellwise chemical arrangement following a large perturbation. This extends the distinction between pattern maintenance and a unique spatial assignment of chemical states.

However, these are one selected pair per context in three histories, with fixed geometry and no later division. Donor-nearer chemistry does not establish autonomous memory, inherited fate, differentiation, or donor-like response behavior. It does not contradict network-supported context sensitivity: the whole coupled chemical network can stabilize a rearranged pattern.

**Next priority:** a matched local-response assay after exchange. Apply the same fractional activator perturbation to each exchanged cell and to donor/recipient controls, compare normalized two-species response time courses, and account for unequal absolute doses. This tests whether donor-nearer baseline chemistry also carries donor-like behavior. Network/context manipulations and moving-geometry exchange remain subsequent causal tests. No follow-up is automatically launched here.
