# Long moving-neighbor withdrawal: assessment

**The registered 72-unit experiment passes its scoped numerical review.** All 36 moving paths and 18 timestep pairs pass in three existing independent histories (1101–1103). The study completed 2026-10-16T06:12:20-04:00, after 29 h 41 min 47 s. Original run status is preserved as `completed_pending_review`; this separate assessment records acceptance of the specified finite-window outcomes.

## Main result

Intact coupling and gradual withdrawal retain distinct target-cell chemical outcomes in all three histories. Abrupt withdrawal causes the low/high preparations to converge at the target in histories 1101 and 1102, but they remain separated in history 1103. Moving and frozen geometry give the same classifications at both timesteps in all nine history/schedule comparisons. Moving geometry changes the numerical separation, without changing the registered outcome category in these cases.

The table gives endpoint separation at the refined timestep; classifications use the entire final 24-unit window, not endpoints alone. Separation is the RMS of the target's log activator ratio and log inhibitor ratio between low/high preparations. Retained separation requires its late minimum >0.1; convergence requires its late maximum <=0.001.

| History | Coupling schedule | Moving endpoint separation | Frozen endpoint separation | Late-window outcome, both arms/clocks |
| --- | --- | ---: | ---: | --- |
| 1101 | intact | 2.76687 | 2.65267 | Retained separation |
| 1101 | abrupt | 1.95126e-06 | 1.75542e-15 | Target convergence |
| 1101 | ramp10 | 7.09649 | 6.98044 | Retained separation |
| 1102 | intact | 2.7636 | 2.64255 | Retained separation |
| 1102 | abrupt | 1.92969e-06 | 1.60119e-15 | Target convergence |
| 1102 | ramp10 | 7.09442 | 6.97007 | Retained separation |
| 1103 | intact | 5.33832 | 5.20409 | Retained separation |
| 1103 | abrupt | 9.2739 | 9.1093 | Retained separation |
| 1103 | ramp10 | 9.27392 | 9.1093 | Retained separation |

Abrupt and ten-unit gradual withdrawal reach the same residual permeability, 1% of the original target-incident conductances. Their different outcomes in two histories support a dependence on the route of withdrawal. This is not a formal rate threshold or proof of an asymptotic attractor: the common elapsed 48–72 assessment window corresponds to different times since withdrawal completion. The gradual schedule has 62 units of completed-withdrawal follow-up; abrupt has 72.

Target convergence does not mean the tissue becomes uniform. After abrupt withdrawal, endpoint population SD(log activator) remains about 1.718 in history 1101 and 1.794 in history 1102, for both preparations. History 1103 instead remains sensitive to preparation: population SD is about 2.917 versus 1.775. These are descriptive population contrasts, not inferred cell types.

## Numerical and saved-data review

The [separate audit](../archive/study-reviews/2026-10-16-fresh-moving-neighbors-long/review.json) verifies all registered source/input hashes and result evidence hashes, independently recomputes full-trajectory timestep discrepancies and outcome classifications from saved arrays, checks chemical positivity, cell correspondence, conservative transport, boundary occupancy and connected cell geometry at every saved observation, and integrates all 36 frozen controls with an independent BDF implementation. Its ramp integration is split at elapsed 10. The original DOP853/Radau controls also agree.

* Maximum chemical log timestep discrepancy: 0.0018995353, below 0.005.
* Maximum polarity discrepancy: 6.6e-06; relative volume discrepancy: 4.041e-09; relative transport discrepancy: 4.682e-07. No unmatched observations.
* Maximum independent BDF/frozen log discrepancy: 5.816e-09, below 1e-5.
* Maximum saved transport conservation/symmetry residual: 6.661e-16, below 1e-10.
* Recorded physical checks: maximum volume error 1.053%, minimum radius 8.513 voxels, no clipping, dilution error at most 4.45e-16.
* Actual-start NumPy/GPU checks and exact restart checks at the start and elapsed 12 and 36 pass in all paths. These GPU checks and every-step physical gates are recorded execution evidence, not rerun by the saved-data audit.

There are 481 saved observations per path. The audit checks their correspondence with the chemistry arrays and recomputes the 18 paired comparisons. Prepared checkpoints and output arrays are hash-verified; the audit does not separately rerun development or re-establish every checkpoint's provenance by full GPU replay. See the [registered protocol](fresh_moving_neighbors_long.md) and [machine-readable assessment](fresh_moving_neighbors_long_assessment.json).

## What this supports and what remains open

The supported claim is **finite-window, history- and withdrawal-route-dependent chemical persistence in evolving tissue**. Continued mechanics does not eliminate the distinction seen in the matched frozen controls for these schedules and histories. The statistical units are three histories; 36 numerical paths are nested preparations, schedules and timestep checks, not 36 independent embryos.

This is a mature-tissue intervention, with low/high chemistry prepared on existing geometry. It does not show spontaneous identity formation from a zygote, cell-autonomous memory, stable biological lineage identity, or asymptotic bistability. Residual chemical coupling is 1%, not zero; polarity signaling and mechanical interactions also remain. No new independent history was added. The experiment cannot by itself identify why history 1103 differs or isolate a polarity-specific cause.

## Next step

Now that the production GPU is free, validate the isolated optimized mechanics candidate on the complete sensitive six-unit transition window at both qualified timesteps, retaining actual-start CPU checks and exact restarts. Then measure speed on the production GPU before adopting the candidate. Do not transfer the spare-GPU 1.32× ratio directly to this completed study.

The next biological-model test after numerical qualification should assess reproducible response differences under matched perturbations in moving geometry, rather than infer identity from persistent concentration differences alone. No new simulation was launched by this review. README, manuscript and results-ledger claims are unchanged; this assessment and notebook preserve the new result separately.
