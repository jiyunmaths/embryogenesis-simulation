# Fresh-history frozen-endpoint coexistence: completed assessment

**Uniform and patterned chemical states coexist on the polarity-tension and full-feedback endpoint networks in all three histories.** All twenty-four endpoint assays pass independent numerical checks and all twelve coarse/fine source-endpoint classifications agree. Two tension/adhesion contexts retain unresolved near-uniform trials at the registered horizon; numerical acceptance does not turn them into settled scientific outcomes.

[Prospective protocol](fresh_zygote_endpoint_coexistence.md), [assessment data](fresh_zygote_endpoint_coexistence_assessment.json), [independent saved-array/BDF review](../archive/study-reviews/2026-10-14-fresh-zygote-endpoint-coexistence/independent_review.json), [review log](../archive/study-reviews/2026-10-14-fresh-zygote-endpoint-coexistence/review.log). Parent maintenance data, prior failures, production provisional records, manuscript and ledger remain unchanged.

## What was tested

Freeze the actual physical t=258 contact operators and volumes from the accepted maintenance study. Use all four contexts in histories 1101–1103, at both source timesteps: 24 endpoint graphs, five starts per graph, 120 chemical trials nested in **three independent histories**. These are no new developmental histories. No mechanics, dilution, division or biological identity labels act during the frozen assay.

Each graph receives the inherited pattern, two 1% log-scale pattern perturbations and two 0.1% log-scale near-uniform perturbations, using seeds 0 and 1. Each perturbation preserves both species' initial amounts relative to its own base state; uniform and patterned bases need not have equal amounts. Reactions can change amounts thereafter. DOP853 and Radau independently solve each case at rtol=1e-12/atol=1e-14, over 240 units with an extension to 960 if unresolved, sampling every two units.

A settled state requires max absolute RHS <1e-6 and largest chemical Jacobian real eigenvalue <−1e-8. Pattern contrast must exceed 0.1; uniform max absolute log concentration must be below 1e-4. Pattern perturbations must return within volume-weighted log RMS 1e-4 of their own control. Coexistence additionally requires **both near-uniform trials to return to uniform**, not just a stable uniform Jacobian. The exact uniform equilibrium is assessed analytically; it is not counted as an additional numerical trajectory.

## Outcomes by developmental history

Both source timesteps give the following classifications:

| Endpoint context | History 1101 | History 1102 | History 1103 |
| --- | --- | --- | --- |
| Activity feedback off | Initiation and maintenance | Initiation and maintenance | Initiation and maintenance |
| Tension + adhesion | Near-uniform trials unresolved | Near-uniform trials unresolved | Initiation and maintenance |
| Polarity tension | Uniform/patterned coexistence | Uniform/patterned coexistence | Uniform/patterned coexistence |
| Full coupling | Uniform/patterned coexistence | Uniform/patterned coexistence | Uniform/patterned coexistence |

All inherited pattern controls and their sampled perturbations settle to stable patterns and pass the return criterion in every context. On polarity/full networks, near-uniform trials instead return to the stable uniform equilibrium. Thus the **same frozen network supports two distinct locally stable chemical outcomes depending on the starting state**, within the sampled basins and declared tolerances. This directly supports the initiation-versus-maintenance interpretation of the preceding moving result: developed chemical differences persisted after its instantaneous uniform growth modes disappeared, and the final networks now demonstrably support both uniform and patterned states.

Feedback-off networks support initiation from the sampled near-uniform starts in all three histories, as well as maintenance. Polarity tension is therefore not necessary for chemical organization in this cohort. Mechanical branch names describe the network's inherited developmental context; polarity is not an independent parameter of the frozen chemical ODE.

## Retained horizon limitations

Tension/adhesion histories 1101 and 1102 maintain stable inherited patterns, but both near-uniform trials remain unresolved at 960 units. Their uniform equilibria are **linearly unstable**, not stable. Fine-endpoint maximum growth rates are approximately 0.00286465 and 0.000254862, corresponding to linear e-folding times of about 349 and 3,924 model units. Their final sampled activator contrasts are only 0.00278/0.00459 and 0.000127/0.000130, respectively. Slow growth is consistent with this horizon limitation; those linear times do not predict the full nonlinear settling time.

Do not call these cases failed initiation, uniform attraction or coexistence. No horizon, threshold or solver tolerance was changed to obtain a preferred phase. History 1103 tension/adhesion reaches initiation and maintenance within the registered windows. A longer near-critical initiation follow-up is a separate optional study, not a prerequisite for the already supported polarity/full coexistence result.

## Numerical review

Twenty-five software tests pass, including amount-preserving perturbations, stronger coexistence classification, unresolved-outcome handling and stopping before another pair after numerical failure. All final input histories/checkpoints match the accepted maintenance audit, and extracted concentrations/IDs match their checkpoints exactly. The source/protocol snapshot is retained under `archive/study-source-snapshots/2026-10-14-fresh-zygote-endpoint-coexistence`.

The independent review imports no embryo solver or classifier. It verifies source/input hashes, conservative graph symmetry and uniform-state Jacobian spectra, reconstructs every start, recomputes all endpoint stationarity/stability/contrast/return measurements and all twelve paired classifications, and reruns **all 120 trials with BDF** at rtol=5e-13/atol=5e-15. Maximum saved-trajectory versus BDF log discrepancy is **4.0104638e-07**, below 1e-5. Every source and input hash is rechecked afterward. This third integration method supplements the recorded DOP853/Radau comparisons; the unresolved cases retain their original scientific status.

Execution took **43.4 seconds** with two one-thread CPU workers. The independent audit took **41.7 seconds**. This small frozen-network calculation does not modify or rerun the PyTorch/custom-CUDA moving backend.

## Scope and next priority

The accepted result is **local frozen-network chemical coexistence in 3/3 histories under both polarity-associated contexts**, with two sampled perturbations per basin. It is not global basin mapping, whole moving-system stability, indefinite persistence, autonomous cell memory, irreversible commitment or biological differentiation. It also does not prove that individual cells keep the same identities while population contrast persists.

Next analyze **individual-cell state persistence and spatial organization** in the already qualified developmental/maintenance trajectories, before choosing cells for new matched perturbation and context-exchange assays. Do not impose two cell categories or count nested cells/perturbations as independent histories. No subsequent experiment is launched by this assessment.
