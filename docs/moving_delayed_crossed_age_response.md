# Moving delayed crossed-age challenge

Register before new moving outcomes. The [frozen delayed assay](delayed_crossed_age_response_assessment.md) found retained late-state response distinctions after a 24-unit wait in early tissue, with early states in late tissue unresolved. This test asks whether those two results survive a wait with mechanics, transport, volumes, polarity and all neighbor chemicals evolving together.

## Scope and preparations

Use the same three existing polarity histories, **1101–1103**, and the high-recipient cell. Original t78 low/high donor IDs are 23/24, 26/21 and 26/15 respectively. The labels track retrospectively selected donors; they are not prescribed cell identities. Cross only **t78 donor states into t18 environments** and **t18 donor states into t78 environments**, each with both donor preparations. This focused design cannot estimate a separate state-age effect, environment-age effect or interaction; doing so would require both same-age arms.

Transfer only target activator/inhibitor concentrations and their compensation terms. The original recipient geometry, polarity, lineage and nontarget chemistry are retained. Concentration copies and later amount pulses are external interventions, not physical cell exchanges. All 16 cells' chemistry evolves freely, with no clamped reservoir. No divisions or target-volume changes are permitted in this mature-tissue experiment.

## Reuse and execution

Reuse the **24 accepted unpulsed six-unit moving paths** from [moving crossed-age response](moving_crossed_age_response_assessment.md), including their full optimized checkpoints. Continue each from its own elapsed-six endpoint for another **18 units**, so the full wait is 24 units from transfer. Match the junction chemistry exactly and the volumes, contacts, polarity and centers within 1e-12; retain the full original prefix and check the combined 161-observation wait at both timesteps. Restart from an actual moving checkpoint, never a frozen waiting endpoint. The fine and refined clocks retain their own complete states and numerical corrections throughout.

After all waits pass, fix one common absolute activator dose per history before any new pulse responses are computed. Its rule is the smaller of the accepted frozen assay's dose and **9% of the minimum target activator amount across the four crossed-age preparations, both clocks, and both original transfer and moving post-wait states**. This preserves a margin below the hard 10% bound. Store the sampled amounts, source hashes, limiting amount and dose in an immutable derived record; do not tune a dose to response outcomes. If the amended moving dose is smaller, recompute the frozen reference too. No response is obtained by linear rescaling of an older nonlinear result.

| New component | Moving paths, including both clocks | Duration per path |
| --- | --- | --- |
| Continue accepted unpulsed prefixes | 24 | 18 units (full wait: 24) |
| Post-wait control and positive/negative challenges | 72 | 6 units |
| Matched-dose immediate positive/negative challenges | 48 | 6 units |
| **Total new moving paths** | **144** | |

The 24 original immediate unpulsed controls are reused. Paths, doses, signs and numerical clocks are nested interventions; the replication unit remains **three existing developmental histories**, not 144 independent observations. These known histories and selected extremes are not an independent validation cohort.

Use the accepted optimized GPU backend: PyTorch float64 chemistry and matrix operations, custom CUDA mechanics/geometry/polarity, phase carry and compensated chemistry, and the single-pass level-1 lossless checkpoint writer. Numerical kernels and physical parameters remain unchanged. Run serially on production GPU `GPU-2991ab3d-dcbd-41f3-eac1-133be278f56e`, with one CPU math thread. Data go to `/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/moving-delayed-crossed-age-response`.

## Outcomes and interpretation

For each pulse, subtract its own unpulsed target **chemical amounts**, using each trajectory's evolving volume, and divide both components by the absolute activator dose. Subtract the low-preparation response waveform from the high-preparation waveform in the same crossed-age context. Measure its time-integrated RMS over the six-unit challenge.

Primary: the 12 delayed state-separation comparisons (three histories × two crossed-age contexts × two pulse signs). Secondary: the 12 matched-dose immediate comparisons. Use the existing threshold max(0.01, five times the RMS contrast discrepancy between clocks), require both clocks to agree on classification, and require each normalized response waveform's maximum clock discrepancy to be at most 0.01. An unresolved effect is valid; a change from the frozen classification is a scientific outcome, not a numerical failure. Do not require the moving and frozen outcomes to agree.

For a fair frozen comparison, recompute both immediate and delayed frozen challenges at each newly registered dose. Frozen delayed challenges use each accepted DOP853/Radau wait's own full endpoint; they retain inherited waiting error. These are full frozen-wait counterfactuals. Separately, each moving path has a frozen-geometry numerical companion beginning at that path's start; a companion frozen at the moving waiting endpoint is a solver check, not a substitute for the full frozen-wait counterfactual.

Record descriptive target and unweighted nontarget log-concentration separation over the complete moving wait. No equilibrium or identity cutoff is added. Neighbors and geometry can diverge between preparations, so retained responses support coupled-tissue history dependence. They do not isolate target-cell memory, prove autonomous identity, establish lineage inheritance or identify a polarity-specific cause. If retention survives, the next distinct question is to match current neighbor states at challenge time and test whether the target alone retains response information.

## Numerical gates and completion

Retain the accepted clocks **dt=0.001875/0.0009375**, observation interval 0.15, and physical, boundary, connectivity, positive-chemistry, conservative-transport and full-window timestep gates. Paired maximum log-chemistry error must stay below 0.005, relative volume error 0.005, relative transport error 0.01 and polarity error 0.01. No observation may be unmatched.

Each new wait continuation and challenge receives the inherited eight-step NumPy/GPU prefix and exact restore check. Replay eight steps from tail elapsed9 (full wait elapsed15), or challenge elapsed3. Both clocks start their challenges from their own complete waiting endpoints; sharing one clock's endpoint is forbidden. Frozen log-concentration and dose-normalized waveform solver discrepancies must remain below 1e-5. Changes in the common dose cannot relax a numerical gate.

Protocol, inputs and source are pinned. Derived dose and challenge manifests are written before challenges and cannot be silently replaced. A numerical failure stops the coordinator and cannot be overridden by resume. An interrupted incomplete path is preserved and restarted from its registered source; completed paths are reused only after identity and evidence-hash checks. Execution ends at `completed_pending_review`; a separate saved-checkpoint, amount-accounting, full-wait/timestep and independently implemented BDF response audit is required before scientific acceptance. That audit does not rerun full mechanics.

Prepare with `python -m embryo.moving_delayed_crossed_age_response prepare`, then `run`; use `resume` only after an execution interruption has been checked. An initial runtime estimate will be recorded with the launch and refined from actual throughput. No onset-time grid or additional histories are triggered automatically.
