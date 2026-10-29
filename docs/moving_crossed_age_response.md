# Moving confirmation of crossed developmental ages

Registered before the new moving outcomes are inspected. The [accepted frozen screen](crossed_age_response_assessment.md) found that selected late chemical states respond differently even in the early environment, while selected early states do not resolve in the late environment over the first six units. This experiment asks whether those two results survive when mechanics, transport, volumes, polarity and neighbor chemistry evolve together.

## Focus and replication

Use the existing polarity branches of histories **1101, 1102 and 1103**. The unit of replication is a developmental history. These are follow-up interventions in known histories, not three new independent confirmations of a population claim.

Use only the high-recipient position, where the frozen screen found the largest environment modulation. The low/high donor labels remain the original t78 activator ranks: history1101 IDs23/24; history1102 IDs26/21; history1103 IDs26/15. An early state retains that label even if its current rank differs. This selection is explicit and retrospective; it is not a test of all cells or all recipient positions.

Cross target-state age (t18 or t78) with recipient-environment age (t18 or t78). Environment means the starting phase fields, cell volumes, contact network, polarity, lineage, and all nontarget chemistry. Transfer only the target activator/inhibitor concentrations and their numerical corrections from the selected donor. The donor cell's geometry is not transferred. Transfer amounts and the subsequent pulse are recorded separately; this concentration copy is an external intervention, not a conservative physical cell exchange. Neighbors remain finite and evolve freely.

## Small moving design

| Component | Design |
| --- | --- |
| New cross-age preparations | t78 states in t18 environment; t18 states in t78 environment |
| Target states | Original low and high selected donor cells at each age |
| Challenges | No pulse, negative pulse, positive pulse |
| Common absolute activator doses | 1101:0.00041760009181237125; 1102:0.0004430254169254179; 1103:0.0005392555844744958 |
| Horizon and observations | Elapsed0–6, every0.15; 41 observations |
| Paired clocks | dt=0.001875 and0.0009375, identical starting preparation |
| New moving paths | 3 histories ×2 age exchanges ×2 states ×3 challenges ×2 clocks =72 |
| Reused comparisons | First six units of72 accepted same-age high-recipient moving paths |

The doses are unchanged from the timing and frozen experiments and must remain at most10% of each transferred target activator amount. Mechanics uses the accepted optimized GPU backend, PyTorch double-precision chemistry and matrix operations, custom CUDA geometry/mechanics, phase carry and chemical compensation, and the single-pass level-1 checkpoint writer. No kernel or physical parameters are changed. The adapter shortens the observation horizon and moves the exact-replay checkpoint to elapsed3.

## Registered outcomes and decisions

For each pulse, subtract its own unpulsed control's target chemical **amount**, using each trajectory's evolving volume. Divide both chemical components by the absolute delivered activator dose. Subtract the low-state response waveform from the high-state response waveform within the same recipient environment and donor-state age. Compute the time-integrated RMS distance over elapsed0–6.

The two primary contrasts are state separation for t78 donors in the t18 environment, and for t18 donors in the t78 environment. There are12 nested primary comparisons (three histories, two cross-age preparations, two signs). Expected frozen classifications are resolved late-state differences and unresolved early-state differences. A change under motion is a scientific result, not a reason to alter the design or fail a numerical gate.

Reuse same-age moving responses to report all four state separations, both state-age effects, both environment-age effects and the age interaction: nine waveform contrasts per history/sign,54 nested records total. Context/age effects compare signed waveforms, not differences or ratios of scalar RMS distances. These secondary contrasts describe how the bundled environment modulates response; they do not separate geometry from neighbor chemistry. Report moving/frozen waveform differences without requiring them to vanish.

Each classification uses the inherited effect floor0.01 or five times the RMS difference between timestep estimates, whichever is larger. Both clocks must agree on whether the effect exceeds that threshold, and individual normalized response waveforms must differ by no more than0.01. An unresolved effect is a valid outcome, not proof of equality or absence of biology.

If both primary classifications survive motion, the bounded claim is that supplied chemical state contributes to the immediate response distinction in both tested developmental environments. If they change, identify the history, sign and trajectory interval before proposing a mechanism. In either case, do not infer durable memory, commitment, autonomous identity, polarity necessity, onset time or generality to other histories. A six-unit challenge cannot answer those questions. No timing-grid expansion or longer continuation is triggered automatically.

## Numerical gates and records

Inherit physical, boundary, cell-connectivity, conservative-transport, chemical positivity and full-window timestep limits unchanged from the accepted timing protocols. Every new preparation receives the same eight-step NumPy/GPU full-state prefix and exact restore check; replay eight steps from elapsed3 exactly. No division or target-volume change is permitted. Record41 matched observations, source/protocol hashes, all state-copy and pulse amounts, checkpoint evidence, comparisons and responses.

Each path also solves the identical frozen problem with DOP853 and Radau. At response assessment, compare frozen normalized waveforms against the independently audited Radau arrays from the preceding screen with maximum error1e-5. A separate completed saved-data/checkpoint and response review is required before acceptance; the coordinator ends at `completed_pending_review`.

Accepted same-age data and native wrappers are read in place and hash checked. New data go to `/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/moving-crossed-age-response`. Completed results may be reused after interruption only if protocol, preparation and every evidence hash match. An incomplete path is preserved under `interrupted/` and restarted from its registered initial condition. Recorded numerical failures stop the coordinator and cannot be bypassed by `resume`.

Prepare and launch with `python -m embryo.moving_crossed_age_response prepare` then `run`, on production GPU `GPU-2991ab3d-dcbd-41f3-eac1-133be278f56e` with one CPU math thread. Initial runtime estimate is roughly5–8hours, to be updated from the first completed clock pair. Prefix/checkpoint overhead prevents runtime from scaling exactly with the shorter horizon. Execution status belongs in the lab notebook; no new scientific claim is accepted at launch.
