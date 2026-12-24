# Is the ligand climb or the high plateau sufficient for sustained recovery?

Branch at +72 simulated hours after 40-hour four-change withdrawal in the same 48 preparations. Use the previous rise-only background (early dip omitted), original cellular states, gains, restored kinetics, absolute-time stochastic streams, two numerical resolutions and hourly observations through +336 h. Denominators are histories; each contains 16 individually indexed cells.

## Defining the signal before scoring

For a given history and level, B is its ligand at +72 h, H is the median of its 49 hourly ligand readings from +288 through +336 h, and the natural rise starts at the prior study's return crossing of B. The primary arrival time A is the first hourly reading at or above B + 0.90(H−B) followed by eight more consecutive qualifying hourly readings. Apply the handoff at the first of the nine readings. This rule uses only the prerecorded ligand, never the cell recovery readout. It is a retrospective operational definition of when a noisy trajectory has approached its high level.

- **Climb alone.** Replay the above-baseline natural climb until A, then return to B through +336 h.
- **Direct step.** From +72 h onward impose H immediately.
- **Climb then plateau.** Replay the same climb until A, then hold H through +336 h. The direct step and staged treatment share the identical plateau level within each preparation.
- **Timing controls.** Keep B until the natural start of the climb, or until A, then step to H and hold. These respectively match when the climb first exceeds baseline and when the plateau itself begins. Use the preceding study's verified flat and unmodified rise-only trajectories as baseline and fluctuating-plateau references.
- **Boundary sensitivity.** Repeat climb alone with A determined at 80% and 95% of the excursion (same nine-read rule). Keep all three outcomes even if they differ.

Changes at a handoff affect the next integration step. Preserve the original physical cell state and account for ligand supplied or removed including an immediate step at +72 h. Verify the archived references by hash and verify exact equality of each new cell path with its appropriate reference up to the input divergence. Require finite physical states and scaled ligand balance residual below 1e-10 including the reservoir exchange.

## Outcomes

The primary event requires the same two or more NANOG-dominant cells and the same two or more GATA6-dominant cells in a preparation across 25 consecutive hourly readings (24 elapsed simulated hours) after +72 h. Keep the original high/low marker thresholds. Report first qualifying start times among responders and the final 24-hour status. Repeat using only cells matching their original lineage-marker tags assigned at withdrawal. Report terminal marker composition, ever-mixed counts and outcomes by history. For each timed arm separately count histories sustaining a full 24 h entirely after its handoff, including any later qualifying window. For climb alone also classify the first qualifying window as completed by removal, straddling removal, or starting at/after removal. Count sustained episodes before versus after delayed control steps so baseline events are visible. Report paired differences in recovery for the main contrasts and timings among joint responders using 10,000 history bootstrap draws. Time at each read is its nominal hour.

Use fine as primary. Compare each history's ever, sustained, entirely post-handoff sustained, and endpoint event indicators at fine and coarse timesteps. Flag any of those measures with more than two discordant histories or endpoint cell class discordance over 3%. Report timing discrepancy. Independently reconstruct the identities and 25-reading windows from saved cell trajectories. The comparisons distinguish a transient climb from the tested constant plateau and its timing; their integrated ligand exposure can differ. Finite follow-up and hourly sampling bound conclusions about persistence.
