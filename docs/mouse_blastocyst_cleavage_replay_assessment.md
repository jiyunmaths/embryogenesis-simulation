# Early wet cleavage from a common saved state

Halving the mechanical timestep from 0.0625 to 0.03125 leaves the same original families fully covered through the sampled window in both histories. It also leaves the number of their covered descendants at time 11 unchanged. The first cleavage refit exposes the same descendants at both timesteps. This compares two steps on the same state at time 9.5 and covers the two wet cuts at 9.5 and 10.5. [Protocol](mouse_blastocyst_cleavage_replay_protocol.md)

## Coverage

Strictly covered cells have exterior area at or below the existing solver cutoff. The dry cohort is the set of inside cells in the first dry 32-cell frame. Fully covered families require every living descendant to stay inside at every saved sample from the common checkpoint, including the extra fine samples. The pre-cleavage cohort is the set of inside cells at the checkpoint, after the cavity has formed.

| History | Cohort | Families covered throughout at either step | Covered descendants at time 11 at either step |
|---|---|---:|---:|
| 1313 | Dry 32-cell inside | 5 of 12 | 8 of 13 |
| 1314 | Dry 32-cell inside | 3 of 8 | 5 of 11 |
| 1313 | Inside just before cleavage | 5 of 10 | 6 of 10 |
| 1314 | Inside just before cleavage | 3 of 9 | 6 of 13 |

The identities of the continuously covered families agree across timesteps. Immediately after the first division refit, the pre-cleavage cohort has 9/10 covered descendants in 1313 and 8/10 in 1314 at both steps. The 1313 refit exposes an undivided cell. The 1314 refit exposes both daughters of a mother that was covered at the checkpoint. The second refit's dry-cohort count in 1314 is six of 11 at the native step and four of 11 at the finer step. Later coverage changes as the tissue relaxes. At time 11, both arms in 1314 have five of 11 of these descendants inside.

## Restart and numerical checks

Both native prefixes regenerate the archived 0.0625 model through this window. Their saved addresses, coverage masks and marker calls agree at every shared time. The maximum archived water difference is 2.07 × 10⁻¹¹ pL. The captured state includes the fitted cell and cavity geometry, exact chemical amounts, fluid and the lineage counters. Both same-clock restarts agree with the uninterrupted path on the recorded discrete checks and both immediate post-cleavage coverage readouts. Maximum differences are 2.53 × 10⁻⁷ µm² for a cell exterior face and 8.39 × 10⁻¹³ pL for cavity water. The saved checkpoint hashes and all registered source pins verify.

Every branch passes the water, ligand and volume checks with an enclosed cavity and zero sampled crossings. End water is 42.28 pL in 1313 and 42.70 pL in 1314. All branches propose 0.15 total relaxation over the window at the same nominal mobility. The accepted interval is 0.14375 versus 0.14297 in 1313 and 0.08594 versus 0.11567 in 1314. Backtracking accounts for those differences. The extra accepted relaxation in fine 1314 leaves the same three families covered throughout. This result applies to the first two wet cuts. Later filling remains a separate convergence question.

Run records and checkpoint digests are in `mouse-blastocyst-cleavage-replay-v1` on the project data drive. The separate [marker recount](mouse_blastocyst_marker_timing_assessment.md) follows full saved trajectories through later stages.
