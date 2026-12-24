# Can a cell left double-positive by an ERK pulse replenish either lost marker state?

Registered November 23, 2026 before computing rechallenge outcomes. Use all 23 tagged cells from the qualified [early ERK challenge](progenitor_nanog_challenge_assessment.md), across 13 histories. Each cell settled double-positive after the one-unit ERK activation block. Use its four intracellular concentrations at model time 2600, after withdrawal and settlement. The pulse is over and its original ERK gain applies throughout the new assay.

## Five starting states of the same cell

The primary comparison is between the post-pulse state and the original double-positive state before depletion at time zero. The original state is a known positive control on the three signals specified below. Include the double-positive state immediately before the pulse, the settled double-positive state from the age-matched intact peer-removed preparation, and the age-matched GATA6-high state reached without the pulse on the same prior GATA6-depletion trajectory. The last comparison isolates the change produced by the one-unit block under otherwise identical history. Preserve each full state, tag ID and gain without equilibration at restart.

## Three matched signals

Use the peer-removed tissue from the [qualified paired ligand replay](progenitor_peer_ligand_replay_assessment.md). For each tag, reconstruct the ligand trajectory from (i) its intact control, (ii) loss of its two designated GATA6-high cells, and (iii) loss of its two designated NANOG-high cells. Give all five starts the same three waveforms in separate copies. The cue clock restarts at zero in all arms and continues through settlement. No receiver alters the donor pool. These are depletion-response replays with full donor ligand dynamics.

A tag responds both ways if it stays double-positive at all five-unit intact-control observations and settles GATA6-high and NANOG-high in the respective depletion copies. Report every marker triplet and all three components, including raw directional endpoints for starts that fail the intact control. Compare the same tag across starts. For each successful direction, report the first five-unit sample after which the target marker persists for the rest of the replay. These are finite-window marker responses under the supplied signals. Report absolute cell counts and contributing histories.

## Checks

Check archive hashes, rosters, target IDs, checkpoint times, gains and starting markers. Reconstruct each continuous donor waveform using the BDF solution, verify it against the archived physical trajectory and prior replay, and check normalized source path agreement at 1e-6 and ligand balance and bounds at 1e-9. Reproduce the original positive-control tagged trajectories within 1e-6 normalized units and all 23 original two-way responses. Independently solve every receiver with BDF and Radau. Require full path agreement ≤1e-6 in normalized units, identical endpoints and intact-control eligibility, physical bounds within 1e-9 and two qualifying final windows. In each 100-unit window, require constant class and normalized rate and span ≤1e-6. Initially score all copies at 2600, using windows ending at 2400 and 2600. Extend the complete tag to 3400 if any copy is unsettled. Verify counts, tag pairing and controls independently from the saved concentrations.
