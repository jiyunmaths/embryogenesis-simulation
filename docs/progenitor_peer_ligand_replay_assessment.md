# Does the original ligand signal undo the GATA6-high response?

**Yes. All 23 tagged cells lost the newly acquired GATA6-high response when they received the ligand history from the corresponding tissue with their peers present.** The peers were physically absent from every replay. Each tag kept its original state and ERK sensitivity. Replaying the ligand produced after peer removal restored both responses in all 23 cells. These were the 23 responders from the earlier removal experiment, representing 13 preparations from 13 histories. [Selection and registered protocol](progenitor_peer_ligand_replay_protocol.md)

| Ligand time course supplied to the peer-removed tissue | Stayed double-positive in intact control | Reached GATA6-high after GATA6-high loss | Reached NANOG-high after NANOG-high loss | Responded both ways |
|---|---:|---:|---:|---:|
| Original tissue under each matching condition | 23/23 | 0/23 | 21/23 | 0/23 |
| Peer-removed tissue under each matching condition | 23/23 | 23/23 | 23/23 | 23/23 |
| Original signal only during GATA6-high depletion, peer-removal signal in the other copies | 23/23 | 0/23 | 23/23 | 0/23 |

The three columns describe alternative trajectories of the **same** cell. Each depletion removed the two originally designated single-high cells. The source and recipient underwent the same challenge, and even the intact control had its own ligand trajectory. The last row combines the corresponding branch replays from the first two rows. All 23 cells stayed double-positive after GATA6-high depletion on the original signal. They therefore lost the new GATA6-high response even though their intact controls remained eligible.

## What changed in the signal

All copies started at the same ligand concentration as their own preparation. In the model each cell's secretion depends on its NANOG level, and the extracellular concentration changes according to mean production per cell minus ligand loss. After GATA6-high depletion, removing the other double-positive cells increased the mean initial production rate for every tag. The edited preparations then had higher ligand at every sampled time from 5 through 2,600. At time 100, the median increase was **11.8%**, with a range of **5.1–30.4%**, relative to each original tissue under the same challenge. The first observed GATA6-high classification on the edited signal occurred between times 20 and 55 across tags. [Saved-array recount](../archive/study-reviews/2026-11-23-progenitor-peer-ligand-replay/recount.json)

![Paired change in ligand concentration and the number of tagged cells reaching GATA6-high during depletion](../archive/study-reviews/2026-11-23-progenitor-peer-ligand-replay/peer_ligand_response.png)

The shared ligand is the only way a peer influences the tagged cell in these equations. Specifying that signal, the initial intracellular state and the ERK gain therefore determines the tagged trajectory. The result identifies which change accompanies rescue in these previously selected simulated cells and shows that restoring the original signal throughout GATA6-high depletion abolishes rescue. The timing of first marker detection does not locate the decisive exposure window. Distinguishing a short early exposure from a sustained increase would require timed signal swaps.

## Verification

All 138 recipient trajectories passed the registered checks. The full recipient and an independently integrated tagged cell agreed on the endpoint classes and intact-control eligibility. The largest normalized tagged trajectory difference between these solvers was 3.35 × 10⁻⁸. A separate reader reconstructed all 138 endpoints from saved cell IDs and concentrations. [Numerical results](../archive/study-reviews/2026-11-23-progenitor-peer-ligand-replay/result.json) · [Per-cell records](../archive/study-reviews/2026-11-23-progenitor-peer-ligand-replay/cells.json)

One comparison came close to the registered 10⁻⁶ archived-path tolerance. The largest difference, 9.9961 × 10⁻⁷, was in the receptor variable of an **untagged** cell during NANOG-high depletion in history 18. A tighter Radau-source/BDF-recipient check lowered the difference from the archive to 5.66 × 10⁻⁸. The original and refined paths differed by up to 1.06 × 10⁻⁶ across the tissue. The tagged cell itself agreed with the archive within 8.50 × 10⁻¹⁰ in both integrations and settled NANOG-high in both. [Refinement check](../archive/study-reviews/2026-11-23-progenitor-peer-ligand-replay/largest_discrepancy.json)
