# How long must the higher ligand signal last after GATA6-high depletion?

**A finite exposure was sufficient for all 23 selected cells from 13 histories.** On the common schedule, none settled GATA6-high when switched back at time 15, 14 did at time 30, and all 23 did at time 50. In each cell there was one transition across the tested durations. Every longer tested exposure preserved the response, through a switch at time 2,000. Cells still received the original preparation’s time-varying ligand after withdrawal of the increase.

Each simulation removed the same two GATA6-high cells as its parent experiment. From time zero to the switch, the tag received ligand produced after its other double-positive peers were removed. At the switch it retained its intracellular state and began receiving ligand from the original, peer-containing preparation at the same time after depletion. All copies ran through time 2,600. The intact and NANOG-high-depleted copies had already qualified on the peer-removal signal. [Registered protocol](progenitor_ligand_switchback_protocol.md) · [Parent ligand replay](progenitor_peer_ligand_replay_assessment.md)

## The duration depends on the cell

The earliest responder was cell 9 in history 21. Its last unsuccessful switch was at 16.252 and its first successful switch was at 16.391. Cell 10 in history 10 needed the longest exposure, between 46.71875 and 46.875. The median cell's interval was 28.4375 to 28.59375. Even within history 10, cell 3 succeeded at 30.78125, more than 16 units earlier than cell 10. Each time refers to model units elapsed after depletion.

| Switch time | 0–15 (tested times) | 20 | 25 | 30 | 35 | 40 | 45 | 50 | 55–2000 (tested times) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Settled GATA6-high, out of 23 | 0 | 4 | 8 | 14 | 20 | 21 | 22 | 23 | 23 |

For every tag, its earliest successful tested switch preceded its first GATA6-high marker crossing under sustained higher ligand. This lead ranged from 2.78 to 7.75 model time units, with a median of 4.64. Switching exactly when the markers first qualified gave 23/23 GATA6-high endpoints. Thus a cell could finish entering the GATA6-high state on the original ligand once it had received enough of the stronger signal. These results measure persistence under that particular ligand trajectory. They leave open how the same cell would respond to a different or opposing signal.

![Withdrawal outcomes across switch times and individual tagged cells](../archive/study-reviews/2026-11-23-progenitor-ligand-switchback/switchback.png)

## Which tagged cells responded

The lower and upper endpoints are simulations. At the lower time the cell settled double-positive. At the upper time and every later time tested it settled GATA6-high. The last column gives first GATA6-high detection on sustained elevated ligand. Times shown here are rounded; the linked results preserve full precision.

| History | Spread index | Tagged cell ID | Last unsuccessful switch | First successful switch | First marker crossing |
|---:|---:|---:|---:|---:|---:|
| 21 | 1 | 9 | 16.252 | 16.391 | 19.45 |
| 21 | 1 | 13 | 17.188 | 17.344 | 20.25 |
| 21 | 1 | 12 | 18.125 | 18.281 | 21.06 |
| 15 | 2 | 1 | 19.375 | 19.531 | 23.33 |
| 23 | 1 | 6 | 21.875 | 22.031 | 25.60 |
| 15 | 2 | 7 | 22.500 | 22.656 | 26.24 |
| 23 | 1 | 12 | 22.500 | 22.656 | 26.09 |
| 7 | 2 | 7 | 24.375 | 24.531 | 27.73 |
| 8 | 2 | 10 | 25.000 | 25.150 | 29.81 |
| 15 | 2 | 6 | 25.000 | 25.227 | 28.64 |
| 18 | 1 | 9 | 27.188 | 27.344 | 31.99 |
| 13 | 2 | 8 | 28.438 | 28.594 | 33.21 |
| 0 | 1 | 15 | 29.062 | 29.219 | 36.96 |
| 12 | 2 | 10 | 29.062 | 29.219 | 34.05 |
| 10 | 2 | 3 | 30.625 | 30.781 | 35.67 |
| 6 | 0 | 11 | 30.938 | 31.094 | 35.79 |
| 12 | 2 | 13 | 30.938 | 31.094 | 35.74 |
| 6 | 0 | 2 | 31.250 | 31.406 | 36.12 |
| 3 | 1 | 3 | 32.500 | 32.656 | 37.54 |
| 0 | 1 | 9 | 33.906 | 34.062 | 41.00 |
| 1 | 2 | 11 | 38.594 | 38.750 | 44.97 |
| 3 | 1 | 13 | 40.938 | 41.094 | 45.85 |
| 10 | 2 | 10 | 46.719 | 46.875 | 51.41 |

## Numerical verification

All 712 primary trajectories reached the settling criterion by time 2,600. A separate reader reconstructed every endpoint and every cell's switch bracket from saved concentrations. The immediate-switch and sustained controls reproduced the earlier tagged paths within 2.09 × 10⁻¹⁰ in normalized units. All 138 independent solver checks agreed on the endpoint class. One initially missed the transient trajectory tolerance. [Primary run](../archive/study-reviews/2026-11-23-progenitor-ligand-switchback/result.json) · [Cell identities, brackets and normalized endpoints](../archive/study-reviews/2026-11-23-progenitor-ligand-switchback/recount.json)

For history 12, cell 13, the initial solver difference reached 1.169 × 10⁻⁶ at a switch of 30.9375, above the 10⁻⁶ limit. We repeated both sides of its bracket with tighter, independent source and recipient integrations. The refined paths differed by 9.47 × 10⁻⁹ at 30.9375 (double-positive) and 5.76 × 10⁻¹¹ at 31.09375 (GATA6-high). All 23 cell-level intervals passed after this check. [Refinement protocol](progenitor_ligand_switchback_refinement.md) · [Refinement results](../archive/study-reviews/2026-11-23-progenitor-ligand-switchback/refinement.json)
