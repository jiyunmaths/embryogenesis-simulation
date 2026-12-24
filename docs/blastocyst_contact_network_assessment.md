# Can connected contacts concentrate fluid in one pocket?

**Yes in a sealed four-cell preparation. Opening one vent changed the result even though it released little water.** The comparison started with six nearly equal pockets at the contacts of a regular tetrahedral four-cell tissue. Each pocket could exchange with four neighbors. Exactly equal sealed pockets remained equal. Starting with about a 1% difference between the largest and smallest radii, one pocket acquired most of the fluid. Reversing that difference moved the winner to the opposite contact. These are paired interventions on one constructed geometry. [Frozen protocol](blastocyst_contact_network_protocol.md) · [Machine-readable results](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/blastocyst-contact-network-v1/tetrahedron/results.json)

## Where the water went

All arms started with 25.133 units of water and the same solute concentration. The vent, when open, stayed at contact 01 in both directions. The table gives the fine-clock outcomes at time 12. The largest-pocket percentage uses the water still inside the tissue. The bath percentage uses the initial total. Each paired entry gives the original and reversed radius bias, in that order.

| Channels between pockets | Vent | Largest contact | Largest share of retained water | Net water received there through channels | Initial water lost to bath |
|---|---|---|---:|---:|---:|
| Open | Sealed | 01 / 23 | 99.17% / 99.17% | 20.672 / 20.672 | 0% / 0% |
| Open | Open | 03 / 12 | 55.11% / 55.19% | 9.342 / 9.415 | 2.19% / 1.81% |
| Blocked | Sealed | 01 / 23 | 16.92% / 16.92% | 0 / 0 | 0% / 0% |
| Blocked | Open | 02 / 23 | 20.20% / 20.20% | 0 / 0 | 16.73% / 16.25% |

In the sealed tissue, the eventual winner crossed 80% at time 7.0 in both directions and stayed above it through time 12. Five sites reached the imposed 1% residual-volume floor and closed. That floor fixes the exact 99.17% share once only one site remains active.

In the vented tissue the vent site emptied first, by time 1.19 in both directions. Two opposite sites, 03 and 12, survived. They shared no direct channel. Their last connecting route closed by time 6.90 and both volumes then stayed constant. The residual water at closed sites remains in the totals. With exchange blocked, the largest surviving pocket could increase its *share* as water drained elsewhere even though it gained zero water. This is why the primary output includes the signed water received at each site. [Water trajectories in the fixed network](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/blastocyst-contact-network-v1/tetrahedron/competition.png)

Reducing the residual-volume floor to 0.5% preserved the winners and the dominance calls. The sealed winners then held 99.58%. The two vented winners held 55.27% and 55.35%. Both floors impose the same rule that an emptied site ceases to conduct. Whether a thin liquid film can continue carrying water between surviving pockets is a separate physical question.

## Can we run this comparison on a developmental endpoint?

We screened seven saved 64-cell endpoints, reconstructing tissue from the stored phase fields and their rounding corrections. At each occupied-voxel threshold we counted contact patches with at least four voxel faces between distinct cells. A contact was exposed if its rim reached the connected exterior. We required exposed or buried status and three-cell junctions to survive the threshold and bath-connectivity checks before assigning an archive-derived hydraulic network.

| History | Time | Contact sites at thresholds 0.4 / 0.5 / 0.6 | Consistently exposed | Consistently buried |
|---|---:|---:|---:|---:|
| 1301 | 30 | 26 / 11 / 2 | 2 | 0 |
| 1302 | 30 | 24 / 10 / 5 | 5 | 0 |
| 1303 | 30 | 29 / 13 / 4 | 4 | 0 |
| 1304 | 30 | 23 / 10 / 3 | 3 | 0 |
| 1305 | 30 | 21 / 12 / 6 | 6 | 0 |
| 1306 | 30 | 23 / 11 / 3 | 3 | 0 |
| 1307 | 27 | 20 / 6 / 0 | 0 | 0 |

**Zero of seven histories qualified for hydraulic replay.** No three-cell junction survived all settings. History 1301 had one enclosed empty voxel at the lowest threshold under face-only exterior connectivity. It connected to the bath when diagonal paths were allowed. No other endpoint showed an enclosed void in this screen. This bounds what these phase fields resolve about fluid topology. The contacts represented in the existing chemical matrices can still carry the model's chemical signal. [Seven geometry reports](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/blastocyst-contact-network-v1/topology) · [Eligibility and source fingerprints](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/blastocyst-contact-network-v1/summary.json)

## Verification and next experiment

All 86 fixture checks passed across the nine initial-condition/control combinations, two solver settings and the lower-floor repeat. The independent two-pocket half-volume time was 3.45779844. Reconstruction from the new solver's 0.1-unit samples gave 3.45782238. Across the fixed-network runs, the largest relative local budget error was $3.26\times10^{-9}$. The global water and solute budget errors stayed below $2.3\times10^{-15}$. A separate readback of every stored trajectory reproduced every site's volume change from its edge transfers and vent loss to within $5.4\times10^{-14}$ volume units. A leak-only sphere also matched its analytical radius trajectory and closure time. [Solver](../benchmarks/blastocyst_contact_network.py) · [Topology reconstruction](../benchmarks/blastocyst_contact_topology.py) · [Regression tests](../tests/test_blastocyst_contact_network.py)

Advance to a small 3D preparation with an explicit pocket boundary, a channel whose aperture can be measured, and a controlled opening to the bath. Compare full channel closure with continued flow through a narrow liquid path. Record whether the two surviving pockets resume exchange and whether fluid is retained when the vent seals. This would test the assumption responsible for the two-pocket endpoint before transferring it to a developing blastocyst. [Development plan](blastocyst_test_plan.md)
