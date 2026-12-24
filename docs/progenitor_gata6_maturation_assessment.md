# Do GATA6-high cells become harder to redirect as they mature?

**Three of the 23 tagged cells recovered GATA6-high after a one-unit ERK block when challenged from a settled GATA6-high state. None recovered when challenged at first marker crossing.** The three cells came from two of the 13 simulated histories. A five-unit block redirected all 23 cells to NANOG-high at every stage, including after settlement.

## The same cell challenged at three stages

For each tag we followed the successful unpulsed trajectory after its earliest sufficient higher-ligand exposure. That trajectory receives the original tissue's ligand after the exposure ends. Its first GATA6-high marker crossing occurred at 27.79–58.78 model time units after GATA6-high depletion across the cohort. For the late challenge, we used the verified settled state at model time 2600. A copy at each stage received no block, a one-unit block, or a five-unit block of new ERK activation. In every case the cell resumed signaling at its own ERK gain after withdrawal. [Registered protocol](progenitor_gata6_maturation_protocol.md) · [Original early-stage challenge](progenitor_nanog_challenge_assessment.md)

| Starting stage | Settled after no pulse | Settled after one-unit pulse | Settled after five-unit pulse |
|---|---|---|---|
| Double-positive, just after the higher exposure | 23 GATA6-high | 23 double-positive | 23 NANOG-high |
| First GATA6-high marker crossing | 23 GATA6-high | 23 double-positive | 23 NANOG-high |
| Settled GATA6-high | 23 GATA6-high | 3 GATA6-high, 20 double-positive | 23 NANOG-high |

Every settled GATA6-high cell left the GATA6-high marker class during the one-unit block. At withdrawal all 23 were outside the GATA6-high, NANOG-high and double-positive classes. Three later regained GATA6-high and remained there through the final observation. The other 20 settled double-positive. After the five-unit block all cells were outside the three classes at withdrawal and subsequently reached NANOG-high.

| History | Spread index | Cell ID | Time after withdrawal when GATA6-high was first sampled and sustained |
|---:|---:|---:|---:|
| 0 | 1 | 9 | 8.8 |
| 0 | 1 | 15 | 7.4 |
| 1 | 2 | 11 | 16.2 |

Times in this table are model units on the original tissue's ligand trajectory. Samples during the first 60 units after withdrawal are 0.2 units apart.

![Marker classes at withdrawal and after recovery for both pulses at all three stages](../archive/study-reviews/2026-11-23-progenitor-gata6-maturation/maturation_response.png)

## Does the timing of the extracellular signal explain the difference?

We repeated the later challenges with each cell's early ligand waveform, so the marker-crossing and settled copies experienced the same external signal as the early copy for the entire pulse and recovery. Every cell retained its settled outcome in all 138 paired comparisons of later stages, including the identities of all three recoverers. Thus a change in cellular starting state suffices to change recovery for those three cells under matched input. First marker detection alone gave no improvement in recovery on this pulse schedule. The longer pulse could still redirect all of the mature cells. The experiment did not test ligand-independent persistence or inheritance at division.

## Verification

All 345 cell–stage–input–duration combinations passed with independent BDF and Radau receiver integrations. All terminal marker classes and both settling windows qualified by 600 units after withdrawal. The largest normalized path difference was 5.38 × 10⁻¹⁰, and the largest difference in first-crossing time was 1.62 × 10⁻⁸ model units. A separate reader reproduced the release and final classifications, verified tag identities, matched the early controls, checked the common extracellular waveform, and recovered the exact ERK decay during inhibition within 5.90 × 10⁻¹³. Counts describe these 23 previously selected cells across 13 histories. [Run summary](../archive/study-reviews/2026-11-23-progenitor-gata6-maturation/result.json) · [Paired cell outcomes](../archive/study-reviews/2026-11-23-progenitor-gata6-maturation/recount.json) · [Saved trajectories](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/progenitor-gata6-maturation-v1)
