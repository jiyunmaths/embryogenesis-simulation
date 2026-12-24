# The circuit predicts a stronger ERK–marker relationship than the embryos show

The fixed circuit reproduced the direction of the mouse result and overpredicted its size. In the simulation, the cell that ended GATA6-high had higher starting ERK than the cell that ended NANOG-high in **all 123 pairs**. The corresponding estimate in mouse blastocysts was **65.8%**. The gap was **34.2 percentage points** (descriptive 95% bootstrap interval **25.1–43.8**). No classifier or circuit parameter was fitted to the embryo ordering. [Protocol](progenitor_circuit_erk_order_protocol.md) · [Mouse data analysis](progenitor_erk_rank_endpoint_assessment.md)

| Source | Units with both endpoint classes | Cross-class pairs | Mean fraction ordered as predicted |
|---|---:|---:|---:|
| Intact 16-cell circuit preparations | 10 of 24 preparations | 123 | 100% |
| Intact mouse blastocysts | 17 of 22 embryos | 419 | 65.8% |

Each informative preparation or embryo has equal weight. Units lacking a cross-class pair are counted in the denominator for coverage. In the embryos, ordering ranged from 25.0% to 91.4%, with a bootstrap interval of 56.2–74.9% for the mean. Every informative simulated preparation scored 100%, so resampling those ten preparations always returns 100%. That interval gives no information about unobserved simulation histories. [Unit scores](../archive/study-reviews/2026-11-23-progenitor-circuit-erk-order/unit_scores.json)

![Starting ERK ordering in individual embryos and simulated preparations](../archive/study-reviews/2026-11-23-progenitor-circuit-erk-order/erk_order_comparison.png)

Each dot shows one informative unit, diamonds show equal-unit means and the horizontal bar shows the bootstrap interval. The dotted line marks chance ordering.

## What did the circuit actually predict?

In **110 of 123 pairs (89.4%)**, both cells already occupied their respective eventual single-positive marker bands at the first reading. In the other 13 pairs, at least one member entered its endpoint band during follow-up. Those 13 pairs came from only two preparations. **No pair began with both cells double-positive and ended in the two opposing single-positive bands.** The strong ordering therefore says much more about recognizing existing chemical differences than about the emergence of two identities during this interval. The mouse experiment measured marker class at fixation, leaving its first-frame marker states unknown. [Simulation scores by starting state](../archive/study-reviews/2026-11-23-progenitor-circuit-erk-order/summary.json) · [Simon et al., 2020](https://doi.org/10.1016/j.devcel.2020.09.030)

The primary model endpoints across all 384 cells were 131 NANOG-high, 20 GATA6-high, 226 coexpressing and seven outside the bands. Many preparations lacked a GATA6-high cell. The cells started identically at simulation time zero. By the observation at time 50, the noisy expression dynamics and shared ligand had already allowed marker differences to develop. The circuit contains a direct link in each direction: ERK promotes GATA6 and suppresses NANOG, while the markers affect receptor production and thereby ERK. This structure is consistent with strong ordering after separation. This test did not isolate which link accounts for the excess. [Formation model](progenitor_formation.md)

## Timing and observation controls

We used the published 115-minute interval between the first and last images. The existing conditional clock uses a NANOG protein half-life of 2.3 hours measured in mouse embryonic stem cells. At the circuit’s loss rate of one, this maps to 0.578 model units (0.5775 on the numerical grid). Simulation time 50 is the midpoint of its noisy formation period. Its correspondence to embryo developmental stage is unknown. [Independent half-life measurement](https://doi.org/10.1371/journal.pone.0059928) · [Project clock assumptions](overlap_timescale_check_assessment.md)

| Change from primary condition | Informative preparations out of 24 | Pairs | Ordered |
|---|---:|---:|---:|
| Earlier observation, model time 10 | 0 | 0 | Undefined |
| Later observation, model time 150 | 22 | 573 | 100% |
| Faster clock, 0.5-hour half-life | 8 | 132 | 100% |
| Slower clock, 6-hour half-life | 10 | 111 | 100% |
| Wider single-positive marker bands | 10 | 162 | 100% |
| Initial expression spread 0.25 | 11 | 114 | 100% |
| Initial expression spread 0.75 | 17 | 144 | 100% |

These controls reuse the same 24 histories. Earlier observation removed the opportunity to evaluate the statistic because no cell was yet GATA6-high at that endpoint. The two alternative clocks and the relaxed thresholds left the discrepancy intact wherever pairs formed. The comparison assumes that each cell’s instantaneous active ERK maps monotonically to the same reporter response. The experiment measures reporter localization and assigns marker classes from staining. Reporter dynamics, cell-specific readout bias, the differences in staging, and the marker mapping remain possible contributors.

**Next test.** Follow the experimental pairs through the first 20 minutes, keeping their fixation labels fixed. For pairs whose GATA6-positive cell initially has lower ERK signal, measure how often the ordering persists at 5, 10, 15 and 20 minutes. Persistent reversals would show how much of the disagreement survives a single noisy frame and provide a sharper target for the reporter model.

## Reproduction and numerical checks

Short replays used the original random increments and independently saved fine and coarse starting states. At both timesteps the replay recovered the archived states and ligand exactly at lags 1 and 3. All 384 primary endpoint classes and all 24 informative-status flags agreed across timesteps. A separate rank-sum calculation recovered every model and experimental unit score and independently counted the 110 already-separated pairs. Reversing the simulated ERK values produced the complementary scores, and tying every ERK reading gave chance. [Independent recount](../archive/study-reviews/2026-11-23-progenitor-circuit-erk-order/audit.json)

Run `python -m benchmarks.stage_response.progenitor_circuit_erk_order replay`, then `python -m benchmarks.stage_response.progenitor_circuit_erk_order score` and `python -m benchmarks.stage_response.progenitor_circuit_erk_order_audit`. The cell snapshots are stored in `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/progenitor-circuit-erk-order-v1/snapshots.npz`.
