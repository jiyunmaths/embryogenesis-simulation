# Can the 12-unit double-positive cells replenish either missing state?

**Twelve of the 23 tagged cells responded both ways.** All 23 stayed double-positive throughout the sampled intact control and settled GATA6-high after GATA6-high depletion. When NANOG-high cells were depleted, 12 settled NANOG-high and 11 stayed double-positive. The 12 two-way responders came from seven histories. The 11 one-way responders came from the other six. Within this selected cohort, tags from the same history had the same directional outcome.

Each tag had started GATA6-high, spent 12 model units at 75% of its intact ligand level, and settled double-positive after ligand restoration. We gave copies of this settled cell three ligand trajectories from its own preparation. Two-way responsiveness required the *same tag* to stay double-positive in the intact control and acquire the appropriate high-marker state in each of two separate depletion copies. This tests how a cell interprets a replayed signal. Population proportions were not an endpoint of this assay. [Registered protocol](progenitor_restored_state_rechallenge_protocol.md) · [Formation of the 12-unit state](progenitor_timed_ligand_restoration_assessment.md)

| Matched starting condition | Stayed double-positive under the intact cue | GATA6-high after GATA6-high loss | NANOG-high after NANOG-high loss | Met all three criteria |
|---|---:|---:|---:|---:|
| Original double-positive cells selected for two-way response | 23 | 23 | 23 | 23 |
| Double-positive after the earlier one-unit ERK block | 23 | 23 | 16 | 16 |
| Double-positive after settlement in intact tissue | 23 | 23 | 12 | 12 |
| Double-positive after the 12-unit ligand reduction and restoration | 23 | 23 | 12 | 12 |
| GATA6-high with zero units of reduction | 0 | 23 | 0 | 0 |
| NANOG-high after 22 units of reduction and restoration | 0 | 0 | 23 | 0 |

The two middle columns are raw marker endpoints. Both single-high controls kept their starting state under every cue. The one-unit ERK-block row uses the archived comparison. The original and settled intact controls were also rerun with the new receivers. [Earlier depletion responses](progenitor_double_positive_rechallenge_assessment.md)

## Which behavior returned?

Every tag returned to its own settled intact-tissue behavior. Before rechallenge, the largest difference across tags and all four normalized intracellular concentrations between the 12-unit and intact-tissue starts was 8.38 × 10⁻¹⁶. On replaying all three signals, their full paths agreed to within 2.10 × 10⁻⁹ normalized units. The exact same tags responded both ways, and the first sustained marker observations also matched on the five-unit sampling clock. Thus the 12-unit treatment led back to a previously characterized state for each cell, with its earlier response to depletion.

The original pre-depletion preparations had been selected because all 23 tags could respond both ways. After the 12-unit treatment, 11 of those tags lacked the NANOG-high response. Compared with the earlier ERK-block state, four tags that could previously respond both ways now replenished only GATA6-high (cells 6 and 7 in history 15 and cells 6 and 12 in history 23). The other 19 retained their earlier response categories.

![Each tag's depletion response from four double-positive starting states](../archive/study-reviews/2026-11-23-progenitor-restored-state-rechallenge/paired_responses.png)

The seven-versus-six history split leaves a mechanistic question. The receiver's ERK sensitivity and the donor tissue's ligand trajectory both varied across the histories. Exchanging NANOG-depletion trajectories between histories while holding each receiver fixed would distinguish a property of the cell from a property of the signal or an interaction between them. The current fractions apply to these selected tags under the three tested signals.

## Verification

All 345 receiver paths settled within 2600 model units. BDF and Radau agreed on the control and depletion outcomes and the first sustained target observations. The maximum normalized full-path discrepancy was 1.19 × 10⁻⁸. The two rerun control starts reproduced their archived paths within 7.32 × 10⁻⁹. An independent reader verified the 12-unit checkpoints, matched waveforms, both solvers' trajectories, late settling windows, and cell-by-cell comparisons. [Cell-level recount](../archive/study-reviews/2026-11-23-progenitor-restored-state-rechallenge/recount.json) · [Run summary](../archive/study-reviews/2026-11-23-progenitor-restored-state-rechallenge/result.json) · [Saved trajectories](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/progenitor-restored-state-rechallenge-v1)
