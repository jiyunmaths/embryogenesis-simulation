# Can pocket merger concentrate blastocyst fluid at slow hydraulic exchange?

Pockets reached shared junctions in all seven archived 64-cell tissues. Allowing them to fuse substantially increased how much water belonged to the leading connected group. Whether that group reached 80% depended on the initial physical size assigned to each simulated pocket. The positive runs also exposed a geometric limitation. A group of communicating lenses can hold most of the simulated water even when those lenses cannot all fit inside the tissue.

## Matched experiment

At each of three volume conversions, we used the same original geometry and water inventory, 0.003× reference conductance, 13× pressure-limited pumping, and either uniform or cell-specific pump strengths. A pair could merge only when both lens footprints reached the same point on the same finite edge between adjacent contact faces. The model then gave the joined pockets a common pressure, conserved their water, and kept their wall sources and ports. In the matched control the pockets stayed hydraulically separate except for the original slow exchange. All 56 paired comparisons in seven histories qualified, including 14 additional comparisons that varied lens angle. The unit of replication is a tissue history.

| Initial size assumption, 60° lenses | Uniform pump, median largest share at 10 h | Histories reaching 80% by 4 h / by 10 h | Variable pump, median largest share at 10 h | Histories reaching 80% by 4 h / by 10 h |
|---|---:|---|---:|---|
| Merger disabled | 0.35% | 0/7 · 0/7 | 1.70% | 0/7 · 0/7 |
| Primary, total starting water 1% of envelope | 18.59% | 0/7 · 0/7 | 20.10% | 0/7 · 0/7 |
| Initial footprint radius 1.635 µm | 20.74% | 0/7 · 0/7 | 30.89% | 0/7 · 0/7 |
| Initial footprint radius 2.357 µm | 98.55% | 6/7 · 7/7 | 93.05% | 4/7 · 6/7 |

The percentages refer to water within a connected group. Dominance required the continuing group to hold at least 80% for three consecutive samples. The reported time corresponds to the third qualifying sample. No run reached the global censor of filling the entire fixed envelope.

* In the primary comparison the median starting footprint radius across histories was 1.545 µm. Between one and six joins per tissue were already present at initialization. Additional contacts occurred in all histories, the first within approximately 0.2–11.3 minutes under the inherited clock. By ten hours the median number of separate compartments fell from 327 to 258 with uniform pumping and to 255 with variable pumping. Local coalescence was common even when dominance never occurred.
* At 2.357 µm, total starting water was 3.47–3.64% of the envelope. The largest connected group still held only about 1% of the water at initialization. With growth, the first sustained 80% occurred at 2.60–4.62 hours with uniform supply and 2.56–5.24 hours in the six passing variable-supply histories. The remaining history, 1307 zero-cue, reached 62.31% at ten hours. All matched merger-disabled controls missed dominance.
* At a fixed 1% starting water fraction with variable supply, changing the lens angle from 90° to 60° to 45° increased the median ten-hour leading share from 8.15% to 20.10% to 36.33%. None of these angle variants reached sustained dominance. This checks how strongly the contact result depends on lateral spread at a given volume.

![Ten-hour water share in the largest component for each history. Connected points follow a single history and black ticks indicate medians.](pocket_merger.png)

## Physical interpretation

We used the measured 38.73 µm equivalent cortical radius from the complete time-zero September 200909_e1 stack to set inter-contact distances. The 1% water fraction was inherited from the preceding [tissue-shape analysis](../2026-12-03-tissue-shape-transfer/assessment.md). The two other conversions use the 8.40 and 17.46 µm² multicellular cross-sections previously [digitized from Dumortier Figure 1B](../../../docs/dumortier_drainage_assessment.md), treated as if they were median initial face footprints. These observations are cross-sections at 320 and 260 minutes; their orientation and the initial lens depths are unknown. They provide independent size scenarios. They cannot establish the initial 3D volume of hundreds of pockets. [Original experimental study](https://pubmed.ncbi.nlm.nih.gov/31371608/) · [Public Schliffka movie and imaging metadata](https://www.ebi.ac.uk/biostudies/BioImages/studies/S-BIAD1193)

**A connected water inventory is not sufficient evidence for a physically contained blastocoel.** In the 13 passing histories/arms at the largest footprint, the leading group contained 133–189 original contact lobes at first dominance, and assigned water occupied 53–57% of the initial envelope volume. A separate post-run diagnostic checked the support of each two-cap lens against the planes of the original outer hull. The winning group itself contained 13–30 lobes extending outside that hull in every passing arm. Those lobes held 5.9–24.2% of the group's water. This percentage counts the full water in the offending lobes. It does not measure a volume of leaked water. Some assigned lenses also cross the outer wall under the primary conversion, including at initialization. These diagnostic failures were reported separately from the registered hydraulic and numerical checks.

The model has a fixed outer wall, one pocket centered on each contact, instantaneous equalization after first touch, and prescribed lobe fractions after fusion. It cannot resolve membrane rupture, cell displacement, cell volume accommodation, relocation of fluid into a single cavity, or biological rates of true fusion. The experimental work describes luminal discharge and coarsening. A simulated overlap at an edge is not evidence for a specific fusion event in a movie.

**Next test.** Take the first newly contacting pair from each history. Start with measured or explicitly bounded footprint widths and depths. Let the two adjacent cell walls and shared junction move while conserving water and cell volumes and enforcing the exterior boundary. Compare opening with a non-fusing contact at the same supply. Score the first sustained open connection and verify containment before transferring the rule back to the full tissue.

## Verification and reproduction

Both tolerances agreed on endpoint compartment counts, first new contact, censoring and sustained dominance for all 56 pairs. The greatest endpoint share difference was 0.000006, and the maximum relative whole-water residual was below 4.4 × 10⁻¹³. Water at fusion was conserved to within 1.3 × 10⁻¹⁴ of initial inventory. Each disabled control reproduced the previous leader, inventory and share under the registered tolerances. The independent fine-trace audit reconstructed the endpoint counts, sustained dominance and volume budget. A separate finite-segment calculation found no touching pair left in different components at any saved merger-enabled observation. Analytic contact, end-of-segment rejection, nonadjacency, transitive merger, steady volume, derivatives and first growth-driven contact passed synthetic tests.

[Registered design](protocol.md) · [By-history timing and shares](tables.md) · [All 112 paired-arm readouts including boundary diagnostics](readouts.csv) · [Verification](verification.json) · [Complete study archive](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/blastocyst-pocket-merger-v1)

To regenerate, run the scripts in this study directory with the project scientific Python environment and OpenBLAS/OMP thread counts set to one. Use `prepare.py NEW_OUTPUT`, `check.py`, `run.py NEW_OUTPUT`, `audit.py NEW_OUTPUT`, then `report.py NEW_OUTPUT`. The runner refuses to overwrite an existing registration. To check an archived run without overwriting it, copy it to a new directory and run the last two commands there.
