# Does pocket inflation change blastocyst shape at slow hydraulic exchange?

**All seven 64-cell tissues accumulated water. None formed a dominant cavity at any of the four conductances inferred conditionally from the movies.** Applying a cell’s archived NANOG level to its local tension changed where water accumulated in every history. The qualified early exterior responses remained much smaller than the prespecified change of 0.05 in the longest-to-shortest axis ratio. The full late exterior response remains unresolved.

The experiment used seven developmental histories, four conductances, and four matched tension maps. That gives 112 matched conditions and two read times, alongside seven no-pump and seven historical reference controls. The model clock maps the readouts to about four and ten hours. The mapping and conductances depend on assumptions about length, pressure and time. Fluid pressures at the imaged junctions were never measured. The prior e2 pressure and supply fit did not transfer to e4 and was not used as a tissue-wide source law. [Protocol](protocol.md) · [Methods and assumptions](method.md) · [Conditional conductance calculation](../../../reviews/2026-12-03-claude-conductance-bound.md) · [Previous e4 transfer](../2026-12-03-junction-transfer/assessment.md)

## Inflation, selection and location

Across every movie-range condition, total pocket water reached **3.64–12.98 times its initial amount** by time 90. The largest pocket at that readout held **0.30–15.10%** of the total. None passed the requirement of 80% in the same pocket at three consecutive observations. The known unit-conductance reference, outside the tested movie bracket, reproduced the archived winners and shares in 7/7 histories. It gave sustained dominance in 6/7 by time 36, with just 1.33–1.40 times the starting water. Thus inflation and selection can separate in both directions under these equations. Relative water gain is not an observed fraction of embryo volume.

At the primary conductance (0.003 times the historical port), the table gives ranges across the seven histories.

| Readout | Feedback off | Native NANOG-dependent tension |
|---|---:|---:|
| Total water / starting water, 4 h | 3.42–3.46 | 2.81–2.91 |
| Largest pocket share, 4 h | 0.87–0.97% | 1.80–2.27% |
| Total water / starting water, 10 h | 9.71–9.95 | 6.95–7.57 |
| Largest pocket share, 10 h | 1.03–1.16% | 1.86–2.43% |

The native map changed the leading contact in **7/7** histories relative to feedback off, constant tension at the native mean, and shuffled cell responses, at both read times. At ten hours its **whole-water centroid** moved **0.054–0.135 tissue radii** relative to feedback off. Relative to the shuffled assignment it moved **0.101–0.144 radii**. Native and shuffled assignments both concentrated more water than uniform tension. The native assignment did not consistently produce a larger share than the shuffle. These comparisons distinguish where water goes from how strongly it concentrates. One permutation per history cannot give a null distribution. The material law reads archived NANOG concentrations. These runs provide no evidence that shape changes cell identity.

![Total water, leading pocket share, water centroid and normalized shape response by history.](tissue_response.png)

## Exterior shape

The reconstructed network has a fixed boundary. We therefore assessed a **separate free-boundary elastic calculation** driven by the distributed pocket volume changes. Its initial water was assumed to equal 1% of envelope volume. The input geometry and the load distribution vary by history. The construction does not update the hydraulic contacts or resolve local lumen walls.

- **At four hours**, 110/112 conditional readouts met the finite-load mechanics gates. The exterior axis-ratio changes were **−0.00455 to +0.00270**. All seven paired primary native/off comparisons qualified. Switching on native feedback changed the ratio by **−0.00100 to +0.00200**, well below 0.05. The four-hour result was also small across all three assumed load widths in the primary panel.
- **At ten hours**, only 13/112 finite-load readouts qualified. **None of the seven primary native-feedback runs passed the peak-strain limit.** There is no qualified native/off late shape comparison at the primary setting. When the ten-hour distributions were separately normalized to 1% added tissue volume, all 112 passed and their axis-ratio changes ranged from −0.00364 to +0.00240. This measures the small-load response to those spatial distributions. It does not extrapolate them to a mature blastocyst.
- **No single-cavity identity simulation was initiated.** The prerequisite of a sustained cavity failed in all seven tissues. Picking a leading contact and placing a large lumen there would impose the very event under study. A live two-way developmental test and a finite-deformation exterior remain open.

## Verification and next experiment

BDF and LSODA agreed on all 224 conditional dominance decisions and endpoint leaders. Across the 245 readouts including controls, the largest absolute difference in leading share was 0.0000093 and the maximum relative water-budget discrepancy was below 6.0 × 10⁻¹⁴. With pumping off, the initial water was conserved to 1.8 × 10⁻¹⁵ in relative units. A SciPy BDF internal difference update emitted a runtime warning during the run. All integrations returned success, all reported minimum volumes were positive, and the independent solver and water audits passed. Exact homogeneous expansion, rigid motion, moments and the three-sample dominance rule passed synthetic checks. Twelve existing network and conductance tests also passed.

The next discriminating comparison is unequal pocket inflow at the same slow exchange rates, with identical geometry, a uniform-source control and separate accounting for locally supplied and transferred water. If even heterogeneous supply leaves many pockets, physical merger and loss of fluid from losing pockets become especially informative. [Separate inflow study draft](../../../docs/blastocyst_inflow_selection_protocol_DRAFT.md)

[Per-history and conductance tables](tables.md) · [All readouts](all_readouts.csv) · [Verification](verification.json) · [Complete study archive on data4](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/blastocyst-tissue-shape-transfer-v1)
