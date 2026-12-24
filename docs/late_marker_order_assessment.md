# Can the two-hour late pulse tell us which marker changes first?

**Both orders reproduce the observed pulse and vehicle compositions.** In one population simulation, every initially GATA6-only cell that reaches NANOG-only passes through coexpression. In the other, every such cell passes through a period with neither marker detectable. The starting cells, the behavior of the other cells and all endpoint fractions are identical between those two simulations. Separately, the project’s regulatory circuit gives a specific, threshold-dependent prediction for a GATA6-dominant starting cell. [Protocol](late_marker_order_protocol.md) · [Numerical record](../archive/study-reviews/2026-11-21-late-marker-order/result.json)

## Which populations the experiment measured

The start is represented by eight untreated embryos six hours after E3.25 collection. The endpoints are separate embryos fixed two hours later. Each fraction below gives each embryo equal weight. The counts in parentheses are pooled numbers of cells. The three published marker classes account for all scored ICM cells at these observations. A brief double-negative state between observations remains possible. [Bessonnard et al., Figures 2C and 4A,C](https://pmc.ncbi.nlm.nih.gov/articles/PMC5612930/) · [Table S1](https://pmc-oa-opendata.s3.amazonaws.com/PMC5612930.1/41598_2017_12120_MOESM2_ESM.xlsx)

| Group | Embryos | GATA6-only | Both markers | NANOG-only |
| --- | ---: | ---: | ---: | ---: |
| Before pulse | 8 | 25.7% (41) | 19.3% (26) | 54.9% (90) |
| Vehicle endpoint | 8 | 42.7% (74) | 10.1% (14) | 47.2% (81) |
| Pulse endpoint | 7 | 26.1% (41) | 23.5% (35) | 50.4% (80) |

## A direct test of whether the endpoints identify the order

We constructed two possible histories of the same population. In both, some cells that initially expressed NANOG alone acquire GATA6 in both arms. More of the initially coexpressing population retains both markers under inhibition than in vehicle. The example assigns the 3.22-percentage-point excess of NANOG-only cells over vehicle to conversions from the initially GATA6-only pool. That makes **12.5% of initially GATA6-only cells** converters in this example. Their number is unknown experimentally. With equal lineage weights and only the starting and final fractions as constraints, anywhere from zero to all initially GATA6-only cells could finish NANOG-only in either arm.

We then changed only the route taken by those converters. At the illustrative one-hour time, all converters had either both markers (NANOG-first) or neither marker (GATA6-loss-first). At two hours they had all become NANOG-only. Both models, and all 101 tested mixtures of their routes, reproduced all three observed endpoint fractions in both arms to arithmetic precision. These are reconstructions fitted to group means. The model holds lineage weights constant and assigns crossing times for illustration. It supplies neither an out-of-fit forecast nor a measured rate of switching.

The excess of double-positive cells after inhibition was **13.4 percentage points relative to vehicle** (whole-embryo bootstrap 95% interval −0.4 to +27.0), yet only **4.2 points relative to the starting sample** (−13.4 to +20.0). If pre-existing double-positive cells were the *only* possible source of endpoint coexpression, a pure GATA6-loss-first route could produce at most the starting 19.3% double-positive under equal lineage weights. The observed pulse mean exceeds that ceiling. Sampling uncertainty includes zero excess, and allowing another starting class to contribute removes the ceiling. The inference depends on this specific background assumption. Embryo-to-litter mapping is unavailable.

![Observed marker fractions and alternate simulated paths, alongside the sensitivity of within-cell event order to the two detection thresholds](../archive/study-reviews/2026-11-21-late-marker-order/marker_order.png)

The left panel shows constructed trajectories through independently measured group means. Its lines between observations illustrate the assumed crossing schedule. In the right panel, positive values mean that NANOG reaches its detection threshold before GATA6 falls below its own. The two panels use different clocks.

## What the regulatory circuit predicts for a GATA6-dominant cell

We started the existing De Mot circuit at its GATA6-dominant reference state, drove it with a finite evolving ligand pool, and balanced ligand turnover initially. The matched vehicle stayed stationary by construction. In the ideal blockade arm we removed ERK activation and allowed existing active ERK to decay. Gene kinetics, receptor dynamics, ligand secretion and loss, and the external supply were otherwise identical. We used the same continuous trajectory for every threshold comparison. [Project equations and reference states](published_circuit.md) · [De Mot et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC4744165/)

| Detection threshold as a fraction of each marker’s low-to-high reference range | GATA6 crosses downward, model time | NANOG crosses upward, model time |
| ---: | ---: | ---: |
| 25% | 4.829 | 1.196 |
| 50% | 2.678 | 1.849 |
| 75% | 0.924 | 2.760 |

At the two midpoint thresholds, **NANOG appears first by 0.829 model time units**. With both thresholds at 75%, GATA6 disappears first by 1.835 units. Across the nine independently combined threshold pairs, five produce NANOG-first and four GATA6-loss-first. These counts describe sensitivity to the observation rule, not frequencies across cells. Physical time, inhibitor efficacy and antibody or reporter detection thresholds remain uncalibrated. The fixed circuit therefore supplies a conditional prediction for a future experiment.

**The discriminating measurement is the intermediate state of a cell known to be GATA6-only before treatment.** Track both markers in that cell and in age-matched vehicle cells, using independently calibrated thresholds. A resolved interval of coexpression followed by NANOG-only supports NANOG first. A resolved interval below both thresholds followed by NANOG-only supports GATA6 loss first. If both changes fall between the same two observations, retain the event as unresolved. Track divisions or censor interrupted tracks, and count pre-existing coexpressing cells separately. [Matched time-course assessment](common_start_marker_order_assessment.md)

## Verification and reproduction

The simulation checks lineage mass and endpoint fractions. BDF and Radau agreed within 2.4 × 10⁻⁹ on the circuit trajectories and passed the ligand budget check. A third integration using DOP853 with the one-pool spatial circuit and independent crossing interpolation agreed within 6.5 × 10⁻¹¹ model units on all six blockade crossing times. All 62 existing tests for the relevant circuit and ligand modules passed. The [analysis](../benchmarks/stage_response/late_marker_order.py) records hashes of its inputs. The [figure script](../archive/study-reviews/2026-11-21-late-marker-order/plot.py) reads the saved numerical results.

```bash
workbook=/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/bessonnard-stage-pulse-v1/bessonnard-s1-20261121.xlsx
out=$(mktemp -d)
python -m benchmarks.stage_response.late_marker_order "$workbook" "$out/result.json"
```
