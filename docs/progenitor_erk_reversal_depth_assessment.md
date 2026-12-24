# Does imaging depth explain which ERK reversals persist?

**The measured z-position did not reliably distinguish persistent reversals from transient ones.** We compared cells from the same embryo whose ERK signals initially ran opposite to the circuit prediction: the cell later staining GATA6-positive had a lower reporter ratio than its NANOG-positive partner. Across the 11 embryos with both outcomes, the GATA6-positive cell sat an average of **6.86 µm higher in stack z** in pairs that stayed reversed and **8.46 µm higher** in pairs that crossed over. The within-embryo difference was **−1.60 µm** (95% embryo-bootstrap interval **−7.25 to +4.04 µm**, two-sided within-class shuffle **p = 0.6673**). Six embryos gave a positive difference and five a negative one. [Prespecified test](progenitor_erk_reversal_depth_protocol.md) · [Embryo-level estimates](../archive/study-reviews/2026-11-23-progenitor-erk-reversal-depth/embryos.json)

The starting roster contained 419 cross-class pairs in 17 embryos. Of 130 initially reversed pairs, 57 remained reversed on every image over 20 minutes, and 73 broke the ordering. Only embryos with examples of both outcomes can tell us how persistent and transient pairs differ in the same preparation. Those 11 embryos contributed 54 persistent and 41 transient pairs. All 130 pairs had valid z readings at every sampled time. The shuffle exchanged positions at the **cell** level within embryo and endpoint class, so pairs sharing a cell always shared its reassigned position. [Starting pair study](progenitor_erk_reversal_persistence_assessment.md) · [Scores and shuffle distribution](../archive/study-reviews/2026-11-23-progenitor-erk-reversal-depth/summary.json)

![Signed z-separation in persistent and transient ERK reversals within each embryo, and estimates under three comparison groups](../archive/study-reviews/2026-11-23-progenitor-erk-reversal-depth/stack_position.png)

The dark line in the left panel gives the equal-embryo mean. On the right, teal marks the registered comparison and brown marks the two exploratory comparisons with pairs that followed the circuit-predicted ordering.

## Checks on the depth measure

| Persistent minus transient comparison | Embryos | Difference, µm | 95% embryo interval, µm |
|---|---:|---:|---:|
| Signed z-separation at minute zero | 11 | −1.60 | −7.25 to +4.04 |
| Signed z-separation averaged over five images | 11 | −1.67 | −7.54 to +4.15 |
| Absolute z-separation at minute zero | 11 | +1.82 | −2.09 to +5.92 |
| Signed z-separation, matched on initial ERK contrast | 7 | +2.50 | −10.20 to +15.20 |

Matching on the size of the initial ERK difference found a comparator for only 14 persistent pairs. The resulting interval is wide. Six of all 57 persistent pairs, distributed across four embryos, stayed within 5 µm of each other in z on every frame. At baseline, 9 of 19 initially reversed pairs within 5 µm persisted, as did 48 of 111 farther apart. The groups span different sets of embryos (nine versus 16), so those last two counts are descriptive. [Pair measurements and cell IDs](../archive/study-reviews/2026-11-23-progenitor-erk-reversal-depth/pairs.json)

## Could z affect which pairs start reversed?

Because both primary groups began reversed and had positive mean signed z-separation, we made a separate exploratory comparison. Across all 17 informative embryos, initially reversed pairs had a **4.35 µm larger signed z-separation** than initially circuit-ordered pairs (95% interval **−0.95 to +9.03 µm**). Comparing pairs always reversed with pairs always circuit-ordered gave **+5.64 µm** (11 embryos, **−0.72 to +10.98 µm**). A relationship between z and initial ordering remains plausible. The data do not establish that relationship or attribute it to the microscope. [Follow-up design](progenitor_erk_reversal_depth_followup.md) · [Independent raw-table recount and exploratory scores](../archive/study-reviews/2026-11-23-progenitor-erk-reversal-depth/audit_and_followup.json)

The authors used Imaris X, Y and Z to calculate 3D distances in micrometres. A higher exported z-coordinate identifies a position within the stack. Inferring the optical path length through the embryo would require additional image geometry. Tissue position could also affect signaling. The cytoplasmic-to-nuclear reporter ratio was designed to reduce sensitivity to depth-dependent signal loss. The results give insufficient grounds to apply a depth correction to the ERK readings or to change the circuit kinetics. [Authors’ coordinate analysis](https://github.com/therealkatlab/Simon2020/blob/351a636f60d5bb428cccb4e3f92814c2defc58c9/R_and_data/Lineage_2hr_Analysis.R) · [Simon et al., 2020](https://doi.org/10.1016/j.devcel.2020.09.030)

**Next identity test.** Use untreated live NANOG/GATA6 dual-reporter movies to select cells observed expressing both markers at an early frame. Measure the fraction that subsequently sustain either single-positive profile and the time to that transition, with division handled explicitly. Apply the same sampling and persistence rule to the fixed circuit. This addresses formation directly, the question left open when 110 of the model’s 123 correctly ordered pairs already had their eventual profiles at the first reading. [Dual-marker imaging study](https://pmc.ncbi.nlm.nih.gov/articles/PMC12406577/) · [Circuit ordering experiment](progenitor_circuit_erk_order_assessment.md)

## Reproduction

The independent SQL extraction rebuilt all 419 pair paths directly from the published table and reproduced the primary estimate, interval and near-depth count. The analytic null standard deviation was 3.65 µm, compared with 3.67 µm in the 9,999 shuffles. The parent pair roster and source-table hashes were checked before analysis.

```sh
python -m benchmarks.stage_response.progenitor_erk_reversal_depth
python -m benchmarks.stage_response.progenitor_erk_reversal_depth_audit
python -m benchmarks.stage_response.progenitor_erk_reversal_depth_figure
```
