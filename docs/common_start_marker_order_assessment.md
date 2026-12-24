# Does NANOG appear before GATA6 disappears after inhibition?

The available mouse embryo data resolve the endpoint of the response much better than its order. In a series that began at E3.25, all 134 inner-cell-mass (ICM) cells counted after eight hours of combined FGFR and MEK inhibition expressed NANOG alone. Most cells already expressed NANOG at collection. The published time course uses different embryos at each fixation. A separate dual-reporter study followed individual cells under earlier, continuous MEK inhibition. I found no public recording that tracks both markers in the same cells across the start of the **late two-hour pulse**. [Bessonnard et al., Figures 2–4](https://pmc.ncbi.nlm.nih.gov/articles/PMC5612930/) · [Kim-Yip et al., Figure 5](https://pmc.ncbi.nlm.nih.gov/articles/PMC12406577/#fig5)

## What a common starting stage resolves

Bessonnard et al. collected expanding mouse blastocysts at E3.25 and ran combined FGFR/MEK inhibition and DMSO controls in parallel from the same batches. Both arms were measured at 2, 4, 6 and 8 hours after collection. The baseline was a single untreated group. The table gives the fraction of ICM cells in each category, averaged with one vote per embryo. Both positivity columns include double-positive cells. The full set contains 79 embryos including baseline. [Methods and Figures 2C and 3C](https://pmc.ncbi.nlm.nih.gov/articles/PMC5612930/) · [Table S1](https://pmc-oa-opendata.s3.amazonaws.com/PMC5612930.1/41598_2017_12120_MOESM2_ESM.xlsx)

| Hours since E3.25 | Embryos, vehicle / inhibitor | NANOG+, vehicle / inhibitor | GATA6+, vehicle / inhibitor | Both markers, vehicle / inhibitor |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 8 shared | 92.8% | 84.7% | 77.5% |
| 2 | 9 / 8 | 82.2% / 91.1% | 70.4% / 67.2% | 52.6% / 58.3% |
| 4 | 10 / 8 | 82.2% / 85.5% | 50.7% / 52.9% | 33.0% / 38.3% |
| 6 | 8 / 11 | 74.3% / 82.2% | 45.1% / 46.9% | 19.3% / 29.1% |
| 8 | 12 / 5 | 63.8% / 100.0% | 46.5% / 0.0% | 10.3% / 0.0% |

At two hours, the treated group averaged 8.9 percentage points more NANOG positivity than vehicle (descriptive 95% interval −0.02 to +18.3), and 3.2 points less GATA6 positivity (−26.6 to +17.3). All three marker contrasts through six hours had embryo-bootstrap intervals that included zero. At eight hours, the treated-minus-vehicle differences were +36.2 points for NANOG (+31.7 to +40.3) and −46.5 for GATA6 (−51.8 to −41.5). These intervals resample embryos within each arm. The source gives no embryo-to-batch mapping for a paired analysis. They are pointwise descriptive intervals for these collections. [Full counts and intervals](../archive/study-reviews/2026-11-21-common-start-marker-course/result.json)

The age-matched control matters because the untreated double-positive fraction itself fell from 77.5% to 10.3%. The baseline comprised 106 double-positive, 21 NANOG-only and just **10 GATA6-only cells**. A higher treated NANOG-positive fraction could reflect pre-existing NANOG persisting. An eventual NANOG-only population could also arise through cells losing GATA6 at different times. The eight-hour endpoint cannot distinguish these histories.

## What the late pulse and the live reporters add

For the **late** pulse, the relevant comparison starts six hours after E3.25 collection. Separate untreated embryos averaged 19.3% double-positive at this starting age. Two hours later, 23.5% were double-positive under inhibition versus 10.1% with vehicle (Figure 4C, groups b and a). The 35 coexpressing cells in the treated arm could include cells that already had both markers when treatment began. The six-hour baseline comes from Figure 2C and was sampled separately from the Figure 4 arms. The Figure 4 four-hour pulse also began at a different age and cannot extend this two-hour trajectory. [Late-pulse recount](late_two_hour_pulse_assessment.md)

Kim-Yip et al. tracked endogenous NANOG–mCherry and GATA6–eGFP in the same lineages. Their Figure 5 compares four control embryos with three exposed to MEK inhibitor from the 8–16-cell stages. During the 32-cell stage, the usual GATA6 increase was attenuated. The authors found a difference in the sign of GATA6 slopes and no clear difference in the sign of NANOG slopes. This is an early effect on the accumulation of GATA6. Comparing slopes in this early exposure does not measure when an already GATA6-positive cell crosses below a detection threshold after late drug addition. For the exact late experiment the missing input is a pre-pulse and post-pulse dual-marker track for each cell, paired with a stage-matched vehicle cohort. [Kim-Yip et al., Figure 5 and methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC12406577/) · [Authors’ data and analysis code](https://github.com/ddenberg/Cell-Fate-Specification)

## The measurement that would decide the order

1. Align inhibitor and vehicle embryos at the same late starting stage and timestamp drug or vehicle addition. Use the last native pre-addition observations to identify individual ICM cells that are GATA6-positive and NANOG-negative. Count initially double-positive cells separately to measure retention. Predefine reporter thresholds from independent background and staining controls.
2. For each initially GATA6-only cell, bracket the first sustained NANOG appearance and GATA6 disappearance between their last pre-crossing and first post-crossing native observations. A sequence **GATA6-only → double-positive → NANOG-only** in the same uninterrupted track resolves NANOG first. **GATA6-only → neither → NANOG-only** resolves GATA6 first. A direct jump in a single sampling interval leaves the order unresolved. Reporter maturation or degradation can shift the apparent order relative to protein abundance.
3. Report each order, unresolved crossings, and cells with one or neither event by two hours. Keep all eligible starting cells in the denominator. Record division or lost tracking before either order can be established as censoring. Report washout separately. Compare the per-embryo fractions in inhibitor and vehicle groups, using litter pairing when available. The primary result is the order of detectable reporter changes in individual cells.

## Reproduction

The analysis reads only the relevant workbook panels, validates the source hash, checks all embryo class totals and reconciles the percentages with the authors’ summaries. A separate extraction located panels by their labels and reproduced all nine group counts and marker means with rational arithmetic. The comparison is retrospective and reuses groups examined in the earlier four-hour benchmark. [Analysis code](../benchmarks/stage_response/common_start_marker_course.py) · [Machine-readable results](../archive/study-reviews/2026-11-21-common-start-marker-course/result.json)

```bash
workbook=/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/bessonnard-stage-pulse-v1/bessonnard-s1-20261121.xlsx
out=$(mktemp -d)
python benchmarks/stage_response/common_start_marker_course.py "$workbook" "$out/result.json"
```
