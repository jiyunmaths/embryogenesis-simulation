# The same four-hour FGF/ERK inhibition changes many more marker profiles late in the specification window

**21 November 2026.** In the mouse inner cell mass, a four-hour pulse at collection changed the fractions of cells positive for NANOG or GATA6 by only a few percentage points. The same pulse delivered four hours later increased the NANOG-positive fraction by 39.9 points and reduced the GATA6-positive fraction by 45.9 points. A population-level prediction recorded before reading the late test counts was accurate for both effects. A rule assuming complete conversion to NANOG-only gave exactly the same prediction. This experiment establishes a quantitative target for our regulatory equations. Its ability to identify the mechanism is limited by how close the treated population is to complete conversion. [Bessonnard et al., 2017, Figs. 2–4](https://pmc.ncbi.nlm.nih.gov/articles/PMC5612930/)

## Same intervention at two stages

Both groups came from expanding blastocysts collected at E3.25. The early group received 100 nM PD173074 (FGFR inhibition) and 1 µM PD0325901 (MEK inhibition) during hours 0–4. The late group spent four hours in vehicle and received the same combination during hours 4–8. Each treatment was compared to vehicle at its own fixation time. The authors used common batches for Figures 2A–C and 3. The four-hour groups are separate embryos and provide a cross-sectional measurement at the end of exposure. [Experimental methods and Fig. 4A](https://pmc.ncbi.nlm.nih.gov/articles/PMC5612930/#Sec2)

| Exposure window | Embryos, vehicle / pulse | NANOG-positive, vehicle → pulse | GATA6-positive, vehicle → pulse |
| --- | ---: | ---: | ---: |
| 0–4 h | 10 / 8 | 82.2% → 85.5% **(+3.2 pp)** | 50.7% → 52.9% **(+2.1 pp)** |
| 4–8 h | 8 / 16 | 57.3% → 97.2% **(+39.9 pp)** | 52.8% → 6.9% **(−45.9 pp)** |
| Late effect minus early effect | 42 embryos across the four groups | **+36.7 pp** | **−48.1 pp** |

Each embryo has equal weight. Both marker fractions include double-positive cells. For example, late treated embryos averaged 93.1% NANOG-only, 2.8% GATA6-only and 4.1% double-positive. A percentile bootstrap resampling embryos within each of the four groups gave 95% intervals of +25.4 to +47.7 points for the NANOG interaction and −70.3 to −27.4 points for GATA6. These intervals are conditional on the sampled collections. The workbook does not identify the litter of each embryo. There is no measurement of the same cell before and after the pulse. [Table S1](https://pmc-oa-opendata.s3.amazonaws.com/PMC5612930.1/41598_2017_12120_MOESM2_ESM.xlsx) · [Full numerical record](../archive/study-reviews/2026-11-21-stage-inhibition-pulse/score.json)

## What we actually predicted

The stage-dependent rule uses two training series, from Figures 2C and 3C. It estimates the fraction of the vehicle response remaining after four hours of continuous inhibition, then uses the eight-hour continuous exposure to infer how much of that fraction survives the second interval. It assumes that the effect during hours 4–8 transfers from embryos exposed during the first interval to embryos that spent that interval in vehicle. The test consists of Figure 4C groups **c** and **a**, a late pulse and its own vehicle. The published qualitative result was known. The numerical rows of those groups were withheld until the forecast was saved. This is a within-paper quantitative test with an unfit treatment arm. [Protocol and formulas](stage_inhibition_pulse_protocol.md) · [Frozen forecast](../archive/study-reviews/2026-11-21-stage-inhibition-pulse/forecast.json)

| Rule | Forecast late NANOG effect | Forecast late GATA6 effect | Absolute errors, NANOG / GATA6 |
| --- | ---: | ---: | ---: |
| Stage-dependent interval rule | +36.2 pp | −46.5 pp | **3.8 / 0.5 pp** |
| Same fractional effect at both stages | +6.6 pp | +2.0 pp | 33.3 / 47.9 pp |
| All treated cells become NANOG-only | +36.2 pp | −46.5 pp | **3.8 / 0.5 pp** |

All five embryos in the continuous eight-hour training arm had exclusively NANOG-only ICM cells. Consequently the inferred second-interval residual multiplier was zero for each marker. The stage-dependent rule and complete-conversion comparator both passed the prespecified ten-point error criterion. The absolute treated-fraction forecast of 100% NANOG-positive and 0% GATA6-positive missed the observed values by 2.8 and 6.9 points, respectively. The GATA6 treatment-effect error was smaller because the training and test vehicle groups also differed (46.5% and 52.8% GATA6-positive). The result distinguishes stage-dependent responsiveness from applying the same fractional response in both windows. It gives little leverage for deciding *why* the later cells respond.

## What can we say about fluorescence and the regulatory circuit?

The matched source panels report per-embryo counts in three expression classes. Continuous fluorescence in Figure 5 concerns different contrasts and selected cell classes. To check the information lost by thresholding, we calculated bounds on the original ordinal endpoint after the registered score was complete. Even assuming a common positivity threshold within each marker and stage, the observed categorical data allow the late-minus-early change in the probability of higher treated NANOG to lie anywhere from **−0.465 to +0.832**. For the probability of lower treated GATA6 the corresponding bounds are **−0.248 to +0.729**. Each cross-threshold pair has a known ordering, while pairs within the same class can rank in either direction. These are identification bounds at the observed frequencies, without sampling uncertainty. The four groups cannot determine even the sign of the stage interaction on this continuous-intensity scale. [Bounds calculation](../archive/study-reviews/2026-11-21-stage-inhibition-pulse/ordinal_bounds.py)

The full NANOG/GATA6/receptor/ERK circuit has yet to make a calibrated hours-based prediction for these embryos. The assay needs pretreatment states at both ages, an independently supported conversion to hours, the degree of ERK suppression under the combined treatment, and the link between simulated activity and the measured channels. The immediate data target is all-ICM, embryo-linked per-cell intensities for these matched groups and untreated starts, ideally with batch IDs and a linked ERK activity readout. A shorter pulse with partial conversion in the late group would distinguish a calibrated kinetic forecast from automatic saturation. New or genuinely reserved cohort values should stay closed until that forecast is recorded. [Earlier observation assessment](identity_observation_assessment.md) · [Original experimental benchmark](../benchmarks/stage_response/README.md)

## Reproduction

The raw workbook and both JSON outputs are archived on the [project data drive](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/bessonnard-stage-pulse-v1/). The forecast and score are also stored in the repository. The runner verifies the source workbook, cell counts against ICM totals, per-embryo percentages, publisher group means, and forecast/source hashes. A second XLSX reader and rational arithmetic reproduced all six groups’ marker means and both interactions. The late Saiz data and reserved live-reporter cohorts were unused.

```bash
workbook=/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/bessonnard-stage-pulse-v1/bessonnard-s1-20261121.xlsx
out=$(mktemp -d)
python benchmarks/stage_response/stage_inhibition_pulse.py forecast "$workbook" "$out"
python benchmarks/stage_response/stage_inhibition_pulse.py score "$workbook" "$out"
python archive/study-reviews/2026-11-21-stage-inhibition-pulse/ordinal_bounds.py
```
