# Can a circuit predict where double-positive cells go after an FGF/ERK pulse?

**The public mouse embryo data examined here leave the circuit’s advantage over stage and the latest NANOG and GATA6 readings unmeasured.** The late two-hour pulse has a known starting stage and an age-matched vehicle. Its starting cells and endpoint cells come from different embryos. Every initially double-positive cell could end NANOG-only, every one could end GATA6-only, or every one could retain both markers, and each possibility fits the observed population fractions. The longer pulse places a useful numerical limit on those alternatives. [Primary experiment and Table S1](https://pmc.ncbi.nlm.nih.gov/articles/PMC5612930/) · [Numerical results and example transition tables](../archive/study-reviews/2026-11-26-stage-matched-dp-pulse/result.json)

## Which measurements can be linked?

| Public study | Measurements available | Consequence for this test |
|---|---|---|
| Bessonnard et al. | E3.25 collection, timed combined FGFR and MEK inhibition, age-matched vehicle, ICM marker counts in individual fixed embryos | Fixation at entry and at pulse end uses separate embryos. These arms were already examined in the project. [Experiment](https://pmc.ncbi.nlm.nih.gov/articles/PMC5612930/) · [Original two-hour forecast and score](late_two_hour_pulse_assessment.md) |
| Kim-Yip et al. | Live NANOG and GATA6 and daughter tracks. The treated embryos were imaged in MEK inhibitor from the 8–16-cell stage | The records provide on-treatment trajectories. A two-marker reading of the same cell before a late pulse was not documented. The untreated movies lack that intervention. [Experiment, Figure 5](https://pmc.ncbi.nlm.nih.gov/articles/PMC12406577/) · [Public analysis repository](https://github.com/ddenberg/Cell-Fate-Specification) |
| Saiz et al. | Staged embryos, FGF/MAPK perturbations and per-cell marker intensities at fixation | Starting littermates provide a stage reference. Their marker measurements cannot be assigned to individual treated cells. [Experiment](https://pmc.ncbi.nlm.nih.gov/articles/PMC5120222/) |
| Simon et al. and Pokrass et al. | Live ERK activity linked to endpoint staining for NANOG and GATA6 | The ERK readings do not identify which cells expressed both markers before exposure. [Simon et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC7658048/) · [Pokrass et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC7658051/) |
| Yamanaka et al. | Perturbation and release experiments with live PDGFRA reporter measurements | A live primitive endoderm reporter provides a different measurement from simultaneous NANOG and GATA6 in the founding cell. [Experiment](https://doi.org/10.1242/dev.043471) |

The existing per-channel calibration matters even in the untreated recordings. The registered transfer from NG-2 identified **0/20** eligible double-positive founders in NG-5 and NG-7 among mothers whose recorded descendants all ended in the ICM. Using raw reference cutoffs instead selected 6/20. We retained the registered rule and the existing kinetics. The public-data search covered the named primary studies, their associated materials and targeted searches for dual-reporter pulse recordings. [Reporter calibration and founder counts](icm_daughter_formation_assessment.md)

## What the timed pulse does tell us

The table gives pooled counts for context. For the calculations each embryo has equal weight. Both pulse groups were fixed eight hours after E3.25 collection. The two-hour pulse started at hour six and the four-hour pulse at hour four. The three published classes exhaust the scored ICM count in these rows. There is no independent double-negative measurement. [Original experiment](https://pmc.ncbi.nlm.nih.gov/articles/PMC5612930/) · [Data extraction and calculation](../benchmarks/stage_response/dp_pulse_bounds.py)

| Cohort | Embryos | ICM cells | NANOG-only | GATA6-only | Double-positive |
|---|---:|---:|---:|---:|---:|
| Untreated starting reference, hour 4 | 10 | 204 | 101 | 39 | 64 |
| Untreated starting reference, hour 6 | 8 | 157 | 90 | 41 | 26 |
| Vehicle endpoint, hour 8 | 8 | 169 | 81 | 74 | 14 |
| Two-hour pulse endpoint | 7 | 156 | 80 | 41 | 35 |
| Four-hour pulse endpoint | 16 | 371 | 342 | 11 | 18 |

To see what ancestry these counts allow, suppose the measured group means describe a common population and each starting cell contributes equal weight at the end, with no differential division, loss or recruitment. Let $p$ be the starting double-positive fraction and $q$ the endpoint fraction in one chosen profile. Of the whole population, at most $\min(p,q)$ can belong to both groups. At least $\max(0,p+q-1)$ must overlap because there is room for only $1-p$ outside the starting group. Dividing these limits by $p$ gives the fraction of initially double-positive cells that could reach that profile. Each range below is considered separately.

| Stage and exposure | Could finish NANOG-only | Could finish GATA6-only | Could finish double-positive |
|---|---:|---:|---:|
| Hour 6 to 8, vehicle | 0–100% | 0–100% | 0–52.4% |
| Hour 6 to 8, two-hour pulse | 0–100% | 0–100% | 0–100% |
| Hour 4 to 8, four-hour pulse | **79.2–100%** | 0–8.4% | 0–12.4% |

The four-hour starting reference averaged 33.0% double-positive. Only 6.9% of the endpoint population was outside NANOG-only. Even assigning that entire 6.9% to double-positive founders leaves most of the founder group NANOG-only. Resampling whole embryos independently in the two cohorts gave a 95% bootstrap interval of **64.5–88.3% for the estimated lower limit** (20,000 draws). Differential survival or expansion of starting classes would change the bounds. The two pulses also begin at different developmental ages, so duration and starting age both contribute to the comparison.

## What can be scored about prediction?

For the two-hour pulse we replayed the previously sealed **population-rate** forecast and calculated an additional descriptive score across the seven treated embryos. The error for each embryo is half the sum of the absolute errors in its three marker fractions. Zero is perfect. The mean error was **0.311** for the sequential rate model, **0.168** for carrying forward the six-hour starting composition, and **0.226** for using the eight-hour vehicle composition. This comparison uses all ICM cells. The metric was chosen after the original study, and the rate model is distinct from the intracellular circuit. [Sealed population forecasts](../archive/study-reviews/2026-11-21-late-two-hour-pulse/forecast.json) · [Per-embryo scores](../archive/study-reviews/2026-11-26-stage-matched-dp-pulse/result.json)

For the requested comparison, both predictors need the same pretreatment stage, continuous NANOG and GATA6 values, treatment schedule and forecast horizon. The experimental outcome is the four-profile count among descendants of the identified double-positive founders in each held-out embryo. Both daughters should be recorded when a founder divides, with incomplete tracks counted separately. A stage-plus-latest-markers predictor would be fitted in separate embryos. The circuit would use frozen reporter calibration, kinetics, clock, drug effect and a rule for initializing unmeasured receptor and ERK from information available before dosing. Predictions would be compared on the same embryos, with raw counts and embryo-level errors. The available timed-pulse data supply neither the linked founders nor their continuous pretreatment readings. Consequently both scores and the difference between them are undefined.

## Reproduction

The analysis checks the registered SHA-256 of the public workbook, reads only the specified groups for its counts, and checks each group's published percentages. It verifies all 18 extreme transition tables by linear optimization against the analytic bounds. A separate read of the workbook XML reproduced all five sets of counts and mean fractions. The new score uses the historical forecast hash stored at the original evaluation. [Analysis code](../benchmarks/stage_response/dp_pulse_bounds.py) · [Saved numerical record](../archive/study-reviews/2026-11-26-stage-matched-dp-pulse/result.json)

```bash
workbook=/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/bessonnard-stage-pulse-v1/bessonnard-s1-20261121.xlsx
out=$(mktemp -d)
python -m benchmarks.stage_response.dp_pulse_bounds "$workbook" "$out/result.json"
```
