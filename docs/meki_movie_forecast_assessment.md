# Can entry NANOG and GATA6 predict the later profile under continuous MEK inhibition?

**At 16 hours the fixed circuit and the stage-and-marker baseline both called every descendant NANOG-only. Both were 85.0% correct under the registered reporter calibration, giving a paired accuracy difference of zero in each of three treated mouse embryos.** The most frequent profile in the other two embryos made the same prediction. High overall accuracy therefore tells us that NANOG-only was common under this readout. The test supplied no evidence that the circuit distinguished which lineages would have a different profile. [Frozen protocol](meki_movie_forecast_protocol.md) · [Scores by embryo and calibration](../archive/study-reviews/2026-11-26-meki-movie-forecast/score.json)

## The observations and forecasts

Kim-Yip et al. imaged both nuclear reporters in the presence of 0.5 µM PD0325901 from the 8–16-cell stage. All three released treated lineage graphs contained joint raw NANOG and GATA6 measurements on an hourly grid. We took the first joint reading, at stored frame 4, and forecast profiles at +8 and +16 hours. These times are relative to the reading. Drug exposure had already begun. We enrolled all 46 founders across the three movies, followed both daughters through division, and recovered all founder weight at both endpoints. The sample includes all tracked compartments. The four outcomes are thresholded marker profiles at one observation. A double-low cell has both reporters below their respective cutoffs at that time. [Experimental methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC12406577/) · [Public movie tables](https://github.com/ddenberg/Cell-Fate-Specification/tree/4ffe2f269d264643dd4a3818dbb731c3343e6546/data) · [Linked endpoint readings](../archive/study-reviews/2026-11-26-meki-movie-forecast/linked_endpoints.json)

Each predictor received the same first marker readings. The circuit used the existing kinetics, model clock and NG-2 reporter reference. We assumed complete suppression of ERK activation. The primary forecast started with zero active ERK. Starting instead at the coexpressing circuit's reference ERK and allowing it to decay gave the same profile calls. Under complete blockade the extracellular ligand and the receptor cannot affect the marker trajectory through ERK. Mapping fluorescence into allowable initial circuit concentrations required clipping one or both markers for **32/46** founders in the primary analysis and **31/46** with the raw-unit calibration. These are assumptions about the observation and drug models. Drug efficacy and on-treatment active ERK were not independently measured in these cells. [Frozen entry forecasts](../archive/study-reviews/2026-11-26-meki-movie-forecast/entry_forecasts.json) · [Calibration study](icm_daughter_formation_assessment.md)

The baseline is a four-class regression using continuous entry NANOG and GATA6 and the number of tracked cells at entry. Each embryo's forecast used a regression trained on the other two treated embryos at the same horizon. Dividing a founder's weight equally at each division prevents large families from dominating a movie. Each embryo has equal weight in the final accuracy. The raw cell counts below have a different denominator from those accuracy percentages.

| Treated embryo | Entry founders | Descendants at +16 h | Observed NANOG-only | Observed double-low | Observed GATA6-only / double-positive | Accuracy of either predictor |
|---|---:|---:|---:|---:|---:|---:|
| MEKi-1 | 14 | 31 | 28 | 3 | 0 / 0 | 89.3% |
| MEKi-2 | 16 | 54 | 33 | 21 | 0 / 0 | 65.6% |
| MEKi-3 | 16 | 32 | 32 | 0 | 0 / 0 | 100% |

At +8 h the circuit and baseline also made identical calls. Of 74 descendants, 72 were NANOG-only and two were double-low. Equal-embryo, founder-weighted accuracy was 95.2% for each predictor. At +16 h they missed all 24 double-low descendants. Carrying forward each founder's starting profile gave 32.7% accuracy at +8 h and 43.0% at +16 h. The regression augmented with continuous circuit forecasts also made the same primary calls at both times. We scored the chosen profile and its population composition. These scores do not assess the reliability of predicted probabilities.

## How much did reporter calibration matter?

The primary transfer aligns each movie's entry median and interquartile range to the NG-2 reference studied at 32 cells. Here the entry embryos contain only 14 to 16 cells. This transfer put the GATA6 positivity cutoffs at **177.0, 169.0 and 193.1** raw fluorescence units, respectively. The prespecified sensitivity uses the original NG-2 raw GATA6 cutoff of **141.9** and the original NANOG cutoff of **162.2** in all three movies. The first procedure assumes comparable standardized entry distributions across stages. The second assumes directly comparable fluorescence units across recordings. [Original per-channel calibration](icm_daughter_formation_assessment.md) · [Transported thresholds and starting measurements](../archive/study-reviews/2026-11-26-meki-movie-forecast/entry_forecasts.json)

| Calibration | Time after entry | Circuit accuracy | Stage and latest markers | Circuit advantage |
|---|---:|---:|---:|---:|
| Registered entry-distribution transfer | 16 h | 85.0% | 85.0% | 0.0 points |
| Same transfer | 8 h | 95.2% | 95.2% | 0.0 points |
| Original NG-2 raw cutoffs | 16 h | 40.3% | 8.9% | +31.5 points |
| Same raw cutoffs | 8 h | 46.9% | 31.5% | +15.3 points |

With the raw cutoffs, all 117 circuit calls at +16 h were still NANOG-only. The measured counts became 47 NANOG-only, eight GATA6-only, 28 double-positive and 34 double-low. Most strikingly, 20/32 descendants in MEKi-3 became double-positive by this rule, versus 0/32 under the primary transfer. The raw-cutoff advantage comes from how a constant circuit call compares with a regression transferred between embryos with markedly different class mixtures. It gives no evidence of discrimination among individual founders at +16 h. Neither marker scale has independent on-treatment positive and negative standards in these movies.

**Initially double-positive founders.** The primary rule enrolled zero in that subgroup. The raw-unit sensitivity identified two, both in MEKi-2. At +16 h their six recorded descendants included two NANOG-only and four double-positive cells. Both predictors called all six NANOG-only and achieved 37.5% accuracy after equalizing the two founders' lineage weights. One embryo with two qualifying founders is insufficient to establish how coexpressing cells respond across embryos.

## Verification and reproduction

The three deposited MATLAB tables matched the authors' pinned Git blobs. The registration records the source and protocol hashes before numerical extraction. The circuit forecasts were saved before scoring the later measurements. A second calculation traced descendants backwards to their founders from the original MATLAB graphs, classified raw readings directly at the frozen cutoffs, and refit each held-out regression using a different optimizer. It reproduced all 74 paths at +8 h and all 117 at +16 h and all assessed scores. DOP853 and Radau agreed on every circuit call, with maximum normalized marker discrepancy below 2.4 × 10⁻⁸. The 44 existing circuit and reader tests passed. [Registration](../archive/study-launches/2026-11-26-meki-movie-forecast/registration.json) · [Analysis](../benchmarks/stage_response/meki_movie_forecast.py) · [Independent recount](../benchmarks/stage_response/meki_movie_forecast_audit.py) · [Audit results](../archive/study-reviews/2026-11-26-meki-movie-forecast/audit.json)

For a replay with the project's scientific Python environment and the pinned mat-io 1.0.2 reader, from the repository root:

```bash
export PYTHONPATH="benchmarks/stage_response:${PYTHONPATH:-}"
source_dir=/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/meki-movie-forecast-v1/source
out=$(mktemp -d)
python -m benchmarks.stage_response.meki_movie_forecast forecast "$source_dir" "$out"
python -m benchmarks.stage_response.meki_movie_forecast score "$source_dir" "$out"
python -m benchmarks.stage_response.meki_movie_forecast_audit "$source_dir" "$out"
```
