# Which marker profiles persist after an inner-cell-mass progenitor divides?

At the same 32–33-cell stage used for the live movies, **34 of 71 anatomically classified ICM cells in five fixed mouse embryos were double-positive** by the published marker classification. In the movies, we could trace sister pairs, and several daughters retained both reporters for hours. The primary rate at which an initially double-positive ICM cell forms a sustained single-positive daughter remains **unestimated**. Two measurements limit it. The available movie labels identify where a lineage ends, while entry requires the mother’s location at the starting frame. Separately, the choice of how to transfer reporter thresholds across embryos determines whether any founders enter the assay. [Protocol](icm_daughter_formation_protocol.md) · [Movie data and methods](https://doi.org/10.1016/j.cub.2025.07.031) · [Fixed-embryo data](https://doi.org/10.1038/ncomms13463)

## What the two experiments measure

- **Starting population.** We used untreated littermates fixed immediately at a total count of 32 or 33 cells, with the published ICM assignments and four-class marker labels. The 71 ICM cells comprised 34 double-positive, 24 NANOG-only, seven GATA6-only and six double-low. The double-positive counts were 1/16, 6/14 and 3/12 in the 32-cell embryos and 10/15 and 14/14 in the 33-cell embryos. Each embryo was observed once. These counts establish the presence and variability of coexpression at entry. They cannot give transition times or the fate of daughters. [Per-embryo counts](../archive/study-reviews/2026-11-23-icm-daughter-formation/result.json) · [Classification code](https://github.com/nestorsaiz/saiz-et-al_2016/blob/7d97303703c40fa754c37990fab3049690e57cff/identities.R)
- **Longitudinal population.** NG-2, NG-5 and NG-7 provided 32, 32 and 33 usable nuclei at their entry frames. NG-4’s frame was quality-flagged. The authors used position and reporter intensities to assign compartments, and their public trace helper propagates the terminal ICM label along ancestral traces. Among the 97 usable starting nuclei, we could verify no contemporaneous, marker-independent compartment assignment. For the secondary daughter analyses we explicitly selected mothers whose entire recorded subtree reached the final frame in annotated ICM cells. This retrospective selection can omit mothers with mixed or incomplete lineages. [Entry-frame worklist](../archive/study-reviews/2026-11-23-icm-daughter-formation/entry_annotation_worklist.json) · [Trace helper](https://github.com/ddenberg/Cell-Fate-Specification/blob/4ffe2f269d264643dd4a3818dbb731c3343e6546/utils/compute_Traces.m) · [Compartment audit](../benchmarks/stage_response/PREFORECAST_ICM_ELIGIBILITY_RESULTS.md)

## How well did independently fitted marker thresholds transfer?

We set a cutoff for each reporter separately using one long recording, NG-2. Twelve terminal epiblast and six terminal primitive-endoderm cells supplied the reference groups. We excluded the one annotated double-positive cell from fitting. Each cutoff lay midway between that channel’s two group medians. The reference cutoffs were **162.18** for NANOG and **141.89** for GATA6 in raw nuclear fluorescence units. When we left out each reference cell in turn, NANOG sensitivity and specificity were 12/12 and 6/6, respectively. For GATA6 these were 6/6 and 11/12. All reference cells came from one embryo, and the authors used these markers in assigning terminal lineages. This check measures separation within that recording. Protein-detection thresholds would require matched independent controls. [Reference cells and calibration diagnostics](../archive/study-reviews/2026-11-23-icm-daughter-formation/result.json)

| Application to separate embryos NG-5 and NG-7 | NANOG cutoff, NG-5 / NG-7 | GATA6 cutoff, NG-5 / NG-7 | Double-positive among all 65 starting cells | Double-positive among 20 founders with exclusively eventual-ICM descendants |
|---|---:|---:|---:|---:|
| Registered transfer using the starting median and interquartile range of each channel | 172.40 / 157.00 | 157.58 / 161.90 | 0 | 0 |
| Sensitivity using the unmodified reference fluorescence cutoffs | 162.18 / 162.18 | 141.89 / 141.89 | 14 | 6 |

The reference GATA6 cutoff was 2.32 starting interquartile ranges above its median. With the registered transfer, none of the 20 retrospective ICM founders exceeded that GATA6 cutoff. Applying the raw thresholds instead selected four mothers in NG-5 and two in NG-7. The six belong to the original percentile-based follow-up cohort as well. The fixed embryos provide an independent reason to scrutinize the zero entry count. They cannot identify which live-cell classification is correct. A transition rate with zero eligible founders is undefined. [Per-channel cutoffs and rosters](../archive/study-reviews/2026-11-23-icm-daughter-formation/result.json)

## What could we see in the daughters?

Each daughter started a new persistence clock. We sampled the original marker channels hourly from the first scheduled reading after birth. This first reading fell 0–45 minutes after birth. Persistence required an unchanged profile over the last five consecutive readings, spanning four hours. “Changed” means at least two profiles occurred within that window. The denominator includes both daughters of every eligible founder, including those whose movie ended early. [All mother, daughter and sister records](../archive/study-reviews/2026-11-23-icm-daughter-formation/families.json)

| Threshold rule | Hours after first daughter reading | Daughters observed / enrolled | Sustained double-positive | Sustained NANOG-only / GATA6-only | Changed within window | Movie ended |
|---|---:|---:|---:|---:|---:|---:|
| Raw cutoffs, 6 mothers in 2 test embryos | 4 | 12/12 | 6 | 0 / 0 | 6 | 0 |
| | **8** | **8/12** | **4** | **0 / 0** | **4** | **4** |
| | 12 | 2/12 | 1 | 0 / 0 | 1 | 10 |
| Previous relative rule, 10 mothers in 3 embryos | 4 | 20/20 | 13 | 0 / 0 | 7 | 0 |
| | **8** | **16/20** | **10** | **0 / 0** | **6** | **4** |
| | 12 | 4/20 | 2 | 0 / 0 | 2 | 16 |

At eight hours using raw cutoffs, one fully observed sister pair stayed double-positive, one pair had two daughters that changed profile, and two pairs had one daughter in each category. Two further pairs reached the movie end before eight hours. In an exploratory scan over every available hour, five of the twelve daughters showed NANOG-only at least once and two showed GATA6-only. The longest uninterrupted runs were three and two hourly readings, respectively. None reached the four-hour persistence criterion anywhere in the available records. The daughter data support persistent coexpression and short single-positive excursions in these families. Their late follow-up is too sparse to determine the eventual fate of the remaining daughters. [Independent verification and full-track scan](../archive/study-reviews/2026-11-23-icm-daughter-formation/audit.json)

![Marker profiles in five fixed embryos and the two daughters of each of six retrospectively selected mothers in separate live movies. White intervals mark the end of a recording.](../archive/study-reviews/2026-11-23-icm-daughter-formation/icm_and_daughters.png)

## What would complete the longitudinal test?

The smallest useful data addition is a position-based ICM/TE/uncertain call for each listed entry nucleus, linked to its recording, frame and node ID, plus independent marker-negative and marker-positive nuclear measurements for **each channel** under the same exposure, depth and preprocessing conditions. The usable entry frames are NG-2 frame 96, NG-5 frame 84 and NG-7 frame 72. Matching raw 3D stacks with segmentation labels would also allow blinded entry annotation. For following daughters through the later landmark, both sisters need joint reporter readings through at least 12 hours after their first postdivision reading, with another division recorded explicitly. The authors make supporting data available by request. [Exact nodes](../archive/study-reviews/2026-11-23-icm-daughter-formation/entry_annotation_worklist.json) · [Data availability](https://doi.org/10.1016/j.cub.2025.07.031)

A simulated daughter comparison would additionally need division and a calibrated link between model expression and both fluorescence channels. The fixed circuit in the previous comparison maintains the same 16 cells throughout. [Previous circuit comparison](double_positive_formation_assessment.md)

## Verification

The separate recount rebuilt unbranched cell segments backward from native movie nodes, matched both sisters and all scored hourly readings, and checked all 96 daughter/horizon records across the two overlapping sensitivity analyses. An independent SQL count reproduced the 71 fixed ICM cells. [Audit](../archive/study-reviews/2026-11-23-icm-daughter-formation/audit.json)

```sh
python -m benchmarks.stage_response.icm_daughter_formation
python -m benchmarks.stage_response.icm_daughter_formation_audit
python -m benchmarks.stage_response.icm_daughter_formation_figure
python -m pytest -q tests/test_icm_daughter_formation.py tests/test_double_positive_formation.py tests/test_raw_division.py
```
