# How precisely can one ERK reading distinguish cells in a blastocyst?

In live mouse blastocysts, cells often kept the same ordering by ERK reporter signal five minutes later. The reporter values also fluctuated appreciably over those five minutes. In cells subsequently classified as double-positive for NANOG and GATA6, **91.2% of cell pairs kept their order**, while the apparent single-reading variability was **5.86%**. The data support testing predictions based on relative signal within an embryo. They leave the simulation’s assumption of **2% precision in absolute active ERK** unverified. [Simon et al., 2020](https://doi.org/10.1016/j.devcel.2020.09.030) · [Analysis protocol](progenitor_erk_reporter_precision_protocol.md)

## What the measurements show

We reanalyzed the authors’ unsmoothed cytoplasmic-to-nuclear fluorescence ratios from the last 55 minutes of observation (60–115 minutes). Each comparison used consecutive, five-minute readings in the same tracked inner-cell-mass cell. The apparent variability estimates how much one reading fluctuates, inferred from pairs of readings. We first weighted eligible tracks equally in each embryo, then gave each embryo equal weight. The intervals resample whole embryos. [Published data tables](https://github.com/therealkatlab/Simon2020/tree/351a636f60d5bb428cccb4e3f92814c2defc58c9/R_and_data)

| Experimental group | Embryos | Cell tracks | Five-minute pairs | Apparent variability (95% interval) | Range across embryos |
|---|---:|---:|---:|---:|---:|
| Inner cell mass, control | 5 | 94 | 1,006 | 8.11% (6.22–10.12%) | 4.99–11.36% |
| Inner cell mass, MEK inhibitor | 4 | 63 | 671 | 3.26% (2.39–4.34%) | 2.23–4.80% |
| Early blastocyst, double-positive at endpoint | 12 | 97 | 1,055 | 5.86% (4.88–6.92%) | 4.04–9.48% |

The three groups had distinct embryo IDs. Including the whole movie gave 8.70%, 3.59% and 6.35%, respectively. The lower variability during inhibition is consistent with biological ERK dynamics contributing to the control fluctuations. Four inhibited embryos give limited information about variation across future embryos. [Machine-readable results by embryo and time window](../archive/study-reviews/2026-11-23-progenitor-erk-reporter-precision/summary.json)

![Apparent five-minute variation in each experimental embryo](../archive/study-reviews/2026-11-23-progenitor-erk-reporter-precision/reporter_repeatability.png)

For the ordering test we compared pairs of double-positive cells in the same embryo, asking whether the cell with higher reporter signal still ranked higher five minutes later. The 91.2% estimate weights each of the 12 embryos equally and uses 4,890 repeated pair comparisons. Closely spaced cells in reporter value can be hard to distinguish even when overall concordance is high. The authors assigned marker class after imaging, so these results describe the histories of cells with that endpoint. They do not measure their response to depletion. [Original experiment and lineage assignment](https://pubmed.ncbi.nlm.nih.gov/33091370/)

## What the 2% assumption would require

The simulation observes the active fraction of ERK. The microscope observes the localization of a reporter that moves between nucleus and cytoplasm. Converting relative errors between the two requires the local slope of the reporter’s response curve. A shallow slope can hide considerable variation in the active fraction. Sequential images also include genuine signaling, reporter dynamics and tracking effects. Stable cell-specific biases can survive every frame and preserve ranks. The apparent five-minute variation is consequently neither a calibration of active-fraction error nor a general bound on it. [Simulation observation model](progenitor_erk_reading_protocol.md) · [Reporter characterization](https://doi.org/10.1016/j.devcel.2020.09.030)

The Pokrass archive documents six live 5D image sets and six fixed 4D image sets. Live embryos were imaged every 15 minutes and subsequently stained for lineage markers. This design can link reporter history to later NANOG/GATA6 levels. The deposited acquisition description provides neither independently repeated live acquisitions at a common state nor an absolute active-fraction standard. Calibrating the 2% assumption would require estimates of same-state readout error and a reporter response curve over the activity range of interest. [Pokrass et al., 2020](https://doi.org/10.1016/j.devcel.2020.09.013) · [BioImage Archive S-BIAD28](https://www.ebi.ac.uk/biostudies/studies/S-BIAD28)

**Next test.** Use one early, within-embryo ERK rank to predict later NANOG/GATA6 marker class in intact embryos. Include every eligible inner-cell-mass track with an assigned endpoint, including single-positive outcomes. Compare to a developmental-stage-only baseline and a within-embryo rank shuffle, holding out entire embryos. This tests whether the relative signal carries information about subsequent marker state using observables available in the experiment. Predicting recovery after depletion remains a separate endpoint.

## Reproduction

The analysis checks the SHA-256 hashes of `PD03.csv` and `Lineage_2hr.csv` from author commit `351a636f60d5bb428cccb4e3f92814c2defc58c9`. A separate SQL reconstruction agreed on the eligible embryos’ variances and pair-order counts in both time windows. The BioStudies accession metadata is archived alongside the two input tables on data4.

```sh
python -m benchmarks.stage_response.progenitor_erk_reporter_precision
python -m benchmarks.stage_response.progenitor_erk_reporter_precision_figure
```
