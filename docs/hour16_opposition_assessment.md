# Where did the hour-16 cells end up?

In the held-out mouse embryo NG-1, four inner-cell-mass lineages had opposing relative NANOG and GATA6 levels at hour 16. Each cell later divided. Two of the four daughters from NANOG-biased mothers sustained the predicted profile through hours 35–39 and had an epiblast label at hour 40. Neither GATA6-biased mother produced a daughter that passed the corresponding late test, although two of their four daughters received primitive endoderm labels. The hour-16 snapshot identified some lineages whose descendants settled as predicted. It did not reliably resolve both eventual identities. [Registered protocol](hour16_opposition_protocol.md) · [Original movie study](https://pubmed.ncbi.nlm.nih.gov/40749677/)

![One track per NG-1 mother splits at division into both daughters. Colors show each hourly joint reporter profile and the right-hand labels give the authors’ terminal annotations.](../archive/study-reviews/2026-11-24-hour16-opposition/ng1-lineages.png)

## When did the profiles settle?

| Hour-16 mother and bias | First run of five matching observations | Outcome at the end |
|---|---|---|
| 144_171 · NANOG | Hours 17–21 on the shared maternal track | Both daughters had epiblast labels. One held the NANOG profile throughout hours 35–39. The other had an intermediate reading at hour 35 and regained the NANOG profile at hours 36–39. |
| 144_043 · NANOG | Hours 31–35 in one daughter | That daughter remained NANOG-high/GATA6-low through hour 39 and had an epiblast label. Her sister was GATA6-high/NANOG-low at hours 37–39 and had a primitive endoderm label. |
| 144_173 · GATA6 | Hours 31–35 along the path to one daughter | Both daughters had primitive endoderm labels. Both read low in both markers at hours 37–38, interrupting late continuity. |
| 144_017 · GATA6 | Neither descendant path had five matching observations | Both daughters had epiblast labels. |

The two GATA6-biased mothers descended from the same 32-cell-stage founder. Both still qualified as high in *both* markers on the calibrated scale at hour 16. This makes the distinction between an early relative bias and an already exclusive profile consequential here. The five-reading interval spans four elapsed hours. Changing one reading can change a persistence call, as the two daughters of 144_171 illustrate.

## What does the comparison embryo add?

Each hour-16 cell contributes one unit, divided equally at subsequent divisions. “Ever” means at least five consecutive matching observations before the terminal frame. The final five readings were hours 35–39 in NG-1 and 22–26 in NG-2. Each column below gives the fraction of starting-cell weight. NG-2 ends at hour 26.5 and is an already explored development comparison.

| Embryo and early bias | Hour-16 cells (32-cell founders) | Same absolute profile at hours 17–20 | Ever sustained | Matching final label | Sustained late **and** matching label |
|---|---:|---:|---:|---:|---:|
| NG-1 · NANOG | 2 (2) | 50% | 75% | 75% | 50% |
| NG-1 · GATA6 | 2 (1) | 0% | 25% | 50% | 0% |
| NG-2 · NANOG | 3 (3) | 0% | 67% | 100% | 67% |
| NG-2 · GATA6 | 3 (2) | 0% | 0% | 0% | 0% |

In NG-2 all six selected mothers yielded only descendants with epiblast labels. Four daughters from two NANOG-biased mothers had five-reading NANOG runs, first confirmed between hours 22 and 26. One GATA6-biased mother ultimately met the opposite late criterion, with a sustained NANOG profile and epiblast label. This landmark cohort includes pre-existing biases. The earlier NG-2 study separately enrolled only branches newly meeting an absolute single-marker criterion. [Earlier NG-2 test](lineage_heldout_persistence_assessment.md)

## What could the movies resolve?

- **Selection.** The clock starts at the first scheduled reading at or after the embryo reaches 32 tracked cells. We used only hour-16 cells whose traced descendants all belonged to the terminal ICM. Of 61 hour-16 cells in NG-1, 10 met that criterion, eight had two paired readings since birth and four had opposing levels. The other four measured cells had concordant levels or ties. NG-2 had 56 cells at hour 16, 13 eligible, 12 measured and six with opposing levels. Medians for assigning bias used only the eligible early readings. This conditions on eventual ICM membership.
- **Reporter measurement.** For every founder, the absolute reporter rule was calibrated on terminal cells from other founders in the same embryo. In NG-1 it identified 9/13 labelled epiblast and 10/13 primitive endoderm nuclei. In NG-2 it identified 7/12 and 6/6. The registered 80% requirement for each class failed. Repeating the late-window question using only relative ranks in NG-1 gave 75% NANOG-side and 50% GATA6-side continuity. A daughter can retain its relative rank while failing the absolute profile criterion.
- **Decision.** Follow-up was complete for both sides in both embryos. NG-1 missed the prespecified requirements for number of cells and founders, terminal classification and a majority on both sides. The terminal labels also drew on reporter measurements. This experiment measures how the reporters behaved and how well their direction anticipated the authors’ annotations. It cannot estimate a population commitment rate or show that cells would retain their identities under a changed signal. NG-1 has now been opened for this endpoint. NG-7 ended at hour 16, so its individual outcomes remain unknown.

The protocol, scorer, audit and raw-file hashes were frozen before opening NG-1. An independent backward walk reconstructed all 16 scored descendant paths in the two movies and checked 264 pairs of hourly calls. [Registration](../archive/study-launches/2026-11-24-hour16-opposition/registration.json) · [Per-cell readings and terminal labels](../archive/study-reviews/2026-11-24-hour16-opposition/result.json) · [Audit](../archive/study-reviews/2026-11-24-hour16-opposition/audit.json)
