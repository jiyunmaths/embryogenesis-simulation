# Mouse blastocyst census, marker and lumen targets

## Untreated embryo census and marker profiles

The open Saiz calibration subset contains 22 untreated embryos from four litters. Nine are starting littermates and 13 are cultured endpoint controls. The stage below comes from each embryo's observed cell count and source stage at imaging. A control from a litter that entered treatment calibration at 32–64 cells can therefore contribute its measured untreated census after passing 120 cells. The separate cohorts reserved for treatment-response evaluation remain closed. [Saiz et al., 2016, Figure 1 and Methods](https://doi.org/10.1038/ncomms13463) · [Source tables and code](https://github.com/nestorsaiz/saiz-et-al_2016)

| Observed stage | Embryos / litters | Observed total | ICM min–max (median) | Mean ICM/total | Mean EPI / PrE / DP / DN within ICM |
| --- | ---: | ---: | ---: | ---: | ---: |
| <32 | 1 / 1 | 31 | 11 | 35.5% | 0.0 / 9.1 / 90.9 / 0.0% |
| 32–64 | 3 / 2 | 37–61 | 10–24 (16) | 36.2% | 15.0 / 1.4 / 79.4 / 4.2% |
| 64–90 | 6 / 2 | 67–87 | 20–28 (27.5) | 32.8% | 17.0 / 35.0 / 46.7 / 1.2% |
| 90–120 | 8 / 4 | 91–106 | 12–35 (24.5) | 23.5% | 37.9 / 50.3 / 10.7 / 1.1% |
| >120 | 4 / 2 | 124–144 | 23–46 (39) | 27.7% | 48.1 / 47.3 / 4.6 / 0.0% |

EPI and PrE denote the authors' NANOG-dominant and GATA6-dominant marker classes. DP and DN are double-positive and double-negative. Fractions use all ICM cells, including DP and DN, and average embryo fractions equally. These intervals are observed minima and maxima from small cohorts. At the closest observed counts to 128, the 127- and 132-cell embryos have 36 and 42 measured ICM cells. Neither of those nuclei-based censuses measures complete geometric coverage or a cavity volume. [Saiz et al., 2016, Methods](https://doi.org/10.1038/ncomms13463)

| Embryo | Cohort | Total | ICM | EPI | PrE | DP | DN |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 072814_R3P_LM2 | Start | 31 | 11 | 0 | 1 | 10 | 0 |
| 041114_R5_LM1 | Start | 37 | 10 | 2 | 0 | 8 | 0 |
| 041114_R5_LM2 | Start | 38 | 16 | 0 | 0 | 14 | 2 |
| 072814_R3P_LM1 | Start | 61 | 24 | 6 | 1 | 17 | 0 |
| 051514_R3_LM1 | Start | 67 | 27 | 0 | 1 | 26 | 0 |
| 051514_R3_LM3 | Start | 78 | 20 | 0 | 4 | 16 | 0 |
| 032514_R4_LM1 | Start | 80 | 28 | 7 | 13 | 8 | 0 |
| 032514_R4_C2 | Endpoint | 85 | 28 | 11 | 14 | 2 | 1 |
| 032514_R4_LM2 | Start | 85 | 26 | 8 | 15 | 2 | 1 |
| 051514_R3_LM2 | Start | 87 | 28 | 2 | 9 | 17 | 0 |
| 072814_R3P_C2 | Endpoint | 91 | 15 | 5 | 10 | 0 | 0 |
| 041114_R5_C1 | Endpoint | 93 | 26 | 4 | 2 | 20 | 0 |
| 072814_R3P_C3 | Endpoint | 100 | 18 | 8 | 9 | 1 | 0 |
| 032514_R4_C1 | Endpoint | 101 | 34 | 17 | 17 | 0 | 0 |
| 072814_R3P_C1 | Endpoint | 103 | 23 | 11 | 10 | 0 | 2 |
| 032514_R4_C3 | Endpoint | 104 | 26 | 8 | 18 | 0 | 0 |
| 051514_R3_C2 | Endpoint | 105 | 12 | 5 | 7 | 0 | 0 |
| 041114_R5_C3 | Endpoint | 106 | 35 | 14 | 20 | 1 | 0 |
| 041114_R5_C2 | Endpoint | 124 | 23 | 7 | 15 | 1 | 0 |
| 051514_R3_C4 | Endpoint | 127 | 36 | 20 | 15 | 1 | 0 |
| 051514_R3_C3 | Endpoint | 132 | 42 | 20 | 20 | 2 | 0 |
| 051514_R3_C1 | Endpoint | 144 | 46 | 27 | 16 | 3 | 0 |

Reproduce the extraction with `python -m benchmarks.mouse_blastocyst_targets`. The script checks the hashes of the three prepared inputs, counts source cell IDs and the four `Identity.km` classes within the `TE_ICM` compartment, and checks the result against the prepared embryo summaries and each embryo's `Cellcount`. It reads neither the full Saiz outcome table nor the reserved outcome files. [Prepared calibration protocol](../benchmarks/stage_response/README.md)

## Direct geometry and fluid volumes

Niwayama and colleagues tracked four uncompressed mouse embryos with membrane-defined geometry. Control averages rose from 11 to 22 strictly inside cells as total cells rose from 32 to 62 over 17 h. An inner cell here has no embryonic exterior surface, so this is the closest observable to the model's geometric inside flag. The open Saiz counts give a molecular census at later stages. A comparable strictly covered census at 128 and a per-embryo pairing of coverage and measured lumen volume are still unavailable in these data. [Niwayama et al., 2019, Figure 6D](https://pmc.ncbi.nlm.nih.gov/articles/PMC6892278/#fig6)

Ryan and colleagues show directly segmented lumen volumes in two example time-lapse movies. Both example lumina measure 26 pL at 45 min after first segmentability. At 165 min they measure 48 and 52 pL, and at 285 min 85 and 72 pL. Fixed-embryo panels show examples of 244 pL at E3.5 and 525 pL in an E4.0 DMSO control in Figure 4A, and 149 pL at E3.5 and 335 pL at E4.0 in Figure 5B. Figure 4B reports separate distributions over 21 E3.5 WT and 24 E4.0 DMSO embryos. The labels in the representative panels are individual values. These volumes put the model's 205 and 450 pL comparisons on an experimentally observed scale. The reports do not establish those exact volumes as cohort means at 64 and 128 cells, a one-to-one census calibration, or a native filling rate. [Ryan et al., 2019, Figures 3–5](https://www.hubrecht.eu/app/uploads/2021/12/Hiiragi_2019_Lumen-expansion-facilitates-epiblast-primitive-endoderm-fate-specification-during-mouse-blastocyst-formation.pdf)

## Use in an untreated signaling comparison

Compare model geometry and marker composition at matched **total embryo** stages. Report strictly inside counts, ICM-class counts if present, and retained original inner descendants separately. Score the four experimental marker fractions inside the declared ICM, with a distinct observation rule for each reporter so that double-positive and double-negative are distinguishable. If the model emits only NANOG-high, GATA6-high and unresolved, report DP and DN as unresolved for the comparison and count that coarser observation model as a limitation. Early marker coexpression is a separate target from the near balance of late EPI and PrE. These already-open, cultured controls can inform calibration. They provide no unseen prediction test and no measurement of lineage-specific recovery or hydraulic coupling.
