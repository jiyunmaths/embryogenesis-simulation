# Burst assignment and inward cavity movement in the November blastocyst movies

Both late bursts filed under e4 belong with e5. Correcting the analysis labels preserves the all-burst result. All three eligible embryos show an inward shift that meets the locked magnitude and peak-position criteria. Only one of the 64 bursts passes the full-embryo axial coverage check. It contains no detected enclosed cavity. The November data therefore support an apparent shift relative to the visible cortex. They cannot establish how far the cavity moves relative to the center of a fully imaged embryo.

## Which embryo was imaged?

We assessed embryo assignment from microscope position, acquisition time and 3D fluorescence texture before comparing cavity measurements. Every uncontested e4 acquisition reports microscope position 1, and every uncontested e5 acquisition reports position 5. Both disputed TIFFs link by UUID to position-5 OME metadata. Moving their analysis labels to e5 gives 16 bursts per embryo, with all 15 successive intervals exactly 30 minutes for each of the four embryos. The deposited data still identify the two files under e4.

| Disputed burst | OME position | Unshifted correlation with e4 / e5 | Translation-tolerant correlation with e4 / e5 |
|---|---:|---:|---:|
| 07:15:33 | 5 | 0.213 / **0.567** | 0.307 / **0.622** |
| 07:45:33 | 5 | 0.247 / **0.637** | 0.321 / **0.651** |

Each score averages the correlations with the nearest uncontested earlier and later stack from that embryo. For each suspect, each individual e5 reference also scored higher than either neighboring e4 reference. Both scoring methods correctly identified all **24/24** uncontested stacks with bracketing images from both embryos in the leave-one-out check. These are repeated measurements from two embryos. [Predeclared audit](../archive/study-reviews/2026-12-01-november-continuity/protocol.md) · [OME inventory and image comparisons](../archive/study-reviews/2026-12-01-november-continuity/assignment.json) · [Central sections before and after each burst](../archive/study-reviews/2026-12-01-november-continuity/central_sections.png)

## Does the inward shift survive the coverage check?

Eccentricity is the distance between the cavity centroid and the estimated cortex center, divided by the cortex-equivalent radius. The first measurable cavity must be at least 1 pL. The migration test requires a peak of at least 15 pL and at least three bursts at or above 2 pL. A passing trajectory decreases in eccentricity by at least 0.10 and ends at peak volume between 0.15 and 0.55. The embryo is the unit of comparison. [Stage 5 protocol](blastocyst_stage5_prediction_protocol.md)

| Embryo | Deposited all-burst change | Corrected onset → peak eccentricity | Corrected change | Bursts ≥2 pL after correction | Fully imaged bursts with a measurable cavity |
|---|---:|---|---:|---:|---:|
| e1 | −0.292 | 0.717 → 0.425 | −0.292 | 4 | 0 |
| e2 | −0.381 | 0.753 → 0.372 | −0.381 | 8 | 0 |
| e4 | −0.369 | 0.679 → 0.294 | −0.386 | 9 | 0 |
| e5 | 0.000 (one burst ≥2 pL) | 0.666 → 0.311 | −0.355 | 2 | 0 |

The correction changes which burst supplies the peak for e4 and e5. The 07:45:33 burst contains a 64.7 pL enclosed cavity. Attributing it to e5 gives e5 a second qualifying measurement, still short of the required three. In both assignments, e1, e2 and e4 pass the all-burst migration test. The separate all-burst onset prediction passes in 4/4 embryos. The dominance prediction falls short in both assignments. Only 20/23 qualifying bursts (87.0%) have a largest-cavity share of at least 80%, below the locked 90% target.

Applying the coverage filter **before** selecting onset and peak retains just the first e1 burst and no e2, e4 or e5 bursts. That e1 burst has no enclosed cavity at the primary detection threshold. Both assignments consequently yield **zero evaluable migration trajectories out of four embryos**, and no evaluable onset or dominance observations. Requiring clear lateral faces as well gives the same result. The primary axial check requires zero above-threshold cortical area on each outermost optical plane. In the three passing all-burst embryos, the largest bright component on the bottom plane spans approximately 2,444–2,676 µm² at onset and 3,674–4,921 µm² at peak. Those large cortical cross-sections at the imaging boundary make the whole-embryo reference center uncertain. [Per-embryo coverage scores](../archive/study-reviews/2026-12-01-november-continuity/coverage_scores.json)

## Verification and reproduction

The initial e5 download at 06:15:33 ended at byte 21,893,120 and contained only 10 readable optical sections. The public archive reports 85,992,984 bytes. The recovered data matched the original partial checksum over its entire prefix. The complete TIFF has 41 decodable sections, reciprocal TIFF/companion UUIDs and SHA-256 `54a895132824d699ce29717759365aa86b38401c0f5d0b592e6be938f4f8e4f5`.

The final Stage 5 scorer accepted inter-burst intervals from 0.05 to 0.55 h and recorded 195/196 QC checks in the deposited ordering. The earlier exact half-hour schedule would flag seven timestamps there. The corrected assignment restores exact half-hour timing throughout. This change to cadence QC does not enter the migration decision. A separate replay of the Stage 5 observation pipeline produced a byte-identical measurement CSV and the same November evaluation as the completed run.

The audit checks the prediction receipt, reads all 64 TIFFs, verifies their OME links and reproduces the primary segmentation measurements from the image data. It compares the deposited-assignment scores with the Stage 5 evaluation, then applies the same rules to each sensitivity analysis. From the repository root run `PYTHONPATH=. python archive/study-reviews/2026-12-01-november-continuity/audit.py`. [Audit code](../archive/study-reviews/2026-12-01-november-continuity/audit.py)
