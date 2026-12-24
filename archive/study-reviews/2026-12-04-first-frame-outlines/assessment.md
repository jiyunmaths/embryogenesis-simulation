# Can we identify both pockets in the first frame?

**In the four unaltered calibration first frames, I could not independently outline a single enclosed intercellular pocket with a traceable top and bottom.** This gives zero embryos with a reviewable natural pair out of four. The fraction of natural pockets the detector recovered is **unmeasurable**. Calling it 0% would incorrectly count missing reference labels as detection failures.

I examined the 41 optical sections in the frozen detector's central field for each embryo with the identifiers masked. I compared contrast-adjusted linear images, enhanced views and perpendicular sections. No detector output or seeds were used to draw the reference outlines. I knew the earlier aggregate results. This is an assistant's image reading, without independent expert adjudication or a fluid-specific label. The public file index supplied no matching first-frame 3D pocket masks. The available author ROIs in the September movies belong to later bursts.

| Calibration embryo | Why no natural outline qualified | Detector hits on the separate two-pocket drawing control |
|---|---|---:|
| 200907_e4 | Dark flanks beside bright junctions blended into cell contents on adjoining sections. | 2/2 |
| 200909_e1 | A cleft between peripheral cells appeared enclosed higher in the stack, but closure toward the bath could not be established lower down. A smaller spot lacked two traceable perimeters. | 1/2 |
| 200909_e2 | Rounded dark regions lay inside larger textured, cortex-bounded profiles. The contacts appeared as bright seams. | 2/2 |
| 200909_e3 | Dark foci could not be separated from cell interiors. The seams did not enclose a distinct fluid space. | 2/2 |

## What happens when the pair is visible?

To check the outlining procedure, I drew per-slice contours on eight masked first-frame tiles. Four contained an inserted pair and four had no added pocket. Each embryo contributed one of each. All inserted pairs had a 4 µm reference footprint radius, 8 µm full thickness and 2 µm lateral edge gap at equal size. The starting volume assignment made one member larger. I knew the general shape, but not the answer key, seeds or detector masks when drawing. All eight outlines matched their hidden physical masks (intersection over union 0.682–0.877). I drew no pocket on the four sham tiles.

The unchanged seeded detector recovered **4/4 larger pockets, 3/4 smaller pockets and 3/4 pairs** against those independently drawn contours. In 200909_e1 the smaller object was visible to the reader. The low-intensity component at its detector seed ran into surrounding background and reached the crop boundary. The enclosure filter therefore rejected it. The nearest accepted centroid was 9.64 µm away, beyond the 2 µm fallback. This identifies a segmentation failure in a case where both outlines were measurable. It does not identify the anatomy of a natural cavity.

![Unaltered peripheral cleft in different optical sections and an independently outlined planted pair with one detector miss](first_frame_comparison.png)

The upper row shows unaltered tissue in 200909_e1. The lower row uses a separate location in that embryo and shows one section of the control. Cyan marks the independent outlines and orange the frozen detector. White bars are 5 µm.

## Across the full range of starting geometries

I also compared each first-frame detection directly to the known inserted 3D masks across all 66 geometries, six locations and two starting size assignments. The two movie cadences and crossing and non-crossing trajectories share their first frame and are counted only once. A target had to pass the frozen volume overlap and centroid checks. Its partner could fail independently. A pair required two distinct correct masks. No initial rank or later tracking was required here.

| Embryo | Larger pocket | Smaller pocket | Complete pair |
|---|---:|---:|---:|
| 200907_e4 | 242/792 | 159/792 | 76/792 |
| 200909_e1 | 301/792 | 186/792 | 95/792 |
| 200909_e2 | 441/792 | 300/792 | 261/792 |
| 200909_e3 | 437/792 | 293/792 | 252/792 |
| **Repeated test configurations** | **1,421/3,168 (44.9%)** | **938/3,168 (29.6%)** | **684/3,168 (21.6%)** |

Overall, 2,359/6,336 individual inserted pockets were recovered (37.2%). Exactly one member was recovered in 991 configurations and neither in 1,493. All 3,168 pair decisions agreed with the previously saved first-frame identity checks. The small drawing control uses one deliberately favorable geometry. Its four positive tiles are included in this wider panel. The biological sample size remains four embryos.

**Decision.** The scoring rule is unchanged and the evaluation embryo remains unopened. A second blinded reader can use the four original-time calibration stacks and blank labels in the [annotation packet](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/blastocyst-first-frame-outlines-v1/independent_reader.zip). If those frames still do not yield verifiable pockets, use an already exposed calibration acquisition with independent extracellular contrast or linked optical-section outlines before making a new embryo prediction.

[Locked protocol](protocol.md) · [Native reading decisions](native_decisions.json) · [Independent outlines and lock](outline_lock.json) · [Per-outline comparisons](reader_matches.csv) · [Full first-frame counts](known_mask_trials.csv) · [Earlier frozen decision](../2026-12-04-paired-pocket-observation/frozen_observation_rule.json)
