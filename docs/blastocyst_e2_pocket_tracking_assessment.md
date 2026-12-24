# Did one November e2 cavity move inward, or did another pocket overtake it?

**Two coexisting pockets exchanged rank.** Pocket A was larger at 08:35. By 09:05, pocket B had grown past A and remained the largest at 09:35. Both were still visible. In this embryo, the original onset-to-peak comparison therefore measures different spatial pockets at its two ends, subject to a gap in tracking before 07:05. The images support an exchange in dominance. They cannot show whether fluid flowed from A to B. [Half-hour tracking protocol](../archive/study-reviews/2026-12-02-e2-pocket-tracking/protocol.md) · [Source images, Schliffka et al.](https://www.ebi.ac.uk/biostudies/BioImages/studies/S-BIAD1193)

## Tracking the two pockets

All volumes below come from the primary segmentation of 3D stacks. A and B denote positions followed across images. Each time is an acquisition clock reading on 24 November 2020.

| Acquisition time | Pocket A (pL) | Pocket B (pL) | Largest |
|---|---:|---:|---|
| 08:35:13 | 10.40 | 2.73 | A |
| 08:37:43 | 10.59 | 3.21 | A |
| 08:40:13 | 10.01 | 4.00 | A |
| 09:05:13 | 6.10 | 16.05 | B |
| 09:35:13 | 2.86 | 32.24 | B |

Over this hour B gained 29.51 pL (0.492 pL/min on average) while A lost 7.53 pL (0.126 pL/min). Even assigning the entire measured net loss from A to B would account for only about 26% of B’s net gain. Growth and drainage could occur simultaneously. These images give a volume balance and leave the flow between the pockets unmeasured.

We matched all enclosed pockets of at least 0.25 pL by 3D overlap, without requiring them to retain their size rank. Between 08:35 and 09:05, A retained overlap across 94.5% of the smaller of its two masks. For B the value was 99.8%. Pairing the earlier A with the later B gave **zero** overlapping voxels, as did pairing the earlier B with the later A. The centers of successive largest pockets were 45.4 µm apart after correcting for the visible tissue's translation. The corresponding displacements for A and B tracked separately were 2.8 and 7.5 µm.

At thresholds 1.8 (primary) and 2.1, both links establishing the rank exchange passed the registered overlap criteria, with and without tissue-center alignment. At 1.5, A still uniquely matched the later smaller pocket. For B, 98.9% of the smaller mask overlapped but the intersection was only 8.6% of the union, below the 10% requirement. The strict half-hour rule thus leaves B's match unresolved at 1.5. All three thresholds are reported. [Pairwise intersections, distances and sensitivities](../archive/study-reviews/2026-12-02-e2-pocket-tracking/results.json)

The two additional images in the 08:35 burst narrow the observed crossover to **08:40:13–09:05:13**, the 25-minute interval between acquisitions. With those images, both tracks pass the same overlap criteria at **all three thresholds**, in both the microscope and tissue reference frames. At threshold 1.5 the second pocket had already grown enough by 08:40 for its intersection with the 09:05 mask to reach 15% of their union. The data bracket the exchange but leave its exact time open. [Additional-stack protocol](../archive/study-reviews/2026-12-02-e2-pocket-tracking/within_burst_protocol.md) · [Additional measurements](../archive/study-reviews/2026-12-02-e2-pocket-tracking/within_burst.json)

![Two pockets at 08:35, 09:05 and 09:35 with a consistent colour for each pocket](../archive/study-reviews/2026-12-02-e2-pocket-tracking/crossover.png)

Green follows pocket A and orange follows pocket B through the same XZ section. White bars mark 10 µm. A second figure shows all ten onset-to-peak visits in two planes, with colors assigned by size rank. [Half-hour image series](../archive/study-reviews/2026-12-02-e2-pocket-tracking/pocket_sections.png)

## What this changes about the inward shift

The clearest comparison uses the two images bracketing the exchange, which have both pockets in view. From 08:35 to 09:05 the centroid of the **largest** pocket appeared to move **0.147 tissue radii inward**. Over exactly the same interval A moved **0.053 radii outward** and B moved **0.158 radii inward**. At 09:05 B was 0.199 radii closer to the visible tissue center than A. Selecting the larger pocket therefore reverses the apparent direction of A's movement, while B's own center also moves inward as B grows.

Using the largest pocket in each frame reproduces the earlier centroid shift of **−0.381 tissue radii** and the outward-facing edge shift of **−0.169 radii**. Comparing the onset pocket with the final pocket at the corresponding A position gives **−0.026 radii** for the centroid and **+0.018 radii** for the outer edge. The comparison across the early tracking gap is conditional on spatial correspondence. Within the uninterrupted late sequence, A's outer edge went from **0.868 to 0.895 radii** between 08:35 and 09:35. This directly shows why the largest-pocket statistic overstates inward movement of A.

Rotation of the measurement axis can also matter when the selected pocket changes sides. Keeping the original onset axis fixed, A's outer edge shifted by −0.0012 radii from onset to peak. In physical units, its projected coordinate increased by 3.35 µm in the microscope frame, and the visible tissue center increased by 0.78 µm, leaving +2.58 µm relative to that center. The corresponding largest-pocket comparison gives −35.84 µm because the later winner occupies the other side. These are positions in a partially imaged embryo, with changing tissue size and shape. [Previous conditional expansion benchmark](blastocyst_cavity_expansion_assessment.md)

## Why the onset track has a gap

In all three images sampled at 06:35:13, 06:37:43 and 06:40:13, none of the three thresholds found an enclosed pocket above 0.25 pL. To check what disappeared, we located the region covered by the larger pocket both at 06:05 and at 07:05 after aligning the tissue centers. Within this region, 94.1%, 90.3% and 91.6% of voxels, respectively, were dark enough at the primary threshold to count as possible fluid. In each image all of those dark voxels belonged to a single exterior-connected region touching all six image faces. The algorithm discards such components. That explains the missing measurements at those times. A break in the fluorescence boundary leaves open whether a physical opening existed.

Comparing the 06:05 and 07:05 masks directly gave a unique spatial match with 87.5% coverage of the smaller mask and 47.5% intersection over union. The correspondence supports the comparison across the gap. The exchange at 08:40–09:05 can be assessed independently of that early correspondence.

## Reproducing the measurements

Run from the repository root using the archived November image directory on the project data drive. The first command reconstructs the half-hour series. The second verifies cached images or retrieves the four additional stacks from BioImages. Verification reproduced 304 pairwise overlap decisions, independently recounted both crossover intervals by intersecting voxel coordinates, and reproduced both wall shifts from the earlier assessment. Synthetic controls covered an exchange in rank, an ambiguous merger and clipping during image alignment. [Verification record](../archive/study-reviews/2026-12-02-e2-pocket-tracking/audit.json)

```bash
study=archive/study-reviews/2026-12-02-e2-pocket-tracking
export PYTHONPATH=.
python "$study/track.py"
python "$study/fetch.py"  # Use resume.py for interrupted archive transfers.
python "$study/within_burst.py"
python "$study/verify.py"
python "$study/crossover_figure.py"
```
