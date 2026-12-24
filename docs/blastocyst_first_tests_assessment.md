# First blastocyst tests

**A small difference in pocket size can grow by hydraulic exchange alone.** The CPU solver reproduced the independently calculated rate and time course. In a public mouse embryo movie, a cavity could be traced in individual optical sections. The first sampled z-plane already cuts through the tissue, which prevents recovering the complete outer envelope needed to measure cavity offset in this embryo. [Frozen protocol](blastocyst_first_tests_protocol.md) · [Public dataset](https://doi.org/10.6019/S-BIAD1193)

## Fluid competition on CPU

The test began with existing spherical pockets at equal surface tension. The smaller pocket has higher Laplace pressure. An open channel lets it drain into the larger one, amplifying the initial difference. Model time, channel conductance and pump strength are dimensionless.

| Test | Result |
|---|---|
| Equal radii, labels reversed, channel closed | Equal connected pockets stayed equal. Reversing the 1% radius advantage reversed which pocket drained with the same crossing time. Disconnecting the unequal pockets eliminated redistribution. |
| Small initial asymmetry | The measured exponential growth rate of the volume difference was 1.00000002. Linear theory gives 1. |
| Closed unequal pair | The smaller pocket reached half its initial volume at 3.45779844 model units. Independent integration of the one-variable volume balance gave the same time. |
| Pump and bath active | At 3.26573, the larger pocket held 76.74% of the fluid with the strong channel and 50.94% with a channel 100 times weaker. The weak-channel pair had two growing pockets at the endpoint and no half-volume crossing by time 6. |
| One pocket with an external pump | A sealed pocket grew from volume 4.189 to 4.777 by time 6. The leaky pocket reached half its starting volume at 4.455. The sealed pocket retained more fluid at that same time. |

All 47 registered checks passed over ten cases at two timesteps. The largest relative water or solute budget residual over both clocks and all recorded times was $2.01\times10^{-11}$. Two additional code tests passed, including an independent DOP853 integration with concentration as a state variable. The measured instability applies to redistribution between pre-existing pockets. No cell mechanics, contact opening, cavity position, or calibration to mouse hours entered this calculation. [Numerical results](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/blastocyst-first-tests-v1/hydraulics/hydraulics.json) · [Solver](../benchmarks/blastocyst_hydraulics.py) · [Independent tests](../tests/test_blastocyst_hydraulics.py) · [Hydro-osmotic theory](https://doi.org/10.1371/journal.pcbi.1009333)

## What one public mouse movie can measure

The manifest contains eight embryo identifiers in the full-volume light-sheet series. Four September embryos supply development data. Four November embryos remain reserved with their images unopened. For the first September embryo, `200907_e4`, we sampled the first raw stack of each of its 16 half-hour bursts. The two single-plane exports listed alongside the raw data were excluded. This series is separate from the treatment directories. Its OME channel is named “Channel 1” and does not independently encode the genotype, treatment or a cell-fate marker. [Archive and acquisition methods](https://www.ebi.ac.uk/biostudies/bioimages/studies/S-BIAD1193) · [Schliffka et al., 2024](https://doi.org/10.1038/s41556-024-01501-z)

Each selected stack has 41 optical planes, 0.1733 µm pixels in the image plane and 2 µm spacing between planes. The 10-second interval in the acquisition metadata applies to successive stacks *within* each burst. The worked trajectory spans 0–7.5 hours after the first acquisition, at 30-minute intervals. On optical section 21 a single observer traced a visible cavity wall at five times. Approximate areas are rounded to reflect manual delineation.

| Time since first acquisition (h) | 0–2.5 | 3.0 | 3.5 | 4.0–4.5 | 5.0 | 5.5–6.0 | 6.5 | 7.0 | 7.5 |
|---|---|---:|---:|---|---:|---|---|---:|---:|
| Visible cross-section (µm²) | No distinct large cavity | 510 | 1,200 | Far wall unresolved | 590 | No distinct large cavity | Lower wall ambiguous | 840 | 1,330 |

The first trace at 3 h establishes visibility on this section. Smaller pockets or a cavity outside the sampled plane could have appeared earlier. An unscored frame has no assigned area. The changes in section area could include cavity growth, collapse, or movement relative to the plane. The images measure neither the amount exchanged between pockets nor the number of independent embryos in which coarsening occurs. The authors separately describe following the blastocoel backward on 3D stacks using LimeSeg. The deposited bleb annotations mark another structure. Their analysis and these traced areas use different observation rules. [Measurement sheet](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/blastocyst-first-tests-v1/movie_assessment/measurements.csv) · [All 16 sections and contours](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/blastocyst-first-tests-v1/movie_assessment/central_sections.png) · [Source and trace coordinates](../benchmarks/blastocyst_movie_measurement.py)

### How far the 3D measurements go

At 3.5 h the cavity can be followed through orthogonal sections. A connected dark core surrounded by cortex measured **24.5–28.8 pL** across three exploratory intensity cutoffs. At 5 and 7 h the enclosed component measured 5.5–7.7 and 10.2–13.2 pL, respectively (1 pL = 1,000 µm³). These ranges describe sensitivity to segmentation. Fluid closer to a bright wall can fall outside the traced core. At 3 h the component connected to the image boundary at two of the three cutoffs. At 7.5 h it did so at all three. Such connections show ambiguity in the images and give no evidence of an actual leak. [Three perpendicular sections at 3.5 h](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/blastocyst-first-tests-v1/movie_assessment/cavity_3p5h.png)

At all 16 times, a contiguous patch of tissue signal on the first z-plane occupied roughly 980–2,780 µm². Truncation therefore affects the envelope even when the cavity itself can be followed in three dimensions. Whole-embryo cavity fraction, center-to-cavity displacement, early pocket count, and transfer between previously separate pockets remain unscored. No independent ICM label is present. An independently measured large-cavity volume could be compared with the model from these images before a whole-embryo axis can be scored.

The volume sensitivity check averages 4 × 4 pixels in each optical section, subtracts the camera background estimated from the lateral margins and smooths in-plane. In the five manually traced frames it seeds a three-dimensional component at the polygon centroid and repeats at 1.5, 1.8 and 2.1 corrected camera counts. A component touching any image boundary, including via diagonal voxel paths, is flagged. All 16 central sections used to choose the traces matched the corresponding full-stack sections byte for byte. The authors retain credit for the source microscopy, deposited under CC BY-NC-SA. [Machine-readable provenance](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/blastocyst-first-tests-v1/movie_assessment/provenance.json)

## Decision

Advance the hydraulic equations to a fixed contact network with matched sealed, leaky and disconnected controls. For biological calibration, use the three other September embryos to seek complete outer envelopes, obtain independent cavity traces and estimate the minimum pocket size, total lumen fraction and localization error that the images support. Keep first visibility, dominance and transfer between pockets as separate measurements. The November session can evaluate a frozen observation rule afterward. [Blastocyst test plan](blastocyst_test_plan.md)
