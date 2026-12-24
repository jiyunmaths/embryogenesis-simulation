# A drainage-rate screen using Dumortier et al. (2019)

The journal did not serve the five-second Movie 6 file. The authors' archive has microscopy and measurements for the paper's figures, including a calibrated five-minute recording. The following measurements use that recording and the published Figure 1B traces. The membrane signal does not resolve the thickness of a liquid path between the specific pockets. [Accepted manuscript and supplement](https://hal.sorbonne-universite.fr/hal-02315507/document) · [Authors' microscopy archive](https://ressources.curie.fr/frackening/)

## Area measurements

I digitized the blue multicellular microlumen fit and the purple blastocoel trace in Figure 1B at 260 and 320 minutes. The multicellular microlumen shrank from **17.46 to 8.40 µm²**, or **−0.15 µm²/min**. Over the same interval the blastocoel grew from **103 to 229 µm²**, or **+2.10 µm²/min**. These are cross-sectional areas. The panel does not establish adjacency or show that one pocket supplied the other's gain. The archived kinetics workbook gives fit summaries by embryo and interface and provides no linked source-to-destination assignment. [Digitized points](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/dumortier-drainage-pilot-v1/traces.csv) · [Published study](https://doi.org/10.1126/science.aaw7709)

In the archived recording `180124_e3.tif`, I traced a growing cavity on optical section 7 (zero-based) at frames 44, 46 and 48. The areas were **294, 428 and 543 µm²**, giving an average **+12.4 µm²/min** over 20 minutes. The pixel size was 0.1034 µm and z spacing was 2 µm. A two-pixel shift of the endpoint outlines gives a rate sensitivity of about 1.5 µm²/min. The adjacent small candidate's contour and appearance changed across z. It was unsuitable for a paired volume-loss estimate. The measured growing cavity is a separate example from the Figure 1B interval. [Raw-section overlays](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/dumortier-drainage-pilot-v1/raw_growing_lumen.png) · [Trace coordinates](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/dumortier-drainage-pilot-v1/raw_growing_lumen.json)

## Conditional capacity of a passive slit

Dumortier et al.'s supplementary model assumes an intermembrane spacing of **20–100 nm** from prior ultrastructure work. This is a literature range. Neither the available membrane sections nor the published curves measure an event-specific gap. Use the parallel-plate approximation $Q=(w/L)h^3\Delta p/(12\mu)$, where $h$ is aperture, $w$ is wetted width, $L$ is path length, $\Delta p$ is the pressure drop and $\mu$ is viscosity. For the illustrative bounds below set $w/L=1$, $\mu=10^{-3}$ Pa s and vary $\Delta p$ between 10 and 100 Pa. The pressure interval is a sensitivity range inspired by published hydrostatic scales. Its magnitude and sign across this pair were unmeasured. [Dumortier et al., supplementary text](https://hal.sorbonne-universite.fr/hal-02315507/document) · [Le Verge-Serandour and Turlier, S1 Table](https://doi.org/10.1371/journal.pcbi.1009333.s002)

| Slit aperture | Capacity at 10 Pa | Capacity at 100 Pa |
|---|---:|---:|
| 20 nm | 0.40 µm³/min | 4.0 µm³/min |
| 50 nm | 6.25 µm³/min | 62.5 µm³/min |
| 100 nm | 50 µm³/min | 500 µm³/min |

A conversion of the reported area slope to volume requires the change in out-of-plane shape. For an illustration only, take a constant effective depth $dV/dA$ of 1 µm for each published trace. The shrinkage rate then corresponds to 0.15 µm³/min and needs a **7–14 nm** aperture over the pressure scenarios. The blastocoel growth corresponds to 2.10 µm³/min and needs **16–35 nm**. At an effective depth of 5 µm the requirements rise to **11–25 nm** and **28–59 nm**. These calculations evaluate the rates individually. They do not identify the shrinking cavity as the source of the entire blastocoel gain. A real path with serial constrictions has higher resistance than one using its widest measured gap everywhere. [Calculated pressure, depth and width/length sensitivities](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/dumortier-drainage-pilot-v1/bounds.json)

**Passive flow is compatible with the published area-rate scale under some of the assumed geometries.** The fast Movie 6 donor-recipient event and its gap-specific bound remain open. The source needed to decide that event is the five-second sequence or its original z-stacks, plus a bound on path aperture and pressure drop. A projected sequence can support area rates and an upper bound on resolved path dimensions, while volumetric exchange requires z information or an independently constrained shape conversion.

## Reproduction

Render page 4 of the HAL PDF at 360 dpi and crop pixel coordinates `(360,1258,1393,2082)` from the page image. Pass the result to `python -m benchmarks.dumortier_drainage_bound FIGURE OUTPUT`. The script extracts curve centers at two calibrated abscissae and calculates the SI slit-flow conversion. The output includes a hash of the crop. The raw trace uses the authors' uncompressed TIFF, frame interval and XResolution metadata. Coordinates in the JSON are native TIFF pixels. [Rate and capacity script](../benchmarks/dumortier_drainage_bound.py)
