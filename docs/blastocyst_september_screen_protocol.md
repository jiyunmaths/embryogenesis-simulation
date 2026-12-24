# Empirical quality-control screen of the September S-BIAD1193 blastocyst movies

## Scope and holdout boundary

BioStudies accession `S-BIAD1193` (`Lightsheet_full_volume_timelapses`, Schliffka et al.) contains eight full-volume mouse blastocyst recordings: four September development embryos (`200907_e4`, `200909_e1`, `200909_e2`, `200909_e3`) and four November evaluation embryos (`201123_e1`, `201123_e2`, `201123_e4`, `201123_e5`). In the [initial single-embryo screen](blastocyst_first_tests_assessment.md), `200907_e4` intersected the bottom optical plane (`z = 0`) at all `16` half-hour bursts, causing 26-connected 3D cavity closure to fail whenever the dark lumen contacted the truncated boundary.

This protocol screens all four September recordings (`16`, `16`, `16`, and `14` half-hour bursts; `62` first-frame `t0001_Channel_1.tif` stacks total) under one uniform automated quality-control and enclosed-cavity rule before freezing any Stage 6 observation model. **All November `201123_*` paths remain strictly unopened and are blocked by hard runtime assertions.**

## Preprocessing and measurements

For every burst across `200907_e4`, `200909_e1`, `200909_e2`, and `200909_e3`:

1. **Metadata and integrity:** Parse the companion OME-XML (`Pixels`), require `SizeX = 1024`, `SizeY = 1024`, `SizeZ = 41`, `SizeC = 1`, `uint16` pages, `µm` physical voxel sizes `(dx, dy, dz)`, exact `0.5 h` inter-burst spacing from acquisition timestamps, and record the SHA-256 digest of every TIFF stack.
2. **Uniform background subtraction and ROI:** Average `4 × 4` blocks in `XY` (`256 × 256`). Estimate row-wise camera baseline as the median across outer pure-bath columns `x_4x ∈ [0, 30) ∪ [226, 256)`, crop to `y_4x ∈ [30, 226), x_4x ∈ [25, 215)` (leaving `> 10 µm` of bath around all four embryos), and smooth each optical section with a `1.2`-block `XY` Gaussian filter.
3. **Axial truncation (`first_z` and `last_z`):** Label bright cortical pixels (`signal > 2.0`) on `z = 0` and `z = 40`, record the largest connected bright area (`µm²`) on each extreme plane, and call a stack **axially untruncated** only when both extreme planes are zero (`0 µm²`).
4. **3D enclosed cavity census (`τ ∈ {1.5, 1.8, 2.1}`):** At each background-subtracted threshold `τ`, label 26-connected low-intensity components (`signal < τ`). Retain components that do not touch any face of the `[41, 196, 190]` subvolume and have physical volume `≥ 250 µm³` (`~8 µm` equivalent sphere diameter). Record:
   - Enclosed cavity count `n_enclosed`, largest enclosed volume `largest_um3`, second-largest volume `second_um3`, and `largest_share = largest_um3 / sum(enclosed_um3)`.
   - Multi-pocket coexistence (`n_enclosed ≥ 2` with `second_um3 ≥ 250 µm³`).
   - Physical 3D internal eccentricity `||x_cav − x_cortex|| / R_cortex` at `τ = 1.8` whenever `largest_um3 ≥ 1,000 µm³`, where `x_cortex` and `R_cortex = (3 V_tissue / 4π)^(1/3)` are computed from the 3D hole-filled bright tissue mask (`signal > 2.0`) in physical `µm` coordinates.
   - Macroscopic collapse/ deflation episodes: any burst-to-burst decrease `> 30%` (or loss of enclosure to `0`) from a preceding enclosed cavity `≥ 5,000 µm³` at `τ = 1.8`.

## Verification and outputs

Save `september_measurements.csv`, per-embryo `central_z20` montages (`10 µm` scale bar, cyan `τ = 1.8` enclosed lumen boundary), isotropic physical-scale `XY / XZ / YZ` orthogonal cross-sections at each embryo's peak enclosed cavity burst, and `summary.json` with SHA-256 provenance. Require `100%` pass on OME geometry, `0.5 h` cadence, holdout path exclusion, positive signal dynamic range, and synthetic 3D enclosed vs. z-truncated phantom tests.
