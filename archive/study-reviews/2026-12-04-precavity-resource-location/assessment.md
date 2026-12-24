# Pre-cavity depletion adds little to tissue depth in September e1

The region where the cavity became visible looked highly depleted in a passive diffusion calculation on the earlier tissue. It was also unusually deep below the outer surface. Once we compared tissue at similar depths, the future cavity sector had **slightly more** modeled resource than expected. Across the registered scenarios, depletion failed to identify that sector beyond the depth-only comparison.

![Resource predictions across 256 directions before and after accounting for depth below the surface](site_comparison.png)

Each dot is an angular sector of one embryo. The diamond marks the direction of the first resolved enclosed cavity. At hour 2.5, the model used the pre-detection envelope and no cavity. The observed direction is from the already examined hour-3 volume.

## How the rankings changed

Each sector samples the same band from 0.65 to 0.85 embryo radii, excluding positions within 4 µm of the tissue exterior. A sector can be at the same radial distance as another sector and still lie deeper below the actual envelope. To account for that, we subtracted the mean concentration at each voxel's depth before averaging within each cone.

| Pre-detection frame | Reference sectors deeper than future cavity | Reference sectors more depleted, raw | Reference sectors more depleted, after matching depth |
|---|---:|---:|---:|
| 1.5 h | 1/256 | 1/256 | 247/256 |
| 2.0 h | 1/256 | 2/256 | 243/256 |
| 2.5 h (primary) | 2/256 | 1/256 | 245/256 |

The table uses moderate uptake and the fixed bath. At 2.5 h the future cavity sector averaged **15.04 µm** below the envelope and **97.43%** of bath concentration. Its mean concentration was **0.098 percentage points above** the expectation at matching depth. The raw minimum among candidate sectors was only **2.4°** from the future cavity direction. The deepest sector was also **2.4°** away. After matching depth, the most depleted sector was **59.8°** away. The lowest concentration anywhere in the volume was close to the center, around **0.03 embryo radii** at 2.5 h, while the visible cavity centroid at hour 3 was **0.77 radii** from the center.

## Sensitivities and checks

All **66** recorded comparisons missed the registered screen that required an unusually depleted region near the observed cavity direction both before and after accounting for depth. These comparisons include three pre-detection times, different uptake strengths, stronger uptake near the outer surface, a finite external transfer resistance, segmentation thresholds and spatial resolutions. They are sensitivity checks in one embryo. In the primary 2.5 h model, shifting the assumed cavity direction by up to 15° still left at least 60% of reference sectors more depleted after accounting for depth. Replacing 2 µm depth bins with 0.5, 1 or 4 µm bins after scoring left 229–246 of 256 reference sectors more depleted. At 1.0 µm grid spacing, 245 of 256 reference sectors were more depleted in the primary cavity direction.

The measurement code verified the original image hashes and no resolved cavity at any of the three image thresholds in these early frames. The largest scaled solute budget discrepancy was below $5.8\times10^{-10}$. Independent rescoring reproduced the primary values. Rotating the synthetic spatial sample and its candidate directions together preserved the measurements. A planted directional deficit was recovered even after subtracting its depth trend.

## What this adds to the delivery test

The earlier matched calculation showed that an existing cavity can modestly improve local resource access by replacing consuming tissue. Here the earlier passive resource field largely rediscovered the geometry of the same embryo. It did not add evidence that an exceptional resource deficit selected the later cavity site. The calculations share a steady first-order uptake model and uncalibrated transport assumptions. We used camera-aligned sectors relative to the tissue centroid. These images supply geometry, with cellular uptake, contact structure, local sealing and tissue rotation left unmeasured for this comparison. Only already exposed September e1 data were used. The next embryo remained unopened.

[Registered comparison](protocol.md) · [Frozen predicted fields and input provenance](forecast.json) · [All scores](scores.json) · [Verification](verification.json) · [Paired delivery study](../2026-12-04-cavity-resource-delivery/assessment.md)

Reproduce with the project scientific Python environment and one OpenBLAS thread. Run `python forecast.py`, write the receipt using `sha256sum forecast.json > forecast.sha256`, then run `python score.py`, `python verify.py` and `python figure.py`. The first program reads the three pre-detection stacks. Scoring uses the earlier archived hour-3 measurement.
