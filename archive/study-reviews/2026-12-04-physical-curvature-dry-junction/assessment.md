# Physical curvature and the drainage limit at a dry junction

**The nominal curvature coefficient is close to the estimate from a 0.5 mN/m wall tension. Fourfold curvature is outside the working tension bracket under the same physical scaling.** A mechanically supported liquid slit can carry flow past an empty bulk pocket. In the two representative 1314 snapshots, a supported 100 nm slit transferred far less than the volume needed for one route to produce dominance. A small unsupported closing load reduced actual donor transfer by about 70–290 fold.

## Curvature inferred from model pocket size

For a two-cap lens with contact radius (a), cap half-angle (	heta), and (u=	an(	heta/2)), the physical water volume is (V=pi a^3u(3+u^2)/3). The spherical curvature radius is (R_c=a/sin	heta) and the pressure above the adjacent cellular reference is (2gamma/R_c). The two cap faces are distinct wall interfaces. The pressure jump across each has the same sign and does not sum across both walls.

The calculation maps the model's dry geometry to a 40 µm equivalent sphere and one model water unit to 1% of its volume, or 2.68 pL. It uses the existing 35° angle and a conditional 0.5 mN/m effective tension. A 35–45 µm radius range and 0.2–0.8 mN/m tension range test the dimensional assumptions. The approximate half-millinewton scale is anchored by aspiration of wild-type 8-cell mouse blastomeres. Later ICM aspiration also shows variation in tension at the cell–fluid interface. Neither dataset measures the actual walls of the early microlumens represented by 1314. [Maître et al., 2016, Extended Data Fig. 4](https://pmc.ncbi.nlm.nih.gov/articles/PMC4998956/) · [Moghe et al., 2025, Fig. 2d](https://pmc.ncbi.nlm.nih.gov/articles/PMC11906357/) · [Dumortier et al., 2019](https://doi.org/10.1126/science.aaw7709)

| Saved state | Wet pockets | Median spherical cap radius | Median curvature pressure at 0.5 mN/m | Pressure drop between the two largest enclosed pockets at equal tension |
| --- | ---: | ---: | ---: | ---: |
| t=18 | 31 | 6.54 µm | 153 Pa | 8.84 Pa |
| t=24 | 20 | 7.37 µm | 136 Pa | 2.79 Pa |

The pressure drops across these routes are smaller than the absolute curvature contributions. If the two adjacent cellular reference pressures are equal, the smaller pocket can lose its pressure advantage after only a 9.1% lower tension at t=18 or 3.4% at t=24. The sign is therefore unresolved for a biological donor–recipient pair with unknown wall and cell pressures.

Using the inherited but uncalibrated 50 Pa working pressure unit, the inverse-volume coefficient estimated from the cap geometry and 0.5 mN/m is **0.832**, against **0.829** in the nominal code. The radius and tension bracket gives **0.296–1.522**. The nominal value corresponds to **0.498 mN/m** under the working scale, and the previous 4× coefficient to **1.99 mN/m**. These are coefficient equivalents. The solver separately regularizes the radius with a volume floor of 0.025, subtracts a reference term and adds an envelope load before clipping pressure. For comparison, the median unshifted regularized nominal contributions are 116 and 110 Pa at t=18 and 24. The curvature estimate does not set the absolute hydrostatic gauge or calibrate the wall stiffness. [Native pressure law](../2026-12-04-moving-pocket-neck/run.py)

## Does a path conduct through the same site after bulk drainage?

The two shortest-resistance bypasses link the same two terminal contacts via **010110–011011**, which has exactly zero saved bulk water at both times. The conductive path was about 22.0 µm long at t=18 and 21.4 µm at t=24, with modeled strip width 1.56 µm. The smaller terminal supplies the pressure head at equal tension, and which end is smaller reverses between snapshots. The two-port calculation starts with this middle site's bulk lumen absent. A tracer distinguishes supply from the upstream pocket and water squeezed out of the local slit inventory.

| Result for a slit initially at 100 nm | t=18 route | t=24 route |
| --- | ---: | ---: |
| Time allowed before t=31 | 86.7 min | 46.7 min |
| Redistribution target for one route | 1.52 pL | 1.43 pL |
| Supported 100 nm gap, donor water reaching receiver | 0.270 pL | 0.0457 pL |
| 1 Pa excess closing load, donor water reaching receiver | 0.00381 pL | 0.000160 pL |
| Final gap under 1 Pa excess load | 7.42 nm | 7.39 nm |
| Uniform gap needed to meet the tagged-water target | 178 nm | 312 nm |

The target holds total water fixed and asks how much one leading pocket would need to gain. The pressure clamps keep the head available as water moves. Parallel paths could share the required transfer. At the working tension the supported 100 nm path carried about 18% of the target at t=18 and 3% at t=24. Across the radius and tension ranges, the optimistic uniform-gap requirements neglecting tracer transit ranged from 127 to 282 nm and 223 to 495 nm, respectively. Even the low ends exceed 100 nm for this one route.

With 1 Pa of excess load over the starting hydraulic balance, the 100 nm slits fell below 20 nm within about 11.5 and 6.6 minutes respectively. Inverting the reduced model, the excess loads permitting at least a 20 nm gap through the full windows were at most **0.43 Pa** and **0.047 Pa** for these two geometries. These thresholds depend on the chosen clamp, route, viscosity and load law. They are predictions of the fixture. At 10 and 50 Pa the donor supplied zero tagged water, even as some stored film water left the outlet. The slit reached the prescribed 5 nm capture cutoff in roughly 11–13 minutes and 2.3–2.5 minutes, respectively, across the initial gaps and both routes. Capture represents a conditional adhesion rule. The sealed control has exactly zero hydraulic aperture and zero flow.

## Experimental evidence and the unresolved measurement

Dumortier et al. reported intercellular dextran access and neighboring pockets with coordinated swelling and shrinkage. Their supplementary calculation uses 20–100 nm for intermembrane spacing. These observations support intercellular exchange during cavitation. They do not report a paired aperture or through-flow measurement for a named junction after its bulk lumen is gone. The Le Verge–Serandour and Turlier model assumes finite bridge thickness and recomputes network topology when a lumen disappears. Schliffka et al. observed short-lived inverse blebs and their effects on fluid redistribution. This adds evidence that fluid can be moved dynamically, with no measurement of a sustained passive aperture at the drained site. [Dumortier et al., including Movies 6–7](https://doi.org/10.1126/science.aaw7709) · [Le Verge–Serandour and Turlier, 2021](https://doi.org/10.1371/journal.pcbi.1009333) · [Schliffka et al., 2024](https://doi.org/10.1038/s41556-024-01501-z)

The physical distinction is between an empty **bulk pocket** and a sealed **contact**. The first can retain a conducting cleft if the surrounding walls hold it open. The second has zero passive conductance until some opening mechanism acts. Establishing the first in vivo requires evidence for connected liquid and donor-to-receiver transport through the same site after the central bulk pocket vanishes, together with enough pressure and aperture information to distinguish useful flow from release of stored liquid. The 26 calculations do not choose between the supported and collapsing tissue laws. No developmental parameter was changed.

The closure fixture uses two conservative hydraulic resistances and a volume equal to the moving gap times junction area. Donor tracer starts at zero inside the slit. DOP853 and Radau agreed to within 2.8×10⁻¹¹ nm in final gap and 5.7×10⁻¹⁵ pL in tagged transfer. The maximum water residual was 8.9×10⁻¹⁹ pL. A symmetric squeeze-film fixture matched its analytic inverse-squared-gap law, and equal end pressures produced exactly zero fixed-gap flow. The calculations use saved model coordinates rather than new embryo images.

[Protocol](protocol.md) · [Reproducible results](results.json) · [Curvature and tracer figure](pressure_and_dry_junction.png)
