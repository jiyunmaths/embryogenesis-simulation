# Slower slit closure leaves the wet pockets disconnected

All 16 replays fell short of one persistent enclosed cavity. Increasing the closing time constant from **0.25 to 16** model units left the largest hydraulically connected group at **two pockets** in both histories and at both hydraulic steps. At t=36, history 1314 still had 13 separate compartments and its leading pocket held 28.6–28.7% of the water. History 1315 had five compartments and its leading pocket held 59.0%. The cavity rule requires at least 80% in a single enclosed component throughout t=31–36.

## What changed with slower closure

| Closing time constant | Longest flowing passage in 1314 at steps 0.005 / 0.0025 | Longest flowing passage in 1315 at steps 0.005 / 0.0025 |
| ---: | ---: | ---: |
| 0.25 | 3.440 / 3.443 | 0.500 / 0.500 |
| 1 | 2.875 / 2.860 | 0.500 / 0.500 |
| 4 | 3.395 / 3.380 | 0.500 / 0.500 |
| 16 | 3.885 / 3.863 | 0.500 / 0.500 |

History 1314 first opened at t=17.625 across all rates. Two slits then overlapped for 0.035–0.040 model units on separate pocket pairs. At the slowest closing rate the longest passage lasted about 0.42–0.45 units longer and qualifying gross flow increased by about 4% compared with nominal closure. Changing the closing rate shifted t=36 leading share by at most 0.022 percentage points at a fixed numerical setting. Every replay in 1315 had one qualifying slit at t=18 for 0.5 units. Both histories retained the same number of final separate compartments at all closing rates.

## Where connectivity failed

History 1314 had connected groups of up to **ten** enclosed wet neighbors when counting all finite shared edges regardless of slit width and area. At least three neighbors were available by those criteria for approximately 20.06 model units. Actual pressure opening reached only two connected pockets. Across the eight replays of this history, 16 aperture episodes later ended below the geometric opening thresholds with both lobes still wet and clear, and eight ended when one lobe fell below the wet threshold. No episode ending coincided with the supporting contact disappearing. These counts describe repeated numerical conditions on one developmental history.

In history 1315 the available enclosed wet-neighbor group itself never exceeded **two** pockets. Two wet pockets crossed the outer envelope at some point on both hydraulic settings. The constitutive sensitivities therefore identify different limits in these two archived trajectories. The available network in 1314 was much larger than the set of pressure-opened paths, while 1315 had too few simultaneous enclosed wet neighbors to support a three-pocket path under the existing rules.

## Scope and verification

The same two saved 0.5-step 3D geometry trajectories and their signaling, seal and resource inputs were prescribed for every replay. Water, solute, wall displacement and stress evolved with conservative remapping. The pressure target and opening time stayed fixed, and the cap angle changed at t=18 in all cases. The extended closing times are uncalibrated sensitivities. Refinement from 0.005/256 to 0.0025/512 tested the hydraulic step and local slit discretization on the same geometry. The previous live 0.25-step developmental trajectories had different contact geometry and remain a separate result.

Independent reconstruction from all slit intervals confirmed the reported simultaneous openings and connected group sizes. The local rate check reproduced the original pressurized opening exactly and the specified unloading exponential through twenty substeps. Maximum water or salt balance error was 6.3×10⁻¹⁵ in model units, and maximum storage reconstruction error was 1.4×10⁻¹⁷. No neck reconstruction or containment failure was reported. No rate met the registered gate for a live developmental rerun.

[Protocol](protocol.md) · [Verified results](summary.json) · [Local rate check](rate_checks.json)
