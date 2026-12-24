# Stronger local pressure opening increases transfer without building a cavity

All 24 replays finished and reproduced the same qualitative outcome at the two hydraulic settings. No condition connected three wet pockets at once. The largest component at t=36 held 28.2–28.7% of the water in history 1314 and 59.0–59.4% in history 1315. Every run fell short of the required 80% in one enclosed component throughout t=31–36.

## How stronger opening changed transfer

| History | Compliance multiplier | Measurable pairs | Longest qualifying passage with measurable flow | Total simultaneous two-slit time | Final separate compartments |
| --- | ---: | ---: | ---: | ---: | ---: |
| 1314 | 1× | 2 | 3.440–3.443 | 0.035–0.040 | 13 |
| 1314 | 2× | 2 | 4.713–4.715 | 0 | 13 |
| 1314 | 4× | 4 | 9.770–9.830 | 2.515–2.713 | 12 |
| 1314 | 6× | 5 | 7.035–7.143 | 1.385–1.398 | 13 |
| 1315 | 1× | 1 | 0.500 | 0 | 5 |
| 1315 | 4× | 2 | 1.010–1.018 | 0.940–0.948 | 5 |
| 1315 | 6× | 1 | 0.545–0.558 | 0 | 5 |

Intervals span the two hydraulic settings. At 4× compliance in history 1314, qualifying gross transfer increased by about **2.29-fold** and two openings overlapped for more than 2.5 model time units. They joined separate pairs. Even though up to ten wet pockets shared connected contacts when aperture criteria were ignored, no pressure-opened component included more than two. The final leading share fell by 0.30 percentage points relative to the nominal wall, even as the number of separate compartments dropped from 13 to 12.

At 6×, the same three edges in history 1314 attempted to store more water in the neck than their adjoining lobes owned, at t=18, 19.5 and 30.5. The conservative solver rejected these openings in both runs. This happened with zero exterior crossings in 1314. History 1315 had exterior crossings at every compliance, including nominal. Its available wet, enclosed contact groups never exceeded two pockets. Stronger wall response left the number of final compartments at five, with a change in total final water of less than 0.5% relative to nominal.

## Numerical and model scope

Both hydraulic settings use the same archived 0.5-step developmental geometry and the same prescribed signaling, resource and sealing inputs. The compliance sweep scales the equilibrium wall displacement while keeping actual pocket pressure, hydraulic driving pressure, and the wall relaxation time fixed. The area-averaged gap of a qualifying opening divided by the assumed flow length reached 1.37 at 4× in 1314 and 1.67 somewhere in the sweep. The thin-slit assumption therefore limits interpretation of the computed transfer rates, especially at high compliance. The shape and opening parameters were not experimentally calibrated.

All four nominal replays reproduced the preceding study exactly for the saved outputs common to both studies. Independent reconstruction from opening episodes confirmed the overlap durations and maximum connected group. Maximum water and solute balance errors were 2.6×10⁻¹⁵ and 7.2×10⁻¹⁵ in model units. The maximum shared-neck storage residual was 9.0×10⁻¹⁴. No candidate met the registered criterion for a full developmental rerun.

[Protocol](protocol.md) · [Verified replay summary](summary.json) · [Wall-response checks](compliance_checks.json)
