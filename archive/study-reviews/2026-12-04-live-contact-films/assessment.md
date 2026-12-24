# Contact films briefly relay water and predominantly store it

**Water-filled films formed and sometimes carried flow past drained pocket sites. None of the four live runs formed a persistent enclosed cavity.** At t=36, the films held **67.5–80.2%** of the total water. The largest individual bulk pocket held only **0.12%** in each run, far below the 80% criterion over t=31–36.

| Coupling step | Assumed film gap (embryo radii) | Peak fully filled films | Longest shortest route carrying flow (shared edges) | Gross water through drained sites | Longest interval with dry-site relay | Water in films at t=36 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 0.50 | 0.004 | 50 | 6 | 3.80×10⁻⁵ | 0.3400 | 68.4% |
| 0.25 | 0.004 | 60 | 6 | 8.56×10⁻⁶ | 0.0225 | 67.5% |
| 0.50 | 0.007 | 24 | 5 | 1.05×10⁻⁶ | 0.0150 | 80.2% |
| 0.25 | 0.007 | 21 | 2 | 4.55×10⁻¹¹ | 0.0025 | 77.0% |

Gross water is in normalized model units. The duration measures contiguous time with any dry-site relay above the numerical flow threshold, and can include more than one path. A drained site here is a junction with free lobe water below the wet-pocket cutoff. The 0.004 gap supported six-edge paths at both clocks. The amount of water delivered through those routes differed between clocks. The 0.007 gap carried very little relay flow, especially on the finer clock. Peak film counts and route lengths were measured at hydraulic substeps. The figure samples film counts every 0.5 model time units.

## Why longer paths did not concentrate the water

The films had to fill with water before carrying between-pocket flow. There were hundreds of eligible branches near wet pockets. On the saved t=18 validation geometry, fully filling only the 299 paths immediately adjacent to wet pockets would have required 0.616 model water units at gap 0.004 and 1.077 at gap 0.007. Total pocket water in that fixture was 0.842. In the live runs, the growing films divided the available water among many partly filled routes. Across all four runs, total gross film exchange between wet terminals was at most 7.8×10⁻⁵ water units, compared with 0.826–0.830 total water remaining at the endpoint. There was essentially zero net film transfer into the final leading bulk pocket.

Over 94% of the final free water outside films was distributed among sites below the wet-lobe cutoff in every arm. Each run ended with 2–15 wet pockets and no bulk slit left storing water. The largest bulk share never reached even 0.17% in the final window. The model with physical slits and no films left 34.3–44.5% in its largest pocket. The earlier shared-path replay approached 99.9% with negligible storage assigned to those paths. Giving each path finite capacity changed the competition for water.

## Scope and verification

All runs started from one zygote and used active pumping, live signaling and mechanics. Pressure at the t=18 curvature switch matched the original law, and each branch matched its hydraulic-clock control through the switch. Films started empty, grew from supplied water, opened hydraulically only after filling, and used a shared finite contact graph with a geometric clearance allowance. Their liquid volume remained in the conservation ledger through growth, dewetting and geometric remap. The gaps and wetting kinetics were prescribed. Formation in this test means filling and conducting along those hypothesized wettable strips. The calculation does not establish that cell surfaces generate the assumed gap or wetting energy. The bulk merger score stayed false, and there were no exterior crossings or physical neck failures. Endpoint marker labels and tracked daughter scores matched all controls.

The final reruns use separate flow counters for original bulk slits and films. The first two completed trajectories reproduced the earlier trajectories after the counter correction, and only the reported cumulative totals were affected. Independent fixtures verified conservative charging, exact filling subcycling at fixed forcing, and the series conductance of a filled path past a dry junction. Maximum water and salt balance errors were 1.4×10⁻¹⁵ and 7.2×10⁻¹⁵, and the maximum joint film and neck storage reconstruction error was 2.8×10⁻¹⁷. Every final film, neck and free-water allocation reconciled with the total.

[Protocol](protocol.md) · [Verified results](summary.json) · [Wetting and relay checks](preflight.json) · [Capacity fixture](capacity_fixture.json) · [Trajectory figure](contact_films.png)
