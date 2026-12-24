# Adding flow between all enclosed wet neighbors does not establish cavity dominance

All 16 replays finished. In history 1314, added hydraulic links connected **up to ten wet pockets**, compared with two under the nominal wall law. The added links let water redistribute and reduced the final number of wet pockets. The strongest added links also reduced the largest pocket's final share from **28.7% to 23.6%**. No run sustained 80% of its water in one connected collection or one individual pocket through t=31–36. No run formed a geometrically resolved persistent cavity.

| History | Added conductance | Peak number of wet pockets in a connected group | Total time with a group of at least three | Wet pockets at t=36 | Largest individual share at t=36 |
| --- | ---: | ---: | ---: | ---: | ---: |
| 1314 | 0 | 2 | 0 | 13 | 28.66–28.68% |
| 1314 | 0.008 | 10 | 18.83–18.85 | 10 | 26.82–26.84% |
| 1314 | 0.08 | 10 | 6.800–6.805 | 9 | 24.03–24.06% |
| 1314 | 0.8 | 9 | 1.955 | 9 | 23.57–23.61% |
| 1315 | 0 | 2 | 0 | 5 | 58.99% |
| 1315 | 0.008 | 2 | 0 | 5 | 59.31% |
| 1315 | 0.08 | 2 | 0 | 4 | 58.98% |
| 1315 | 0.8 | 2 | 0 | 5 | 59.46–59.47% |

The ranges span hydraulic steps 0.005 and 0.0025 and local slit discretizations of 256 and 512 intervals. The reported group time is cumulative. It counts any component of at least three pockets at each hydraulic substep. The trajectory figure samples every 0.5 model time units, so it can miss brief peaks.

In history 1314, raising conductance from 0.008 to 0.08 increased the gross flow through the ideal bridges from about 0.133 to 0.261 model water units. Raising it again to 0.8 left gross transfer near 0.259 and reduced the time with three pockets connected to just under two model time units. Final total water stayed within 0.3% of nominal, so the lower share of the largest pocket reflects redistribution rather than a large change in fluid inventory. At t=36 every wet pocket was hydraulically isolated at all four conductances. The added links ceased to qualify as the contact and wetness conditions changed.

History 1315 never supported a group of three enclosed wet neighbors at the same time. Raising conductance had little effect on its final leading share and all conditions retained the exterior crossings already seen in the nominal run. In both histories, physical slit opening was still scored with the original geometric criteria. At conductances 0.08 and 0.8 no physical slit passed those criteria in either history.

## Interpretation and numerical checks

This was an optimistic test of water transport along existing wet contacts. The calculation prescribed the same cell geometry, molecular inputs and pumping history at both resolutions. Ideal bridges add a flow proportional to pressure difference, with no path volume or wall motion. They close when either adjacent pocket becomes too dry or falls inside the envelope clearance margin, or when the finite shared contact disappears. The connected-group readout therefore measures available hydraulic exchange. It cannot establish physical merging. The test establishes that these conductance increases on the available wet graph left insufficient persistent connectivity and concentration for one cavity under the current pressure and replenishment laws. It does not identify how much either law contributed.

The four zero-bridge replays matched the previous nominal results exactly for all common outputs. Independent checks recovered the physical slit overlaps from the edge intervals. The local bridge check confirmed eligibility, pressure-flow direction, and conservation when water and solute moved through links. Whole-run errors stayed below 2.6×10⁻¹⁵ for water, 7.6×10⁻¹⁵ for solute and 1.4×10⁻¹⁷ for neck storage in model units. No runs had neck failures.

[Protocol](protocol.md) · [Verified summary](summary.json) · [Local bridge checks](bridge_checks.json) · [Trajectory figure](wet_connectivity.png)
