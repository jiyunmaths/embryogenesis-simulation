# Finite film storage on sparse drainage routes in history 1314

**Up to eight supported 100 nm routes were enough to form one persistent enclosed cavity at both timesteps, with filling charged to the pocket water budget.** The single cavity contained at least 95.27% and 95.38% of all liquid over t=37–42 at the coarse and refined timesteps. Peak film storage was 0.048 and 0.057 pL. A sixteen-route cap also passed at both timesteps.

## Method and checks

The previous 100 nm test kept every enclosed route available and treated the strips as already filled. It formed a persistent cavity in both live 3D resolutions. Filling that whole network would hold approximately 2.2 pL, comparable to the liquid inventory of the simulated embryo. This follow-up limits the number of simultaneously selected routes and charges each filled strip to an upstream donor. [Previous experiment](../2026-12-04-parallel-physical-drainage/assessment.md) · [Protocol](protocol.md)

The live branches start at the zygote with tissue motion, pumping and signaling active. At the t=18 intervention, the current enclosed bulk pockets provide the terminal pressures under the same physical curvature estimate as before. The routing rule uses the largest enclosed wet pocket as the recipient and ranks higher-pressure donors by the flow their minimum-resistance path would support. The list renews every half time unit when a candidate exists, with at most eight or sixteen routes. Strips with shared edges are counted once for storage and use the same conductance in the joint network solve.

A strip of length $L$, width $w$ and supported height $h$ holds $Lwh$ of liquid when charged. Filling moves that amount out of available bulk pocket water, subject to the donor's summed budget for all requested strips. Solute is withdrawn at the donor concentration. A filled strip enters the hydraulic solve on the next microstep. A strip that retires, shortens or loses containment releases its stored contents under the conservative remap rule. The aperture remains prescribed at 100 nm wherever the selected geometry permits it. The routing rule and supported height are model inputs.

The fixed-geometry audit recovered 23 and 32 distinct strips for eight routes at t=18 and 24. Their required charge was 0.0381 and 0.0521 pL. Sixteen routes used 40 and 58 strips and charged capacities of 0.0659 and 0.0940 pL. These inventories represent only the paths at those two nominal snapshots. The live runs update the inventory as the cells move. [Data and independent budget checks](summary.json)

The main readout is free bulk water in the same enclosed pocket divided by the total contained liquid, including stored film water. The pocket has to hold at least 80% at all hydraulic samples from t=37 to 42. We also score t=31–36 to preserve the original timing comparison. Each route cap has a matched control with the same selection rule and zero charged inventory.

## Live results

The coarse and refined columns use developmental steps of 0.5 and 0.25. Percentages in the two share columns are the lowest free-bulk share at any hydraulic sample in the late window. All eight branches passed the t=37–42 test with one wet bulk pocket at t=42. Only the coarse sixteen-route run passed the t=31–36 test among the four charged runs. All four zero-storage controls passed the earlier test.

| Route cap and storage | Minimum share t=37–42, coarse / refined | Peak water in charged films, coarse / refined | Start of sustained dominance, coarse / refined |
| --- | ---: | ---: | ---: |
| 8 routes, charged | 95.27% / 95.38% | 0.0483 / 0.0567 pL | 32.825 / 35.030 |
| 8 routes, zero storage | 99.03% / 98.61% | 0 / 0 pL | 29.5 / 30.0 |
| 16 routes, charged | 94.78% / 94.19% | 0.0836 / 0.0744 pL | 29.5 / 34.495 |
| 16 routes, zero storage | 98.87% / 98.80% | 0 / 0 pL | 28.0 / 29.0 |

In the eight-route charged arms, at most 32 and 36 distinct strips were filled at once. The final cavity held 2.156 and 2.205 pL. The film ledger charged 0.312 and 0.227 pL cumulatively as routes filled and turned over, and returned 0.310 and 0.225 pL to bulk pockets. These returns left 0.0018 and 0.0030 pL in the films at t=42. Transport through subthreshold junctions accounted for 3.875 and 3.562 pL of gross exchange. Net hydraulic inflow into each final winning pocket was 1.802 and 1.821 pL. Gross exchange counts repeated transfers. [Audited branch summaries](summary.json) · [Trajectory figure](sparse_film_drainage.png)

Charging films changed the timing of the dominant pocket's contact loss. In the eight-route runs, the contact disappeared at t=29.5 and 31.5 with charged films, versus t=27 and 26.75 in the zero-storage controls. The conservative remap dispersed the water at that event, and the selected routes collected it again. The timings of the later cavity reflect both the contact event and redistribution. Both route caps and both storage conditions selected the same final contact within each timestep. The winning contact differed between timesteps.

The two timesteps reproduced the cavity outcome after counting the film volume. The study tested one developmental history, support at 100 nm and a routing rule that favors the largest enclosed pocket and reselects routes as geometry changes. Physical aperture persistence and spontaneous selection of these paths remain open. All arms shared the exact untreated prefix, had zero exterior wet crossings and native slit failures, and closed their water and solute ledgers within $1.3\times10^{-14}$ model units. [Audit](audit.py)
