# Replenishing only draining donors in history 1314

**Donor replenishment sustained substantially more flow through drained junctions, but no tested arm formed a persistent enclosed cavity by t=42.** Replacing all realized net film export raised gross dry-junction transport to 2.916 and 2.409 pL at the two timesteps. The largest pocket ended at 43.18% and 56.84% of the contained water. The stronger donor-maintenance test crossed 80% briefly on the coarse clock before the supporting contact disappeared.

## Matched comparison

The previous short diagnostic maintained all the bulk pockets in a fixed geometry. That reservoir strongly increased flow, but its restored donor and receiver inventories exceeded the assumptions of the finite-water live runs. This test supplies only the bulk pockets that are net exporters through the added pressure-driven films. [Geometry and pressure controls](../2026-12-05-film-geometry-pressure-controls/assessment.md)

History 1314 evolves from its zygote with tissue motion, pressure changes and endogenous pumping. From t=18, the primary intervention replaces the water actually exported by each net donor over each hydraulic step. A sensitivity replaces half. Direct injection is zero for net recipients and pockets with zero film exchange. The added solution has the concentration of the exporting pocket just before the exchange. The source pays no separate allowance for charging a film, and all water and salt in the film bank remain in the ledger. The replenishment is supplied by an external reservoir whose cumulative availability is unlimited in this test. [Protocol](protocol.md)

The two developmental steps are 0.5 and 0.25, with hydraulic steps 0.005 and 0.0025. We compare against the nominal live pressure-driven runs with the same untreated prefix. The main cavity criterion is an enclosed bulk pocket retaining at least 80% of total contained liquid at every hydraulic step from t=37 to 42. The film bank is in the denominator. Report gross exchange through drained sites separately from net influx or direct dosing at the final leading pocket. The same contact can change its flow direction across different hydraulic steps. [Audit](audit.py)

A stronger donor-maintenance control also compensates concurrent net water loss from the native exchange and membrane laws. It is limited to the same set of current net film exporters and leaves the film charge as a separate debit. The extra ordinary-loss replacement is recorded separately. The pressure of each donor still follows its changing liquid volume. [Maintenance protocol](maintenance_protocol.md)

## Primary live results

| Donor replacement | Gross relay exchange t=18–42, coarse / refined | Gross relay exchange t=37–42, coarse / refined | Largest pocket at t=42, coarse / refined |
| --- | ---: | ---: | ---: |
| No added water | 0.147 / 0.284 pL | 0.0012 / 0.0468 pL | 32.60% / 49.78% |
| Half of net film export | 0.328 / 0.647 pL | 0.0339 / 0.0931 pL | 33.23% / 53.49% |
| All net film export | 2.916 / 2.409 pL | 0.8662 / 0.3014 pL | 43.18% / 56.84% |

The full replacement runs moved about 20 and 8.5 times the reference volume through drained sites. Transfer continued in the final five units, but all four replacement runs missed the single-cavity criterion. The full runs ended with 13 and 9 wet pockets. The final leader received no direct top-up in either full run. It gained 0.705 and 0.349 pL of net film transfer and ended at 1.000 and 1.304 pL. The gross flow includes repeated passage of liquid and exchange between other pockets. [Branch summaries](summary.json)

The full replacement source added 4.886 and 3.632 pL. Integrated native water flux was a net loss of 2.570 and 1.309 pL, leaving total inventories of 2.316 and 2.295 pL at t=42. These totals are close to the respective no-addition totals of 2.284 and 2.305 pL. The external source sustained more exchange without producing a comparably large increase in stored liquid. The model's native fluxes and redistribution among several wet pockets contributed to the difference between throughput and cavity dominance. Peak film storage in the full runs was 0.0389 and 0.0494 pL. All primary runs passed the matching and conservation audits with zero native slit failures and no exterior wet crossings.

## Stronger donor maintenance

| Outcome with film export and concurrent native losses replaced | Coarse step | Refined step |
| --- | ---: | ---: |
| Total external water supplied, including native-loss replacement | 10.067 pL | 5.782 pL |
| Water supplied for concurrent native losses | 2.628 pL | 1.472 pL |
| Gross dry relay exchange t=18–42 | 5.045 pL | 1.573 pL |
| Gross dry relay exchange t=37–42 | 1.020 pL | 0.187 pL |
| Highest observed dominant share | 83.74% | 35.82% |
| Largest pocket at t=42 | 46.57% | 29.47% |
| Wet pockets at t=42 | 14 | 19 |

The coarse maintenance run reached 83.74% at t=34.995. At t=35 its supporting contact disappeared and remapping redistributed about 2.25 pL across 19 neighboring contacts. The refined run redistributed substantial volumes at two contact losses and stayed below the dominance threshold. Native slit reconstruction rejected two slits in the coarse run and one in the refined run for insufficient water to fill the shared neck. Both runs had zero exterior wet crossings and independently missed the late share gate. The stronger response depended on timestep and the path of changing contacts. The study tests a specific external supply law in one developmental history. The effects of a different supply or retention mechanism remain open. [Numerical results](summary.json) · [Trajectory comparison](donor_only_replenishment.png)
