# Can redistribution keep the walls open or close a passage?

**Mobile rims amplified a 1% volume bias in the sealed three-pocket fixture. Fixed rims in the same initially open geometry nearly erased it.** The larger pocket's share barely changed in the first 36 model time units. At much longer times, either a passage closed or most water accumulated in the middle pocket, depending on the direction of the initial bias. No registered run demonstrated sustained 80% dominance. [Protocol](blastocyst_coupled_pockets_protocol.md) · [Saved results](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/blastocyst-coupled-pockets-v1/summary.json)

## Why moving the rim reversed the response

At fixed inner and outer radii, adding fluid raised pressure, with a local slope of **+8.25** pressure units per model volume. That drove water out of the larger pocket and reduced differences. Once the rims relaxed, adding fluid lowered pressure, with a slope of **−2.86**. An enlarged lens can spread laterally, reducing its curvature and pressure. This draws more water toward it. The fully mobile simulations resolved the two stages. With the left pocket initially 1% larger than the base volume, the initial flow was from left to middle. By time 36, the left pressure had fallen, and that flow had reversed.

The experiment evolved the two rims and fluid volume in each of three pairs of spherical-cap cells. The middle lens set the resistance to both neighbors. At equal entry volumes its conductance toward the left was **2.76 times** its conductance toward the right. Changing the sign of the bias therefore probes distinct initial conditions on an asymmetric hydraulic route. The left and right ports were connected to separate doublets through prescribed, sealed conduits with negligible storage. The doublets exchanged water and solute through the conduits, and their walls moved in response to their own changing pocket pressures. There was no pump or imposed pressure. The walls belong to a restricted cap family and the conduits supply contact topology. The test measures a mechanism conditional on that topology and those material coefficients. [Implementation](../benchmarks/blastocyst_coupled_pockets.py)

## Where the fluid went

| Preparation | Initial bias | Largest share at t = 36 | Largest share at end | Right passage |
|---|---|---:|---:|---|
| Mobile, initially open | Left larger | 33.668% | 52.92%, left at 20,000 | Pinched shut at 17,034 |
| Mobile, initially open | Right larger | 33.667% | 73.94%, middle at 13,387 | Open when the volume limit was reached |
| Mobile, initially constricted | Left larger | 33.696% | 53.84%, left at 20,000 | Opened at 0.177 and closed at 16,368 |
| Mobile, initially constricted | Right larger | 33.669% | 73.82%, middle at 14,232 | Opened at 0.177 and stayed open to the volume limit |
| Fixed, initially open | Either | 33.661–33.665% | 33.336–33.338% at 20,000 | Stayed open |
| Fixed, initially constricted | Either | 36.409–37.053% | 51.93–52.45%, left at 20,000 | Stayed closed |

The equal-volume control held all three shares at one third. Blocking exchange preserved the initial shares exactly. In each mobile run with the right pocket initially larger, the middle pocket drew water from **both** neighbors by the end. The run stopped as the left pocket reached 2% of its own reference volume. At the common time 13,000, the middle held **58.25%** in the initially open run and **46.74%** in the initially constricted run. The endpoint values around 74% are censored observations during continued growth. In the left-biased pair, the middle pocket depleted and cut off the right pocket. The left and middle still exchanged water at the last sample. The two surviving sites therefore describe the observed window. [Trajectory plots for the left-biased comparison](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/blastocyst-coupled-pockets-v1/coupled_pockets.png)

The fixed constriction drained water from the initially overpressurized middle lens toward the left through the only open branch. Allowing wall motion reopened the right path within 0.177 time units and greatly reduced that early one-sided transfer. A nearly identical largest-pocket share at time 20,000 in the two left-biased constriction runs came from different sequences of flow.

## Qualification and scale

All **152 registered checks passed** across 11 preparations, two Radau settings and two independent BDF comparisons. The largest relative water or solute balance error was below $6\times10^{-15}$, the pressure-work and dissipation balance error was below $9\times10^{-13}$ of starting energy, and finest triangulated cell volumes agreed with their targets to 0.088%. The saved trajectories also passed an independent flux and geometry readback. Conductance uses the thin-film law, and the runs use dimensionless mobility, viscosity and model time. The long-time competition and pinch-off support the proposed feedback within this fixture. Whether it works fast enough during mouse blastocyst formation depends on real apertures, pressures, viscosities and rim motion. [Independent readback](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/blastocyst-coupled-pockets-v1/independent_readback.json)
