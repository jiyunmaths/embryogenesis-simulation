# Frozen hydraulic capacity in history 1314

The [physical curvature estimate](../2026-12-04-physical-curvature-dry-junction/assessment.md) sets the working wall tension at 0.5 mN/m and the dry equivalent embryo radius at 40 µm. Each 35° lens has Laplace pressure $P_i=2\gamma/R_{c,i}$, with $R_{c,i}$ determined by its volume. An enclosed strip of length `L`, width `w` and supported height `h` has conductance $G=wh^3/(12\mu L)$. Interior nodes below the bulk wet threshold obey conservation of volume with zero net flow. Eliminating those nodes leaves equivalent conductances between wet terminal pockets. This keeps shared bottlenecks in the calculation.

The table integrates the **initial** net flow into the largest bulk pocket to t=31 while holding geometry, volumes and pressure differences fixed. Values can exceed the water in the embryo because the fixed-pressure reservoirs are replenished implicitly. This is a capacity calculation.

| Saved geometry | 20 nm | 50 nm | 100 nm | Water needed to reach 80% |
| --- | ---: | ---: | ---: | ---: |
| t=18 | 0.456 pL | 7.125 pL | 57.00 pL | 1.524 pL |
| t=24 | 0.087 pL | 1.364 pL | 10.91 pL | 1.434 pL |

The pressure solve used 1,287 enclosed strips at t=18 and 1,270 at t=24. Routes through sites below the wet threshold account for 70.3% and 64.5% of gross exchange between the wet terminals, respectively. This is a conductance partition at fixed pressure. The model treats the relay junctions as liquid-filled strips with negligible accumulation. Completely sealed junctions would have zero conductance.

The full network at 100 nm would hold 2.235 pL at t=18 and 2.201 pL at t=24 if filled, versus 2.259 and 2.277 pL of nominal water. An exploratory sparse-route screen deliberately used only paths through subthreshold middle sites. Eight ranked donor routes at 100 nm yielded projected inflows of 23.45 pL at t=18 and 7.16 pL at t=24, with strip inventories of 0.038 and 0.052 pL. These routes were selected after seeing the two frozen pressure fields and can originate from different donors at the two times. They show that a small strip inventory can carry substantial instantaneous flow under fixed heads. The changing heads and persistence require the live test.

[Fixed network data](fixed.json) · [Sparse routes](sparse_capacity.json) · [Protocol](protocol.md)

Closing every strip with a subthreshold endpoint changes the picture. At t=18 the largest pocket still has direct wet neighbors, and with 100 nm strips the frozen-head projection is 19.37 pL. At t=24 none of the 19 available wet-to-wet strips connects to the largest pocket. Its direct inflow is then zero at every tested gap. [Wet-to-wet data](fixed_wet_only.json)

Restricting the middle sites to numerically zero bulk water, at most $10^{-12}$ model volume units, also leaves viable routes in both snapshots. Eight ranked 100 nm dry-relay routes project 24.45 pL of inflow at t=18 and 5.23 pL at t=24 under clamped heads. Their geometric film inventories are 0.038 and 0.049 pL. This isolates the assumed thin liquid path from any resolved intermediate liquid pocket. [Zero-bulk route records](sparse_capacity.json)
