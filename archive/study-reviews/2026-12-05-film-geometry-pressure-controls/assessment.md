# Separating contact motion and film pressures in history 1314

**Freezing contact geometry partly restored drainage at both timesteps. Holding the extra film pressures fixed suppressed it.** None of the finite-water branches formed a persistent enclosed cavity. The high throughput in the earlier frozen-head fixture reappeared when an external reservoir actively maintained the pocket inventories.

## Matched controls

The prior live nominal-load runs opened films and transported water through drained contacts, with gross relay transfer of 0.147 and 0.284 pL at the two steps. A frozen fixture with fixed-pressure pools had much higher throughput. That fixture replenished its pools to maintain their pressures. This study tests whether freezing geometry or holding film pressures fixed can recover the transfer with the original finite water budget. [Prior pressure-driven runs](../2026-12-05-unsupported-film-drainage/assessment.md)

The arms share the untreated prefix and branch at t=18. Holding geometry fixes the cell sites, shared faces and enclosing surface. Holding pressure fixes the Laplace heads supplied to the added films, including the heads used for wetting and route ranking. The pump and native bulk pressure law still evolve. Actual bulk volumes set which pockets are wet and how much water those pockets can supply. The nominal pressure clamp uses the t=18 median wet head for contacts that lack an initial wet reference. A separate live-geometry sensitivity keeps the normal evolving heads on these contacts. Every transfer debits real pocket water and the film bank records water and salt through opening and closure. [Protocol](protocol.md)

The primary metric is gross transfer between wet pockets attributable to paths through subthreshold junctions, integrated over t=18–42 and separately over t=37–42. It can count repeated passage of the same liquid. Net input to the final leading pocket provides a separate measure of collection. Late dominance requires the same enclosed pocket to hold at least 80% of all contained liquid at every sampled hydraulic step from t=37 to t=42. The comparison pairs the 0.5 and 0.25 developmental timesteps separately to their own live baseline.

## Live and fixed-geometry results

| Condition | Gross dry relay flow t=18–42, coarse / refined | Gross dry relay flow t=37–42, coarse / refined | Largest pocket at t=42, coarse / refined |
| --- | ---: | ---: | ---: |
| Live reference | 0.147 / 0.284 pL | 0.00116 / 0.04685 pL | 32.60% / 49.78% |
| Geometry fixed, pressures evolve | 0.270 / 0.471 pL | 0.04391 / 0.05882 pL | 38.90% / 57.35% |
| Geometry moves, film pressures fixed | 0.01374 / 0.03254 pL | 0.000012 / 0.000306 pL | 31.75% / 54.27% |
| Both fixed | 0.01567 / 0.03261 pL | 0.000108 / 0 pL | 38.41% / 57.83% |
| Geometry moves, only initial wet heads fixed | 0.01252 / 0.04428 pL | 0.000012 / 0.00132 pL | 31.86% / 53.45% |

Freezing contact geometry raised total relay throughput by 84% and 66%. Net film additions to the final leading pockets rose from 0.020 and 0.023 pL to 0.039 and 0.053 pL. All film pressures fixed lowered relay throughput by 91% and 89% despite moving geometry. The sensitivity leaves pressures on new wet contacts dynamic and recovers the suppression at both clocks. Most of the small remaining refined throughput in the main live pressure clamp involved at least one bulk pocket that lacked an initial wet pressure. Holding only the observed heads fixed therefore matters for checking the fallback rule. The comparisons implicate contact remodeling as one contributor to the slowdown and show that maintaining the initial pressure values alone is insufficient. They combine effects on film opening, route nomination and transport, because all three use film pressure. [Audited summary](summary.json) · [Trajectories](geometry_pressure_controls.png)

All arms reproduced their archived t=18 developmental prefix. Frozen arms kept the same contact graph and enclosure with no contact-remap loss after activation. Both controls that retained moving geometry traversed changing contact graphs. There were no exterior crossings or native slit failures. The largest liquid or solute balance residual was below $1.4\times10^{-13}$ model units. The live-reference late flow uses the archived half-unit observation at t=37, which includes its first outgoing microstep. The new branches have the microstep-inclusive late integral.

## Why the earlier fixed-pressure fixture flowed more

A short control restarted at the exact live t=18 geometry and held both geometry and film pressures fixed. One branch used finite pools. The other used a separately recorded reservoir to restore the bulk pocket volumes and solute after each hydraulic step. Film filling still drew water from the pocket ledger in both branches.

| One-unit fixture | Dry relay transfer, coarse / refined | External water supplied, coarse / refined | Exterior reservoir withdrawal, coarse / refined |
| --- | ---: | ---: | ---: |
| Finite pockets | 0.00335 / 0.01252 pL | 0 / 0 pL | 0 / 0 pL |
| Replenished bulk inventory | 1.983 / 1.228 pL | 2.369 / 1.412 pL | 1.869 / 1.184 pL |

The replenished fixture maintained 31 and 23 wet pockets in the two runs. The finite fixture ended the first unit with 19 and 22 wet pockets. Restoring bulk inventory keeps the pressure boundaries supplied and preserves their wet membership. This control changes both donor and receiver inventories, so it identifies the role of the reservoir idealization without isolating depletion at one particular contact. The held-pressure prescription alone supplies no water in the main panel. [Reservoir protocol](reservoir_protocol.md) · [Fixture data](reservoir_fixture.json)
