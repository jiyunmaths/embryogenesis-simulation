# Conductance ladder in seven archived 64-cell tissues

**At the original conductance, a single pocket accumulated at least 80% of retained fluid in six of seven histories by model time 36. At one-tenth conductance and every lower value tested, zero of seven reached dominance, even by time 360.** The history that initially fell short, 1303, reached dominance at time 49 at the original conductance. The tested values leave the interval between 0.1 and 1 open. [Registered protocol](../../../docs/blastocyst_resolved_conductance_noise_protocol.md) · [History-level results](ladder_results.json)

The comparison used the same sealed network in each history, uniform tension and identical pump kinetics across conductances. Each contact began with a pocket. Contact area set a perturbation of up to 1% in **initial radius**. Cubing and normalizing those radii gave the initial volumes. Port and junction conductances were scaled together. Dominance required the same pocket to hold at least 80% on three consecutive samples spaced 0.2 model units apart, with total water at least half its initial value.

| Conductance relative to original | Dominant by 36 | Largest share at 36 | Dominant by 360 | Largest share at 360 |
|---:|---:|---:|---:|---:|
| 1 | 6/7 | 57.52–98.99% | 7/7 | 99.80–99.81% |
| 0.1 | 0/7 | 17.52–26.68% | 0/7 | 29.57–46.42% |
| 0.01 | 0/7 | 3.01–3.62% | 0/7 | 3.62–4.19% |
| 0.001 | 0/7 | 0.332–0.352% | 0/7 | 0.317–0.334% |
| 0.0001 | 0/7 | 0.305–0.321% | 0/7 | 0.300–0.315% |
| Wide slit, 2.15 × 10⁻⁶ | 0/7 | 0.304–0.320% | 0/7 | 0.300–0.315% |
| Narrow slit, 5.0 × 10⁻⁷ | 0/7 | 0.304–0.320% | 0/7 | 0.300–0.315% |

![Largest pocket’s percentage of retained water across the seven histories](conductance_ladder.png)

At one-tenth conductance, three to four pockets remained open per history by time 360. At either slit setting all 319–335 pockets remained open. Gross pumping still increased total water to roughly 262 times its initial amount by time 360 at these settings. The long horizon tests whether redistribution catches up under sustained pumping. Its volumes do not represent a calibrated growth trajectory within an embryo. The slit settings translate a rigid two-reservoir calculation into relative network coefficients. Embryonic junction conductance remains unmeasured. [Slit calculation](../../../docs/blastocyst_residual_channel_assessment.md)

## Independent numerical replay

The registered study had completed before this request was executed. We checked its 13 input hashes, its seven matches to the original v3 result, and all 98 registered history–conductance–horizon rows. The coarse/fine pair and the independent LSODA runs in 1307 agreed on every dominance classification. Three of the four registered ladder forecasts held. The miss was the forecast that at least four histories would dominate by time 36 at one-tenth conductance.

We then rebuilt the junction matrix at each conductance and reran the original power-network solver. Across all 98 area-seeded conditions it reproduced every dominance time and every dominant pocket’s cell pair. The maximum difference in largest endpoint share was 9.28 × 10⁻⁷ as a fraction of total water. The maximum relative water-budget error across the checked registered runs and replays was below 7.3 × 10⁻¹³. Twelve existing runner and network tests passed. [Replay specification](replay.md) · [Audit and figure code](assess.py) · [Data4 trajectories](</mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/blastocyst-conductance-ladder-replay-v1>)

## Exactly equal initial pockets

This supplementary control used the same seven networks, conductances and horizons. With uniform tension and equal pocket volumes, all pressures are identical and all pumps supply the same amount. The equations therefore admit an exactly uniform trajectory with share 1 divided by the number of pockets throughout. In the narrow- and wide-slit controls the maximum sampled deviation from this share was below 4 × 10⁻¹⁸.

At the original conductance, history 1301 was the only equal-start history that crossed 80% in the fine BDF replay. It crossed at time 22.8 and reached 99.07% by time 36. Coarse BDF and LSODA kept its largest pocket at the exact symmetric share of 1/335, or 0.299%, through time 360. A second diagnostic in history 1304 at one-tenth conductance showed divergence short of dominance. Fine BDF gave 10.65% at time 360, while coarse BDF and LSODA gave the symmetric 0.310%. A scalar integration of the symmetric equations independently confirmed equal pressure and equal pump rates at every sampled time in both preparations. The choice of solver can seed a departure from an exactly uniform state in this high-exchange regime. The reproducible seeded results support amplification of a specified initial inequality. The equal-start 1301 winner cannot be counted as evidence for biological initiation. [Solver comparison](uniform_diagnostic.json) · [Diagnostic code](check_uniform.py)
